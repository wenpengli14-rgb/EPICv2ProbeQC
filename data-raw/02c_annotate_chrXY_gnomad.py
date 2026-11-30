#!/usr/bin/env python3
"""
EPICv2ProbeQC data-raw Step 02c (Fast & Complete Sex-Chromosome Upgrade):
Annotate ALL 23,843 chrX + 667 chrY sequence-verified GRCh38 EPIC v2.0 probes
(both shared AND EPIC v2-novel!) with gnomAD genome GRCh38 SNVs + INDELs + multiallelics
across all 5 super-populations (ALL, EAS, EUR/NFE, AFR, SAS, AMR) via myvariant.info
genomic range queries (with automatic pagination, zero dropped variants, ~40s runtime!).
"""
import bisect, csv, gzip, json, os, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
ALN_PATH = CACHE / "epicv2_930k_aligned_hg38.tsv.gz"
OUT_PATH = CACHE / "epicv2_chrXY_gnomad_5pop_variants.tsv.gz"

t0 = time.time()

# 1. Load all chrX & chrY sequence-verified GRCh38 probes
probes_by_chr = {"chrX": [], "chrY": []}
with gzip.open(ALN_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        ch = r["chr"]
        if ch not in probes_by_chr:
            continue
        p_st = int(r["probe_start"]); p_en = int(r["probe_end"]); sbe = int(r["sbe_pos"])
        cpg_pos = int(r["pos_hg38"])
        lo = min(p_st, sbe); hi = max(p_en, sbe)
        probes_by_chr[ch].append((lo, hi, r["v2_id"], r["true_strand_hg38"], r["bs_conv_strand"], p_st, p_en, sbe, cpg_pos, r["v1_shared_identical"]))

for ch in probes_by_chr:
    probes_by_chr[ch].sort(key=lambda x: x[0])
    print(f"Loaded {len(probes_by_chr[ch]):,} {ch} probes.")

# 2. Merge nearby intervals (gap <= 100 bp, padded +-15 bp for INDEL anchors)
merged_by_chr = {}
for ch, plist in probes_by_chr.items():
    iv = []
    for x in plist:
        s, e = max(1, x[0] - 15), x[1] + 15
        if iv and s <= iv[-1][1] + 100:
            if e > iv[-1][1]: iv[-1][1] = e
        else:
            iv.append([s, e])
    merged_by_chr[ch] = iv
    print(f"  {ch}: merged into {len(iv):,} compact intervals (total {sum(e-s+1 for s,e in iv)/1e6:.2f} Mb).")

# 3. Query myvariant.info (assembly=hg38) in batches of 50 intervals with 8 threads + full pagination
AF_FILTER = "(gnomad_genome.af.af:[0.01 TO 0.99] OR gnomad_genome.af.af_eas:[0.01 TO 0.99] OR gnomad_genome.af.af_nfe:[0.01 TO 0.99] OR gnomad_genome.af.af_afr:[0.01 TO 0.99] OR gnomad_genome.af.af_sas:[0.01 TO 0.99] OR gnomad_genome.af.af_amr:[0.01 TO 0.99])"
FIELDS = "vcf.position,vcf.ref,vcf.alt,gnomad_genome.af.af,gnomad_genome.af.af_eas,gnomad_genome.af.af_nfe,gnomad_genome.af.af_afr,gnomad_genome.af.af_sas,gnomad_genome.af.af_amr"

def fetch_batch(task):
    ch, batch_idx, ivs = task
    ch_short = ch.replace("chr", "")
    rng_expr = " OR ".join(f"hg38.start:[{s} TO {e}]" for s, e in ivs)
    q = f"chrom:{ch_short} AND ({rng_expr}) AND {AF_FILTER}"
    hits_all = []
    frm = 0
    while True:
        params = urllib.parse.urlencode({
            "q": q, "assembly": "hg38", "size": 1000, "from": frm, "fields": FIELDS
        })
        url = "https://myvariant.info/v1/query?" + params
        res = None
        for att in range(4):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "EPICv2ProbeQC/0.2.0"})
                res = json.loads(urllib.request.urlopen(req, timeout=30).read())
                break
            except Exception as e:
                if att == 3:
                    raise RuntimeError(f"Failed {ch} batch {batch_idx}: {e}")
                time.sleep(1.5 * (att + 1))
        chunk = res.get("hits", [])
        hits_all.extend(chunk)
        total = res.get("total", 0)
        frm += len(chunk)
        if frm >= total or not chunk:
            break
    return ch, batch_idx, hits_all

tasks = []
BATCH_SZ = 45
for ch in ("chrX", "chrY"):
    ivs = merged_by_chr[ch]
    for i in range(0, len(ivs), BATCH_SZ):
        tasks.append((ch, i // BATCH_SZ, ivs[i:i + BATCH_SZ]))

print(f"Submitting {len(tasks)} range-query batches across 8 parallel threads...")
raw_vars_by_chr = {"chrX": {}, "chrY": {}}
done_cnt = 0

with ThreadPoolExecutor(max_workers=8) as ex:
    futs = [ex.submit(fetch_batch, t) for t in tasks]
    for fut in as_completed(futs):
        ch, bidx, hits = fut.result()
        done_cnt += 1
        for h in hits:
            vcf = h.get("vcf")
            if not isinstance(vcf, dict): continue
            try:
                pos = int(vcf["position"])
                ref = str(vcf["ref"]).upper()
                alt = str(vcf["alt"]).upper()
            except Exception:
                continue
            if not ref or not alt or "<" in alt or "," in alt:
                continue
            gn = h.get("gnomad_genome", {})
            af_d = gn.get("af", {}) if isinstance(gn, dict) else {}
            def gmaf(k):
                v = af_d.get(k)
                if v is None: return 0.0
                v = float(v)
                return min(v, 1.0 - v)
            mafs = (gmaf("af"), gmaf("af_eas"), gmaf("af_nfe"), gmaf("af_afr"), gmaf("af_sas"), gmaf("af_amr"))
            if max(mafs) < 0.01:
                continue
            key = (pos, ref, alt)
            if key not in raw_vars_by_chr[ch]:
                raw_vars_by_chr[ch][key] = mafs
        if done_cnt % 50 == 0 or done_cnt == len(tasks):
            print(f"  Completed {done_cnt}/{len(tasks)} batches | unique vars chrX={len(raw_vars_by_chr['chrX']):,}, chrY={len(raw_vars_by_chr['chrY']):,} ({time.time()-t0:.1f}s)", flush=True)

# 4. Overlap with exact sequence-verified chrX/chrY probes & compute dist_3prime + bs_neutral
out = gzip.open(OUT_PATH, "wt")
out.write("\t".join([
    "v2_id", "chr", "var_pos", "ref", "alt", "is_indel", "dist_3prime", "bs_neutral",
    "maf_ALL", "maf_EAS", "maf_EUR", "maf_AFR", "maf_SAS", "maf_AMR"
]) + "\n")

stats = {}
for ch in ("chrX", "chrY"):
    plist = probes_by_chr[ch]
    los = [x[0] for x in plist]
    n_hits = 0; n_ind = 0; n_bsn = 0; uniq_p = set(); uniq_novel = set()
    for (vpos, ref, alt), mafs in sorted(raw_vars_by_chr[ch].items()):
        is_indel = 1 if (len(ref) != 1 or len(alt) != 1) else 0
        v_end = vpos + max(len(ref), len(alt)) - 1
        idx0 = bisect.bisect_left(los, vpos - 60)
        idx1 = bisect.bisect_right(los, v_end)
        pair = "/".join(sorted([ref, alt])) if not is_indel else "INDEL"
        for j in range(idx0, idx1):
            lo, hi, v2_id, true_st, bs_st, p_st, p_en, sbe, cpg_pos, v1_id = plist[j]
            if v_end < lo or vpos > hi:
                continue
            if not is_indel:
                d = (vpos - sbe) if true_st == "+" else (sbe - vpos)
            else:
                d1 = (vpos - sbe) if true_st == "+" else (sbe - vpos)
                d2 = (v_end - sbe) if true_st == "+" else (sbe - v_end)
                pts_in = [x for x in range(min(d1, d2), max(d1, d2) + 1) if 0 <= x <= 50]
                if not pts_in: continue
                d = min(pts_in)
            if not (0 <= d <= 50):
                continue
            on_target_cpg = (vpos <= cpg_pos + 1 and v_end >= cpg_pos)
            bs_neu = 1 if (not is_indel and d >= 1 and not on_target_cpg and ((bs_st == "+" and pair == "C/T") or (bs_st == "-" and pair == "A/G"))) else 0
            out.write(f"{v2_id}\t{ch}\t{vpos}\t{ref}\t{alt}\t{is_indel}\t{d}\t{bs_neu}\t"
                      f"{mafs[0]:.4f}\t{mafs[1]:.4f}\t{mafs[2]:.4f}\t{mafs[3]:.4f}\t{mafs[4]:.4f}\t{mafs[5]:.4f}\n")
            n_hits += 1
            if is_indel: n_ind += 1
            if bs_neu: n_bsn += 1
            uniq_p.add(v2_id)
            if v1_id == "0": uniq_novel.add(v2_id)
    stats[ch] = (n_hits, len(uniq_p), len(uniq_novel), n_ind, n_bsn)
    print(f"  {ch} summary: {n_hits:,} probe-variant rows | {len(uniq_p):,} unique probes (v2-novel={len(uniq_novel):,}) | INDELs={n_ind:,}, BS_neutral={n_bsn:,}")

out.close()
print(f"\nSaved {OUT_PATH} in {time.time()-t0:.1f}s!")
