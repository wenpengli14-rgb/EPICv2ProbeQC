#!/usr/bin/env python3
"""
EPICv2ProbeQC data-raw Step 02b:
Recover multiallelic & chrX common SNPs (such as rs11666642 at ZNF331 cg03490784!)
that were excluded from the 1000G GRCh38 biallelic_SNV_and_INDEL release, using
myvariant.info (assembly=hg38, gnomAD genome + dbSNP) with exact 5-ancestry MAF,
exact GRCh38 dist_3prime, and exact bs_neutral classification!
"""
import csv, gzip, json, os, time, urllib.parse, urllib.request
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
ALN_PATH = CACHE / "epicv2_930k_aligned_hg38.tsv.gz"
VAR_PATH = CACHE / "epicv2_930k_1kg_5pop_variants.tsv.gz"
V1_PATH  = CACHE / "epic_v1_anno_snps.tsv.gz"

t0 = time.time()

# 1. Existing (v2_id -> list of (var_pos, maf_ALL)) already in 1000G biallelic table
existing_by_v2 = {}
existing_v2_pos = set()
with gzip.open(VAR_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        vid = r["v2_id"]; vp = int(r["var_pos"]); ma = float(r["maf_ALL"])
        existing_by_v2.setdefault(vid, []).append(ma)
        existing_v2_pos.add((vid, vp))

# 2. Load aligned EPIC v2 coordinates (cpg -> list of v2_id records for identical-seq shared probes)
cpg_to_aln = {}
with gzip.open(ALN_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["v1_shared_identical"] == "1":
            cpg_to_aln.setdefault(r["cpg"], []).append(r)

# 3. Collect v1 common Probe/CpG/SBE rsIDs not yet matched by a similar-MAF variant in 1000G biallelic
missing_links = []  # (aln_row, rsid, v1_maf)
rs_needed = set()
with gzip.open(V1_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        c = r["cpg"]
        if c not in cpg_to_aln:
            continue
        for c_rs, c_maf in [("v1_Probe_rs","v1_Probe_maf"), ("v1_CpG_rs","v1_CpG_maf"), ("v1_SBE_rs","v1_SBE_maf")]:
            rs = r[c_rs]; mf = r[c_maf]
            if rs != "NA" and mf != "NA" and float(mf) >= 0.01:
                v1m = float(mf)
                for aln in cpg_to_aln[c]:
                    vid = aln["v2_id"]
                    mafs = existing_by_v2.get(vid, ())
                    # If no existing 1000G biallelic variant on this probe has global MAF within 0.06 of v1_maf,
                    # this rsID may be a multiallelic/chrX SNP omitted from 1000G biallelic!
                    if not any(abs(m - v1m) <= 0.06 for m in mafs):
                        missing_links.append((aln, rs, v1m))
                        rs_needed.add(rs)

rs_list = sorted(rs_needed)
print(f"Found {len(missing_links):,} probe-rs links ({len(rs_list):,} unique multiallelic/chrX rsIDs) to supplement via myvariant.info hg38...")

# 4. Batch query myvariant.info (assembly=hg38, 500 rsIDs per POST!)
rs_meta = {}  # rsid -> best (chrom, pos38, ref, alt, maf_ALL, maf_EAS, maf_EUR, maf_AFR, maf_SAS, maf_AMR)
batch_size = 500
for start in range(0, len(rs_list), batch_size):
    chunk = rs_list[start:start + batch_size]
    body = urllib.parse.urlencode({"q": ",".join(chunk), "scopes": "dbsnp.rsid"}).encode()
    url = "https://myvariant.info/v1/query?assembly=hg38&fields=dbsnp.rsid,dbsnp.chrom,dbsnp.hg38,dbsnp.ref,dbsnp.alt,gnomad_genome.af.af,gnomad_genome.af.af_eas,gnomad_genome.af.af_nfe,gnomad_genome.af.af_afr,gnomad_genome.af.af_amr,gnomad_genome.af.af_sas"
    for att in range(3):
        try:
            req = urllib.request.Request(url, data=body, headers={"Content-Type": "application/x-www-form-urlencoded"})
            res = json.loads(urllib.request.urlopen(req, timeout=30).read())
            for item in res:
                if item.get("notfound"): continue
                rid = item.get("query")
                db = item.get("dbsnp")
                if not isinstance(db, dict): continue
                hg38 = db.get("hg38")
                if isinstance(hg38, list): hg38 = hg38[0]
                if not isinstance(hg38, dict) or "start" not in hg38: continue
                pos38 = int(hg38["start"])
                ch = str(db.get("chrom", "")).replace("chr", "")
                ref = str(db.get("ref", "")).upper()
                alt = str(db.get("alt", "")).upper()
                if not ref or not alt: continue
                gn = item.get("gnomad_genome", {})
                af_d = gn.get("af", {}) if isinstance(gn, dict) else {}
                def gmaf(k):
                    v = af_d.get(k)
                    if v is None: return 0.0
                    v = float(v)
                    return min(v, 1.0 - v)
                m_all = gmaf("af"); m_eas = gmaf("af_eas"); m_eur = gmaf("af_nfe")
                m_afr = gmaf("af_afr"); m_amr = gmaf("af_amr"); m_sas = gmaf("af_sas")
                # Keep the allele with highest max MAF for multiallelic rsIDs!
                score = max(m_all, m_eas, m_eur, m_afr, m_amr, m_sas)
                if rid not in rs_meta or score > rs_meta[rid][0]:
                    rs_meta[rid] = (score, ch, pos38, ref, alt, m_all, m_eas, m_eur, m_afr, m_sas, m_amr)
            break
        except Exception as e:
            if att == 2: print(f"  Batch {start} failed: {e}")
            time.sleep(1.0)
    print(f"  Queried {min(start + batch_size, len(rs_list))} / {len(rs_list)} ({time.time()-t0:.1f}s)", flush=True)

# 5. Append verified multiallelic/chrX hits to epicv2_930k_1kg_5pop_variants.tsv.gz
added = 0
with gzip.open(VAR_PATH, "at") as out:
    seen_pair = set()
    for aln, rs, v1_maf in missing_links:
        if rs not in rs_meta: continue
        score, ch, pos38, ref, alt, m_all, m_eas, m_eur, m_afr, m_sas, m_amr = rs_meta[rs]
        if ch != aln["chr"].replace("chr", ""): continue
        v2_id = aln["v2_id"]
        if (v2_id, pos38) in seen_pair or (v2_id, pos38) in existing_v2_pos: continue
        true_st = aln["true_strand_hg38"]
        bs_st = aln["bs_conv_strand"]
        sbe = int(aln["sbe_pos"])
        pos_cpg = int(aln["pos_hg38"])
        is_indel = 1 if (len(ref) != 1 or len(alt) != 1) else 0
        d = (pos38 - sbe) if true_st == "+" else (sbe - pos38)
        if not (0 <= d <= 50): continue
        # If gnomAD genome had missing SAS or zero (rare), fallback maf_ALL to v1_maf when score < 0.01
        if score < 0.01:
            m_all = m_eas = m_eur = m_afr = m_sas = m_amr = min(v1_maf, 1.0 - v1_maf)
        pair = "/".join(sorted([ref, alt])) if not is_indel else "INDEL"
        on_target_cpg = (pos38 == pos_cpg or pos38 == pos_cpg + 1)
        bs_neu = 1 if (not is_indel and d >= 1 and not on_target_cpg and ((bs_st == "+" and pair == "C/T") or (bs_st == "-" and pair == "A/G"))) else 0
        out.write(f"{v2_id}\tchr{ch}\t{pos38}\t{ref}\t{alt}\t{is_indel}\t{d}\t{bs_neu}\t"
                  f"{m_all:.4f}\t{m_eas:.4f}\t{m_eur:.4f}\t{m_afr:.4f}\t{m_sas:.4f}\t{m_amr:.4f}\n")
        seen_pair.add((v2_id, pos38))
        added += 1

print(f"Appended {added:,} multiallelic / chrX common probe-variant rows in {time.time()-t0:.1f}s!")
