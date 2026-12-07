#!/usr/bin/env python3
"""
EPICv2ProbeQC v1.0.0 data-raw Step 02:
Stream gnomAD v4.1.0 WGS (76,215 genomes; Zenodo DOI 10.5281/zenodo.17709943,
created directly from gs://gcp-public-data--gnomad/release/4.1/vcf/genomes/)
directly over HTTPS without storing 18.5 GB on disk!

Intersects ALL 1,076,250 sequence-verified GRCh38 unique probe loci
(covering 450K, EPIC v1, and EPIC v2 across chr1-22, chrX, chrY) against
gnomAD v4.1 PASS SNVs and INDELs reaching MAF >= 0.005 in at least one
ancestry (ALL, EAS, NFE/EUR, AFR, SAS, AMR, FIN, ASJ).

Outputs per-chromosome resumable files in data-raw/cache/gnomad_v41_by_chr/
and merges into all3_gnomad_v41_variants.tsv.gz.
"""
import argparse, bisect, csv, gzip, json, os, sys, time, urllib.request, zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
ALN_PATH = CACHE / "all3_unique_aligned_hg38.tsv.gz"
BY_CHR_DIR = CACHE / "gnomad_v41_by_chr"
BY_CHR_DIR.mkdir(parents=True, exist_ok=True)
OUT_MERGED = CACHE / "all3_gnomad_v41_variants.tsv.gz"
ZENODO_META = CACHE / "zenodo_17709943_files.json"

ALL_CHRS = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
MIN_MAF = 0.005  # Store >= 0.5% so users can filter down to 0.5%, 1%, 2%, 5% cleanly!

def get_zenodo_urls():
    if ZENODO_META.exists():
        return json.loads(ZENODO_META.read_text())
    rec = json.loads(urllib.request.urlopen("https://zenodo.org/api/records/17709943", timeout=30).read())
    urls = {}
    for f in rec["files"]:
        k = f["key"]
        if k.startswith("gnomad_chr") and k.endswith(".vcf.bgz"):
            ch = k.replace("gnomad_", "").replace(".vcf.bgz", "")
            urls[ch] = {"url": f["links"]["self"], "size": f["size"]}
    ZENODO_META.write_text(json.dumps(urls, indent=2))
    return urls

def load_probes(target_chrs):
    probes_by_chr = defaultdict(list)
    with gzip.open(ALN_PATH, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ch = r["chr"]
            if ch not in target_chrs:
                continue
            sid = int(r["seq_id"])
            pos_cpg = int(r["pos_hg38"])
            p_st = int(r["probe_start"])
            p_en = int(r["probe_end"])
            sbe  = int(r["sbe_pos"])
            lo   = min(p_st, sbe)
            hi   = max(p_en, sbe)
            probes_by_chr[ch].append((lo, hi, sid, r["true_strand_hg38"], r["bs_conv_strand"], sbe, pos_cpg))
    lo_by_chr = {}
    for ch in probes_by_chr:
        probes_by_chr[ch].sort(key=lambda x: x[0])
        lo_by_chr[ch] = [x[0] for x in probes_by_chr[ch]]
    return probes_by_chr, lo_by_chr

def parse_gnomad_info(info_str):
    # Keys: AF, AF_eas, AF_nfe, AF_afr, AF_sas, AF_amr, AF_fin, AF_asj
    out = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    for tok in info_str.split(";"):
        if tok.startswith("AF"):
            eq = tok.find("=")
            if eq < 0:
                continue
            k = tok[:eq]
            v = tok[eq+1:]
            if v == "." or not v:
                continue
            if "," in v:
                v = v.split(",", 1)[0]
            try:
                f = float(v)
                m = f if f <= 0.5 else (1.0 - f)
            except ValueError:
                continue
            if k == "AF":       out[0] = m
            elif k == "AF_eas": out[1] = m
            elif k == "AF_nfe": out[2] = m
            elif k == "AF_afr": out[3] = m
            elif k == "AF_sas": out[4] = m
            elif k == "AF_amr": out[5] = m
            elif k == "AF_fin": out[6] = m
            elif k == "AF_asj": out[7] = m
    return out

def process_one_chr(ch, url, size_bytes, plist, los, force=False):
    out_path = BY_CHR_DIR / f"{ch}.tsv.gz"
    tmp_path = BY_CHR_DIR / f"{ch}.tsv.gz.tmp"
    if out_path.exists() and not force:
        # Count rows quickly
        n_rows = 0
        with gzip.open(out_path, "rt") as f:
            for _ in f: n_rows += 1
        return ch, max(0, n_rows - 1), 0.0, True

    t0 = time.time()
    n_lines = 0; n_pass = 0; n_hits = 0; n_indels = 0; n_nonpass_common = 0
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "EPICv2ProbeQC/1.0.0"})
            with urllib.request.urlopen(req, timeout=60) as resp, gzip.open(tmp_path, "wt") as out:
                out.write("seq_id\tchr\tvar_pos\tref\talt\tis_indel\tdist_3prime\tbs_neutral\tmaf_ALL\tmaf_EAS\tmaf_EUR\tmaf_AFR\tmaf_SAS\tmaf_AMR\tmaf_FIN\tmaf_ASJ\n")
                decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                buf = b""
                n_lines = 0; n_pass = 0; n_hits = 0; n_indels = 0; n_nonpass_common = 0
                bytes_read = 0
                while True:
                    chunk = resp.read(262144)  # 256 KB stream chunks
                    if not chunk:
                        break
                    bytes_read += len(chunk)
                    data = buf + decomp.decompress(chunk)
                    # Handle concatenated BGZF members!
                    while decomp.unused_data:
                        tail = decomp.unused_data
                        decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                        data += decomp.decompress(tail)
                    lines = data.split(b"\n")
                    buf = lines.pop()
                    for raw in lines:
                        if not raw or raw[0] == 35:  # '#'
                            continue
                        n_lines += 1
                        # Fast tab extraction: CHROM \t POS \t ID \t REF \t ALT \t QUAL \t FILTER \t INFO
                        t1 = raw.find(b"\t")
                        t2 = raw.find(b"\t", t1 + 1)
                        vpos = int(raw[t1+1:t2])

                        # Fast position window filter BEFORE decoding string!
                        idx0 = bisect.bisect_left(los, vpos - 65)
                        if idx0 >= len(los) or los[idx0] > vpos + 55:
                            continue

                        s = raw.decode("ascii", errors="ignore")
                        pts = s.split("\t")
                        if len(pts) < 8:
                            continue
                        flt = pts[6]
                        if flt != "PASS":
                            continue
                        n_pass += 1
                        ref = pts[3].upper()
                        alt = pts[4].upper()
                        if "," in alt or alt == "*":
                            continue
                        is_indel = 1 if (len(ref) != 1 or len(alt) != 1) else 0
                        v_end = vpos + max(len(ref), len(alt)) - 1

                        idx1 = bisect.bisect_right(los, v_end)
                        overlaps = []
                        for j in range(idx0, idx1):
                            lo, hi, sid, true_st, bs_st, sbe, pos_cpg = plist[j]
                            if v_end < lo or vpos > hi:
                                continue
                            if not is_indel:
                                d = (vpos - sbe) if true_st == "+" else (sbe - vpos)
                            else:
                                d1 = (vpos - sbe) if true_st == "+" else (sbe - vpos)
                                d2 = (v_end - sbe) if true_st == "+" else (sbe - v_end)
                                d_lo = min(d1, d2); d_hi = max(d1, d2)
                                if d_hi < 0 or d_lo > 50:
                                    continue
                                d = max(0, d_lo)
                            if 0 <= d <= 50:
                                on_cpg = (vpos <= pos_cpg + 1 and v_end >= pos_cpg)
                                overlaps.append((sid, bs_st, d, on_cpg))
                        if not overlaps:
                            continue

                        mafs = parse_gnomad_info(pts[7])
                        if max(mafs) < MIN_MAF:
                            continue

                        pair = "INDEL" if is_indel else ("/".join(sorted((ref, alt))))
                        for sid, bs_st, d, on_cpg in overlaps:
                            bs_neu = 1 if (not is_indel and d >= 1 and not on_cpg and ((bs_st == "+" and pair == "C/T") or (bs_st == "-" and pair == "A/G"))) else 0
                            out.write(
                                f"{sid}\t{ch}\t{vpos}\t{ref}\t{alt}\t{is_indel}\t{d}\t{bs_neu}\t"
                                f"{mafs[0]:.5f}\t{mafs[1]:.5f}\t{mafs[2]:.5f}\t{mafs[3]:.5f}\t"
                                f"{mafs[4]:.5f}\t{mafs[5]:.5f}\t{mafs[6]:.5f}\t{mafs[7]:.5f}\n"
                            )
                            n_hits += 1
                            if is_indel: n_indels += 1
                # Flush remainder
                if buf and buf[0] != 35:
                    pass
            os.replace(tmp_path, out_path)
            dt = time.time() - t0
            print(f"[{ch:5s}] DONE in {dt:5.1f}s | {bytes_read/1e6:6.1f} MB | scanned={n_lines:,} | hits(MAF>=0.5%)={n_hits:,} (INDEL={n_indels:,})", flush=True)
            return ch, n_hits, dt, False
        except Exception as e:
            print(f"[{ch:5s}] Attempt {attempt+1} failed: {e}", flush=True)
            if tmp_path.exists(): tmp_path.unlink()
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chr", nargs="+", default=None, help="Chromosomes to process (e.g. chrY chr22)")
    ap.add_argument("--workers", type=int, default=4, help="Parallel chromosome streams")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--merge-only", action="store_true")
    args = ap.parse_args()

    chrs = args.chr if args.chr else ALL_CHRS
    t0 = time.time()
    urls = get_zenodo_urls()

    if not args.merge_only:
        print(f"Loading unique GRCh38 probes for {len(chrs)} chromosomes...", flush=True)
        probes_by_chr, lo_by_chr = load_probes(set(chrs))
        # Process smaller chromosomes first for fast feedback!
        chrs_sorted = sorted(chrs, key=lambda c: urls[c]["size"])
        print(f"Streaming gnomAD v4.1 WGS (76,215 genomes) with {args.workers} workers...", flush=True)
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(process_one_chr, ch, urls[ch]["url"], urls[ch]["size"], probes_by_chr[ch], lo_by_chr[ch], args.force): ch
                for ch in chrs_sorted
            }
            for fut in as_completed(futs):
                ch, nh, dt, cached = fut.result()
                if cached:
                    print(f"[{ch:5s}] CACHED ({nh:,} hits)", flush=True)

    # Merge if all 24 chromosomes exist
    present = [ch for ch in ALL_CHRS if (BY_CHR_DIR / f"{ch}.tsv.gz").exists()]
    if len(present) == len(ALL_CHRS):
        print(f"Merging all {len(present)} chromosomes into {OUT_MERGED.name}...", flush=True)
        tot = 0; tot_ind = 0
        with gzip.open(OUT_MERGED, "wt") as out:
            hdr_written = False
            for ch in ALL_CHRS:
                with gzip.open(BY_CHR_DIR / f"{ch}.tsv.gz", "rt") as f:
                    hdr = f.readline()
                    if not hdr_written:
                        out.write(hdr)
                        hdr_written = True
                    for line in f:
                        out.write(line)
                        tot += 1
                        if line.split("\t")[5] == "1":
                            tot_ind += 1
        print(f"ALL 24 CHROMOSOMES MERGED! Total variant-probe records (MAF>=0.5%): {tot:,} (INDEL={tot_ind:,}) in {time.time()-t0:.1f}s!", flush=True)

if __name__ == "__main__":
    main()
