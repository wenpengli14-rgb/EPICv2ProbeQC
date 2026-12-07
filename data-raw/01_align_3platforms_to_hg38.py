#!/usr/bin/env python3
"""
EPICv2ProbeQC v1.0.0 data-raw Step 01:
Unified direct bisulfite-aware GRCh38 alignment for ALL Illumina Infinium BeadChips:
  - HumanMethylation450K (485,512 probes)
  - MethylationEPIC v1.0 / 850K (865,859 probes)
  - MethylationEPIC v2.0 / 935K (930,075 probes)

Deduplicates by unique (chr_hg38, pos_hg38, type, ProbeSeqA) (~1.07M unique probe loci)
and aligns every 50-bp ProbeSeqA directly to UCSC hg38.fa.gz under strict single-strand
bisulfite-conversion rules (never mixing C->T and G->A on the same strand).
"""
import csv, gzip, time
from collections import defaultdict
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
FA_PATH = CACHE / "hg38.fa.gz"

t0 = time.time()
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def revcomp(s): return s.translate(COMP)[::-1]

def score_bisulfite(probe, dna):
    rc = revcomp(dna)
    s_pdir = 0; s_prc = 0; s_mdir = 0; s_mrc = 0
    for p, d, r in zip(probe, dna, rc):
        if p == d or (p in ("T", "Y") and d == "C"): s_pdir += 1
        if p == d or (p in ("A", "R") and d == "G"): s_mrc  += 1
        if p == r or (p in ("A", "R") and r == "G"): s_prc  += 1
        if p == r or (p in ("T", "Y") and r == "C"): s_mdir += 1
    best_p = max(s_pdir, s_prc)
    best_m = max(s_mdir, s_mrc)
    if best_p >= best_m:
        return best_p, "+"
    return best_m, "-"

VALID_CHRS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}

# 1. Load Zhou GRCh38 anchor positions for HM450 and EPIC v1
def load_zhou_hg38_anchors(path):
    anc = {}
    with gzip.open(path, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix_id  = hdr.index("Probe_ID")
        ix_chr = hdr.index("CpG_chrm")
        ix_beg = hdr.index("CpG_beg")
        for line in f:
            r = line.rstrip("\n").split("\t")
            ch = r[ix_chr]
            beg = r[ix_beg]
            if ch in VALID_CHRS and beg not in ("NA", ""):
                anc[r[ix_id]] = (ch, int(beg) + 1)
    return anc

print("1. Loading GRCh38 anchor positions for 450K and EPIC v1...")
anc_450 = load_zhou_hg38_anchors(CACHE / "HM450.hg38.manifest.tsv.gz")
anc_v1  = load_zhou_hg38_anchors(CACHE / "EPIC.hg38.manifest.tsv.gz")
print(f"   450K GRCh38 anchors: {len(anc_450):,} | EPIC v1 GRCh38 anchors: {len(anc_v1):,} ({time.time()-t0:.1f}s)")

# 2. Load Bioconductor manifests for all 3 platforms & build unique locus registry
# locus key: (chr_hg38, pos_hg38, type, ProbeSeqA) -> seq_id (1-based)
locus_to_id = {}
unique_loci = []  # (seq_id, chr, pos, type, pseq)
platform_rows = []  # (platform, probe_id, cpg, seq_id, orig_strand, chr_orig)

def register_platform(platform_name, anno_file, hg38_anchors=None):
    n_tot = 0; n_mapped = 0; n_unmapped = 0
    with gzip.open(CACHE / anno_file, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            n_tot += 1
            pid   = r["probe_id"]
            cpg   = r["cpg"]
            ptype = r["type"]
            pseq  = r["ProbeSeqA"].upper()
            ost   = r["strand"]
            if hg38_anchors is None:
                ch = r["chr"]
                pos = int(r["pos"]) if r["pos"] not in ("NA", "") else -1
            else:
                a = hg38_anchors.get(pid)
                if a is None:
                    n_unmapped += 1
                    platform_rows.append((platform_name, pid, cpg, 0, ost, r["chr"]))
                    continue
                ch, pos = a
            if ch not in VALID_CHRS or pos < 60 or len(pseq) != 50:
                n_unmapped += 1
                platform_rows.append((platform_name, pid, cpg, 0, ost, ch))
                continue
            key = (ch, pos, ptype, pseq)
            sid = locus_to_id.get(key)
            if sid is None:
                sid = len(unique_loci) + 1
                locus_to_id[key] = sid
                unique_loci.append((sid, ch, pos, ptype, pseq))
            platform_rows.append((platform_name, pid, cpg, sid, ost, ch))
            n_mapped += 1
    print(f"   {platform_name:6s}: total={n_tot:,} | mapped_hg38={n_mapped:,} | unmapped/edge={n_unmapped:,}")

print("2. Registering unique probe loci across 450K, EPIC v1, EPIC v2...")
register_platform("EPICv2", "epicv2_anno.tsv.gz", hg38_anchors=None)
register_platform("EPICv1", "epicv1_anno.tsv.gz", hg38_anchors=anc_v1)
register_platform("450K",   "hm450_anno.tsv.gz",  hg38_anchors=anc_450)
print(f"   TOTAL unique GRCh38 probe loci to align: {len(unique_loci):,} ({time.time()-t0:.1f}s)")

# 3. Group unique loci by chromosome and align directly to hg38.fa.gz
loci_by_chr = defaultdict(list)
for rec in unique_loci:
    loci_by_chr[rec[1]].append(rec)

aligned_strand = {}  # seq_id -> true_strand_hg38
stats = defaultdict(int)

out_u = gzip.open(CACHE / "all3_unique_aligned_hg38.tsv.gz", "wt")
out_u.write("\t".join([
    "seq_id", "chr", "pos_hg38", "type", "true_strand_hg38", "bs_conv_strand",
    "probe_start", "probe_end", "sbe_pos", "align_score", "alt_side_score"
]) + "\n")

def process_chr(ch, seq_str):
    plist = loci_by_chr.get(ch)
    if not plist:
        return
    L = len(seq_str)
    for sid, _, pos, ptype, pseq in plist:
        if pos < 60 or pos + 60 >= L:
            stats["skipped_edge"] += 1
            continue
        if ptype == "II":
            r_start0 = pos
            l_start0 = pos - 50
        else:
            r_start0 = pos - 1
            l_start0 = pos - 49

        best_R = (-1, "+", 0)
        for off in (0, -1, 1):
            sc, bs = score_bisulfite(pseq, seq_str[r_start0 + off : r_start0 + off + 50])
            if sc > best_R[0]:
                best_R = (sc, bs, off)

        best_L = (-1, "+", 0)
        for off in (0, -1, 1):
            sc, bs = score_bisulfite(pseq, seq_str[l_start0 + off : l_start0 + off + 50])
            if sc > best_L[0]:
                best_L = (sc, bs, off)

        if best_R[0] >= best_L[0]:
            true_st = "+"
            sc, bs_st, off = best_R
            alt_sc = best_L[0]
            p_start = (r_start0 + off) + 1
            p_end = p_start + 49
            sbe_pos = pos if ptype == "II" else (pos - 1)
        else:
            true_st = "-"
            sc, bs_st, off = best_L
            alt_sc = best_R[0]
            p_start = (l_start0 + off) + 1
            p_end = p_start + 49
            sbe_pos = (pos + 1) if ptype == "II" else (pos + 2)

        aligned_strand[sid] = true_st
        stats["aligned"] += 1
        if sc == 50: stats["score_50"] += 1
        if sc >= 48: stats["score_ge48"] += 1
        out_u.write(f"{sid}\t{ch}\t{pos}\t{ptype}\t{true_st}\t{bs_st}\t{p_start}\t{p_end}\t{sbe_pos}\t{sc}\t{alt_sc}\n")

print("3. Streaming hg38.fa.gz for direct 50-bp bisulfite-aware alignment...")
cur_chr = None
chunks = []
with gzip.open(FA_PATH, "rt") as f:
    for line in f:
        if line[0] == ">":
            if cur_chr in loci_by_chr:
                process_chr(cur_chr, "".join(chunks).upper())
                print(f"   Aligned {cur_chr:5s} ({len(loci_by_chr[cur_chr]):6d} unique loci, {time.time()-t0:.1f}s)", flush=True)
            cur_chr = line[1:].strip().split()[0]
            chunks = []
        else:
            if cur_chr in loci_by_chr:
                chunks.append(line.strip())
    if cur_chr in loci_by_chr:
        process_chr(cur_chr, "".join(chunks).upper())
        print(f"   Aligned {cur_chr:5s} ({len(loci_by_chr[cur_chr]):6d} unique loci, {time.time()-t0:.1f}s)", flush=True)
out_u.close()

# 4. Write platform mapping table
print("4. Writing platform_map_3platforms.tsv.gz...")
out_m = gzip.open(CACHE / "all3_probe_platform_map.tsv.gz", "wt")
out_m.write("platform\tprobe_id\tcpg\tseq_id\torig_strand\tstrand_flipped\tprobe_class\tis_sex\n")
flip_by_plat = defaultdict(lambda: [0, 0])
for plat, pid, cpg, sid, ost, ch in platform_rows:
    tst = aligned_strand.get(sid)
    if tst is not None:
        flp = 1 if (tst != ost) else 0
        flip_by_plat[plat][0] += 1
        flip_by_plat[plat][1] += flp
    else:
        flp = 0
        sid = 0
    pcls = "cg" if pid.startswith("cg") else ("ch" if pid.startswith("ch") else ("nv" if pid.startswith("nv") else "other"))
    isex = 1 if ch in ("chrX", "chrY") else 0
    out_m.write(f"{plat}\t{pid}\t{cpg}\t{sid}\t{ost}\t{flp}\t{pcls}\t{isex}\n")
out_m.close()

print("\n=== UNIFIED 3-PLATFORM GRCh38 ALIGNMENT SUMMARY ===")
print(f"  Aligned unique loci : {stats['aligned']:,}")
print(f"  Exact 50/50 match   : {stats['score_50']:,} ({100*stats['score_50']/max(1,stats['aligned']):.3f}%)")
print(f"  Score >= 48/50      : {stats['score_ge48']:,} ({100*stats['score_ge48']/max(1,stats['aligned']):.3f}%)")
for plat, (tot, flp) in sorted(flip_by_plat.items()):
    print(f"  {plat:6s} strand_flipped vs Bioconductor: {flp:,} / {tot:,} ({100*flp/max(1,tot):.2f}%)")
print(f"Done in {time.time()-t0:.1f}s!")
