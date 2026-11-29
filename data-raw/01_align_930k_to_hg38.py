#!/usr/bin/env python3
"""
EPICv2ProbeQC data-raw Step 01:
Directly align ALL ~930,075 EPIC v2.0 50-bp ProbeSeqA sequences to UCSC GRCh38 reference DNA (hg38.fa.gz)
under strict bisulfite-conversion rules (never mixing C->T and G->A on the same strand!).

Determines for EVERY EPIC v2.0 probe (both ~726K shared and ~204K EPIC v2-novel probes):
  - true_strand_hg38 ('+' = probe extends right of CpG, '-' = probe extends left of CpG, matching minfi convention)
  - bs_conv_strand ('+' = genomic + strand underwent C->T conversion, '-' = genomic - strand underwent C->T conversion)
  - exact 1-based [probe_start, probe_end], sbe_pos, align_score (out of 50), strand_flipped vs official EPICv2anno v1.0.1!
"""
import csv, gzip, os, time
from collections import defaultdict
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
FA_PATH  = CACHE / "hg38.fa.gz"
V2_PATH  = CACHE / "epic_v2_anno_snps.tsv.gz"
V1_PATH  = CACHE / "epic_v1_anno_snps.tsv.gz"
OUT_PATH = CACHE / "epicv2_930k_aligned_hg38.tsv.gz"

t0 = time.time()
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def revcomp(s): return s.translate(COMP)[::-1]

# Strict single-strand bisulfite match scoring (4 modes):
#   mode '+_dir' : ProbeSeqA matches + DNA with C->T (p=='T' & d=='C', or p=='Y' & d=='C') -> bs_conv='+'
#   mode '+_rc'  : ProbeSeqA matches revcomp(+ DNA) with G->A (p=='A' & d=='G', or p=='R' & d=='G') -> bs_conv='+'
#   mode '-_dir' : ProbeSeqA matches revcomp(+ DNA) with C->T (p=='T' & d=='C', or p=='Y' & d=='C') -> bs_conv='-'
#   mode '-_rc'  : ProbeSeqA matches + DNA with G->A (p=='A' & d=='G', or p=='R' & d=='G') -> bs_conv='-'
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
    else:
        return best_m, "-"

# 1. Load EPIC v1 true strands for cross-check benchmark
v1_strand = {}
with gzip.open(V1_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        v1_strand[r["cpg"]] = (r["v1_strand"], r["v1_ProbeSeqA"].upper())

# 2. Load ALL EPIC v2 probes grouped by chromosome
probes_by_chr = defaultdict(list)
n_total = 0
with gzip.open(V2_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        ch = r["v2_chr"]
        pos = int(r["v2_pos"])
        probes_by_chr[ch].append((
            r["v2_id"], r["cpg"], pos, r["v2_strand"], r["v2_type"], r["v2_ProbeSeqA"].upper()
        ))
        n_total += 1
print(f"Loaded {n_total} EPIC v2.0 probes across {len(probes_by_chr)} chromosomes ({time.time()-t0:.1f}s).")

# 3. Stream hg38.fa.gz one chromosome at a time (minimal RAM!)
out = gzip.open(OUT_PATH, "wt")
out.write("\t".join([
    "v2_id", "cpg", "chr", "pos_hg38", "type", "v2_strand_orig",
    "true_strand_hg38", "bs_conv_strand", "probe_start", "probe_end", "sbe_pos",
    "align_score", "alt_side_score", "strand_flipped", "v1_shared_identical"
]) + "\n")

stats = defaultdict(int)

def process_chr(ch, seq_str):
    plist = probes_by_chr.get(ch)
    if not plist:
        return
    L = len(seq_str)
    for v2_id, cpg, pos, v2_st, ptype, pseq in plist:
        if len(pseq) != 50 or pos < 60 or pos + 60 >= L:
            stats["skipped_edge_or_len"] += 1
            continue
        # Candidate RIGHT ('+'): Type II [pos+1..pos+50], Type I [pos..pos+49] (1-based inclusive)
        # Candidate LEFT  ('-'): Type II [pos-49..pos],   Type I [pos-48..pos+1]
        if ptype == "II":
            r_start0 = pos          # 0-based start for 1-based pos+1
            l_start0 = pos - 50     # 0-based start for 1-based pos-49
        else:
            r_start0 = pos - 1      # 0-based start for 1-based pos
            l_start0 = pos - 49     # 0-based start for 1-based pos-48

        # Score exact span and +-1 bp offset for both sides to guarantee 50/50 precision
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

        flipped = (true_st != v2_st)
        is_v1_id = (cpg in v1_strand and v1_strand[cpg][1] == pseq)
        stats["aligned"] += 1
        if sc >= 48: stats["score_ge48"] += 1
        if sc == 50: stats["score_50"] += 1
        if flipped: stats["flipped"] += 1
        if is_v1_id:
            stats["v1_shared"] += 1
            if true_st == v1_strand[cpg][0]:
                stats["v1_agree"] += 1
        else:
            stats["v2_novel"] += 1
            if flipped: stats["v2_novel_flipped"] += 1

        out.write(f"{v2_id}\t{cpg}\t{ch}\t{pos}\t{ptype}\t{v2_st}\t{true_st}\t{bs_st}\t{p_start}\t{p_end}\t{sbe_pos}\t{sc}\t{alt_sc}\t{1 if flipped else 0}\t{1 if is_v1_id else 0}\n")

cur_chr = None
chunks = []
with gzip.open(FA_PATH, "rt") as f:
    for line in f:
        if line[0] == ">":
            if cur_chr in probes_by_chr:
                seq_s = "".join(chunks).upper()
                process_chr(cur_chr, seq_s)
                print(f"  Aligned {cur_chr:5s} ({len(probes_by_chr[cur_chr]):6d} probes, {time.time()-t0:.1f}s)")
            cur_chr = line[1:].strip().split()[0]
            chunks = []
        else:
            if cur_chr in probes_by_chr:
                chunks.append(line.strip())
    if cur_chr in probes_by_chr:
        seq_s = "".join(chunks).upper()
        process_chr(cur_chr, seq_s)
        print(f"  Aligned {cur_chr:5s} ({len(probes_by_chr[cur_chr]):6d} probes, {time.time()-t0:.1f}s)")

out.close()
print("\n================ ALL 930K EPIC v2.0 DIRECT GRCh38 ALIGNMENT SUMMARY ================")
for k, v in sorted(stats.items()):
    print(f"  {k:22s}: {v:,}")
if stats["aligned"]:
    print(f"  Overall score>=48/50 : {100*stats['score_ge48']/stats['aligned']:.2f}%")
    print(f"  Overall EPICv2anno Locations$strand mismatch vs minfi/GRCh38 side: {100*stats['flipped']/stats['aligned']:.2f}%")
if stats["v1_shared"]:
    print(f"  Agreement with EPIC v1 true strand (shared identical): {100*stats['v1_agree']/stats['v1_shared']:.4f}% ({stats['v1_agree']:,}/{stats['v1_shared']:,})")
if stats["v2_novel"]:
    print(f"  EPIC v2-NOVEL probes mismatched vs EPICv2anno Locations$strand   : {100*stats['v2_novel_flipped']/stats['v2_novel']:.2f}% ({stats['v2_novel_flipped']:,}/{stats['v2_novel']:,})")
print(f"Done in {time.time()-t0:.1f}s!")
