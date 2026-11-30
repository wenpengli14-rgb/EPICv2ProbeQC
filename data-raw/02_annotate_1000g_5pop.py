#!/usr/bin/env python3
"""
EPICv2ProbeQC data-raw Step 02:
Stream 1000 Genomes GRCh38 SNV+INDEL sites VCF (all 5 super-populations: EAS, EUR, AFR, SAS, AMR + ALL)
against ALL ~930K sequence-verified GRCh38 50-bp probe spans + SBE positions.

Keeps every variant with MAF >= 0.01 in ANY of the 6 populations overlapping [probe_start..probe_end] or SBE,
computing exact 3'-end distance (0..50 bp), is_indel, and bisulfite-conversion neutrality (bs_neutral)!
"""
import bisect, csv, gzip, os, time
from collections import defaultdict
from pathlib import Path

CACHE = Path(__file__).resolve().parent / "cache"
ALN_PATH = CACHE / "epicv2_930k_aligned_hg38.tsv.gz"
VCF_PATH = CACHE / "1kg_grch38_sites.vcf.gz"
OUT_PATH = CACHE / "epicv2_930k_1kg_5pop_variants.tsv.gz"

t0 = time.time()

# 1. Load all ~930K aligned probe coordinates sorted by min(probe_start, sbe_pos) per chromosome
probes_by_chr = defaultdict(list)
n_p = 0
with gzip.open(ALN_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        ch = r["chr"].replace("chr", "")
        pos_cpg = int(r["pos_hg38"])
        p_st = int(r["probe_start"])
        p_en = int(r["probe_end"])
        sbe  = int(r["sbe_pos"])
        lo   = min(p_st, sbe)
        hi   = max(p_en, sbe)
        probes_by_chr[ch].append((lo, hi, r["v2_id"], r["true_strand_hg38"], r["bs_conv_strand"], p_st, p_en, sbe, r["type"], pos_cpg))
        n_p += 1

lo_by_chr = {}
for ch in probes_by_chr:
    probes_by_chr[ch].sort(key=lambda x: x[0])
    lo_by_chr[ch] = [x[0] for x in probes_by_chr[ch]]
print(f"Loaded {n_p:,} aligned EPIC v2 probes across {len(probes_by_chr)} chromosomes ({time.time()-t0:.1f}s).")

def parse_maf(info_str):
    """Fast INFO parser for AF, EAS_AF, EUR_AF, AFR_AF, SAS_AF, AMR_AF -> MAF = min(af, 1-af)."""
    afs = {"AF": 0.0, "EAS_AF": 0.0, "EUR_AF": 0.0, "AFR_AF": 0.0, "SAS_AF": 0.0, "AMR_AF": 0.0}
    for tok in info_str.split(";"):
        if tok.startswith(("AF=", "EAS_AF=", "EUR_AF=", "AFR_AF=", "SAS_AF=", "AMR_AF=")):
            k, v = tok.split("=", 1)
            if "," in v:
                v = v.split(",", 1)[0]
            try:
                fval = float(v)
                afs[k] = min(fval, 1.0 - fval)
            except ValueError:
                pass
    return afs

# 2. Stream 1kg_grch38_sites.vcf.gz once (fast pre-filter: check position overlap BEFORE parsing INFO!)
out = gzip.open(OUT_PATH, "wt")
out.write("\t".join([
    "v2_id", "chr", "var_pos", "ref", "alt", "is_indel", "dist_3prime", "bs_neutral",
    "maf_ALL", "maf_EAS", "maf_EUR", "maf_AFR", "maf_SAS", "maf_AMR"
]) + "\n")

n_vcf = 0
n_hits = 0
n_indels = 0
n_bs_neu = 0
unique_probes = set()
last_chr = None

with gzip.open(VCF_PATH, "rt") as f:
    for line in f:
        if line[0] == "#":
            continue
        n_vcf += 1
        p0 = line.find("\t")
        ch = line[:p0].replace("chr", "")
        if ch != last_chr:
            if last_chr is not None:
                print(f"  Finished chr{last_chr:2s} | cum vcf={n_vcf:,}, probe-var hits={n_hits:,}, unique probes={len(unique_probes):,} ({time.time()-t0:.1f}s)", flush=True)
            last_chr = ch
        if ch not in probes_by_chr:
            continue
        p1 = line.find("\t", p0 + 1)
        vpos = int(line[p0+1:p1])

        # Fast window check: any probe whose lo is within [vpos - 60, vpos + 50]?
        los = lo_by_chr[ch]
        plist = probes_by_chr[ch]
        idx0 = bisect.bisect_left(los, vpos - 60)
        if idx0 >= len(los) or los[idx0] > vpos + 50:
            continue

        # Parse full fields ONLY for variants near a probe!
        pts = line.rstrip("\n").split("\t")
        ref = pts[3].upper()
        alt = pts[4].upper()
        if "," in alt:
            continue
        v_end = vpos + max(len(ref), len(alt)) - 1
        is_indel = 1 if (len(ref) != 1 or len(alt) != 1) else 0

        # Check exact overlap with any candidate probe
        idx1 = bisect.bisect_right(los, v_end)
        overlaps = []
        for j in range(idx0, idx1):
            lo, hi, v2_id, true_st, bs_st, p_st, p_en, sbe, ptype, pos_cpg = plist[j]
            if v_end < lo or vpos > hi:
                continue
            # Compute exact 3'-end distance d in [0, 50]:
            #   true_st == '+': SBE is at left of probe -> d = pos - sbe (0=SBE, 1..50=probe body)
            #   true_st == '-': SBE is at right of probe -> d = sbe - pos (0=SBE, 1..50=probe body)
            if not is_indel:
                d = (vpos - sbe) if true_st == "+" else (sbe - vpos)
            else:
                d1 = (vpos - sbe) if true_st == "+" else (sbe - vpos)
                d2 = (v_end - sbe) if true_st == "+" else (sbe - v_end)
                pts_in = [x for x in range(min(d1, d2), max(d1, d2) + 1) if 0 <= x <= 50]
                if not pts_in:
                    continue
                d = min(pts_in)
            if 0 <= d <= 50:
                on_target_cpg = (vpos <= pos_cpg + 1 and v_end >= pos_cpg)
                overlaps.append((v2_id, bs_st, d, on_target_cpg))

        if not overlaps:
            continue

        afs = parse_maf(pts[7])
        if max(afs.values()) < 0.01:
            continue

        pair = "/".join(sorted([ref, alt])) if not is_indel else "INDEL"
        for v2_id, bs_st, d, on_target_cpg in overlaps:
            # Bisulfite-neutral ONLY for non-INDEL SNVs outside BOTH SBE (d=0) AND the target CpG dinucleotide [pos_cpg, pos_cpg+1]!
            bs_neu = 1 if (not is_indel and d >= 1 and not on_target_cpg and ((bs_st == "+" and pair == "C/T") or (bs_st == "-" and pair == "A/G"))) else 0
            out.write(f"{v2_id}\tchr{ch}\t{vpos}\t{ref}\t{alt}\t{is_indel}\t{d}\t{bs_neu}\t"
                      f"{afs['AF']:.4f}\t{afs['EAS_AF']:.4f}\t{afs['EUR_AF']:.4f}\t{afs['AFR_AF']:.4f}\t{afs['SAS_AF']:.4f}\t{afs['AMR_AF']:.4f}\n")
            n_hits += 1
            if is_indel: n_indels += 1
            if bs_neu: n_bs_neu += 1
            unique_probes.add(v2_id)

out.close()
print(f"\nDONE ({time.time()-t0:.1f}s)!")
print(f"  Total 1000G GRCh38 variants scanned : {n_vcf:,}")
print(f"  Total probe-variant hits (MAF>=1%)  : {n_hits:,} (INDELs={n_indels:,}, BS_neutral={n_bs_neu:,})")
print(f"  Unique EPIC v2 probes with >=1 hit  : {len(unique_probes):,}")
