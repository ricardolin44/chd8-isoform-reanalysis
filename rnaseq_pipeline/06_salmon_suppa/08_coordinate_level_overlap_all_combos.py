#!/usr/bin/env python3
"""
Coordinate-level rMATS vs SUPPA overlap - all 9 yim combos (3 stages x
{pooled, male, female}), with the corrected SUPPA sign convention applied
inline. Supersedes 07_coordinate_level_overlap.py (which only did one stage
at a time, and needed a separate post-hoc patch for the sign correction) -
same matching logic, extended to loop and to compute SUPPA_dPSI_corrected/
direction_agrees directly rather than patching afterward. Mirrors
canales_chd8_isoform_analysis/01_scripts/08_cross_pipeline_comparison/04_coordinate_level_overlap.py's
structure for consistency across the two projects.

Purpose of this specific run: compare pooled vs sex-split cohorts. Sex-split
combos (n=3/genotype) are already known to hit SUPPA's small-n p-value floor
(~0.059, above the p<0.05 cutoff - see suppa_small_n_pvalue_floor memory
note) so SUPPA calls almost nothing significant there - expect near-zero
coordinate matches for male/female regardless of biology, not because
rMATS and SUPPA disagree more in sex-split data.

SUPPA sign: dPSI = PSI(Cond2) - PSI(Cond1) per the official comprna/SUPPA
README; 04_run_suppa_diffsplice.sh passes Cond1=Chd8_het, Cond2=WT, so raw
dPSI = PSI(WT)-PSI(Chd8_het) - negated here to match rMATS's IncLevelDifference
(Chd8_het-WT) direction, confirmed empirically across all 3 stages in this
project already (see suppa_dpsi_sign_inverted memory note).

Coordinate correspondence: rMATS 0-based start columns +1, end columns
unchanged, matches SUPPA's embedded 1-based coordinates as an exact subset.
"""
import csv
import re
import os

PROJECT_DIR = os.path.expanduser("/path/to/autism_isoform/yim_chd8_isoform_analysis")
RMATS_BASE = f"{PROJECT_DIR}/07_downstream_analysis/rmats"
SUPPA_BASE = f"{PROJECT_DIR}/07_downstream_analysis/suppa"
OUT_DIR = f"{PROJECT_DIR}/07_downstream_analysis/rmats_suppa_crossref"

FDR_CUTOFF = 0.05
RMATS_DPSI_CUTOFF = 0.2  # updated 2026-07-31 per user request (was 0.1)
SUPPA_DPSI_CUTOFF = 0.2  # updated 2026-07-31 to match rMATS's new threshold, per user request (was 0.1)

STAGES = ["E12.5", "E17.5", "P25"]
COHORTS = ["", "_male", "_female"]  # "" = pooled
COMBOS = [f"{stage}{cohort}" for stage in STAGES for cohort in COHORTS]

TYPE_MAP = {
    "SE":   ("SE", ["exonStart_0base", "upstreamES", "downstreamES"], ["exonEnd", "upstreamEE", "downstreamEE"]),
    "A5SS": ("A5", ["longExonStart_0base", "shortES", "flankingES"], ["longExonEnd", "shortEE", "flankingEE"]),
    "A3SS": ("A3", ["longExonStart_0base", "shortES", "flankingES"], ["longExonEnd", "shortEE", "flankingEE"]),
    "MXE":  ("MX", ["1stExonStart_0base", "2ndExonStart_0base", "upstreamES", "downstreamES"],
                   ["1stExonEnd", "2ndExonEnd", "upstreamEE", "downstreamEE"]),
    "RI":   ("RI", ["riExonStart_0base", "upstreamES", "downstreamES"], ["riExonEnd", "upstreamEE", "downstreamEE"]),
}


def load_rmats_significant(rmats_dir, event_type):
    start_cols, end_cols = TYPE_MAP[event_type][1], TYPE_MAP[event_type][2]
    f = f"{rmats_dir}/{event_type}.MATS.JC.txt"
    events = []
    with open(f, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            try:
                fdr = float(row["FDR"])
                dpsi = float(row["IncLevelDifference"])
            except (ValueError, TypeError):
                continue
            if fdr <= FDR_CUTOFF and abs(dpsi) >= RMATS_DPSI_CUTOFF:
                coords = set()
                for c in start_cols:
                    coords.add(int(row[c]) + 1)
                for c in end_cols:
                    coords.add(int(row[c]))
                events.append({
                    "GeneID": row["GeneID"], "geneSymbol": row["geneSymbol"],
                    "chr": row["chr"], "strand": row["strand"],
                    "coords": coords, "dPSI": dpsi, "FDR": fdr, "ID": row["ID"],
                })
    return events


def parse_suppa_event_id(event_id):
    gene_id, rest = event_id.split(";", 1)
    parts = rest.split(":")
    chrom = parts[1]
    strand = parts[-1]
    coord_fields = parts[2:-1]
    coords = set()
    for field in coord_fields:
        for num in re.findall(r"\d+", field):
            coords.add(int(num))
    return gene_id, chrom, strand, coords


def load_suppa_significant(suppa_dir, combo, suppa_type):
    f = f"{suppa_dir}/{combo}_{suppa_type}_diffsplice.dpsi"
    events = []
    if not os.path.exists(f):
        return events
    with open(f, newline="") as fh:
        next(fh)
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            event_id, dpsi_s, pval_s = parts[0], parts[1], parts[2]
            try:
                dpsi_raw = float(dpsi_s)
                pval = float(pval_s)
            except ValueError:
                continue
            if pval <= FDR_CUTOFF and abs(dpsi_raw) >= SUPPA_DPSI_CUTOFF:
                gene_id, chrom, strand, coords = parse_suppa_event_id(event_id)
                dpsi_corrected = -dpsi_raw
                events.append({
                    "GeneID": gene_id, "chr": chrom, "strand": strand,
                    "coords": coords, "dPSI_corrected": dpsi_corrected, "event_id": event_id,
                })
    return events


all_detail_rows = []
per_combo_summary = []

for combo in COMBOS:
    rmats_dir = f"{RMATS_BASE}/{combo}"
    suppa_dir = f"{SUPPA_BASE}/{combo}"

    total_rmats = 0
    total_coord_match = 0
    total_gene_match_only = 0
    total_direction_agree = 0
    n_suppa_sig_total = 0

    for rmats_et, (suppa_et, _, _) in TYPE_MAP.items():
        rmats_events = load_rmats_significant(rmats_dir, rmats_et)
        suppa_events = load_suppa_significant(suppa_dir, combo, suppa_et)
        n_suppa_sig_total += len(suppa_events)
        suppa_by_gene = {}
        for se in suppa_events:
            suppa_by_gene.setdefault(se["GeneID"], []).append(se)

        for re_ in rmats_events:
            total_rmats += 1
            candidates = suppa_by_gene.get(re_["GeneID"], [])
            coord_match = None
            for se in candidates:
                if se["chr"] == re_["chr"] and se["strand"] == re_["strand"] and se["coords"].issubset(re_["coords"]):
                    coord_match = se
                    break
            if coord_match is not None:
                total_coord_match += 1
                status = "coordinate_match"
                agrees = (coord_match["dPSI_corrected"] > 0) == (re_["dPSI"] > 0)
                if agrees:
                    total_direction_agree += 1
            elif len(candidates) > 0:
                total_gene_match_only += 1
                status = "gene_match_only"
                agrees = None
            else:
                status = "no_match"
                agrees = None

            all_detail_rows.append({
                "combo": combo, "EventType": rmats_et, "GeneID": re_["GeneID"],
                "geneSymbol": re_["geneSymbol"], "rMATS_ID": re_["ID"], "rMATS_dPSI": re_["dPSI"],
                "rMATS_FDR": re_["FDR"], "status": status,
                "matched_SUPPA_event_id": coord_match["event_id"] if coord_match else "",
                "SUPPA_dPSI_corrected": coord_match["dPSI_corrected"] if coord_match else "",
                "direction_agrees": ("TRUE" if agrees else "FALSE") if agrees is not None else "",
            })

    pct = 100 * total_coord_match / total_rmats if total_rmats else 0
    per_combo_summary.append({
        "combo": combo, "cohort": "pooled" if "_" not in combo else combo.split("_", 1)[1],
        "n_rMATS_significant": total_rmats, "n_SUPPA_significant": n_suppa_sig_total,
        "n_coordinate_match": total_coord_match, "pct_coordinate_match": round(pct, 3),
        "n_gene_match_only": total_gene_match_only,
        "n_direction_agree_of_coord_matches": total_direction_agree,
    })
    print(f"{combo}: {total_rmats} rMATS-sig, {n_suppa_sig_total} SUPPA-sig events, "
          f"{total_coord_match} coord-match ({pct:.3f}%), {total_direction_agree}/{total_coord_match} agree in direction")

detail_file = f"{OUT_DIR}/coordinate_level_overlap_all_combos.csv"
with open(detail_file, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(all_detail_rows[0].keys()))
    writer.writeheader()
    writer.writerows(all_detail_rows)

summary_file = f"{OUT_DIR}/coordinate_level_overlap_summary_all_combos.csv"
with open(summary_file, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(per_combo_summary.keys()) if False else list(per_combo_summary[0].keys()))
    writer.writeheader()
    writer.writerows(per_combo_summary)

print(f"\nWrote {len(all_detail_rows)} detail rows -> {detail_file}")
print(f"Wrote {len(per_combo_summary)} combo summary rows -> {summary_file}")
