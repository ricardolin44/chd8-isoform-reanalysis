#!/usr/bin/env python3
"""
Coordinate-level rMATS vs SUPPA overlap - NOT gene-name overlap.

Every previously-reported rMATS/SUPPA overlap number in this project was
computed by intersecting gene SYMBOL or GeneID sets - i.e. "both methods
flagged something in this gene", never "both methods flagged the SAME
splicing event". This script checks the stronger claim directly, by
matching actual genomic coordinates.

Coordinate correspondence (empirically validated against real matched
events for SE/A3SS/MXE before writing this, not assumed from memory):
rMATS reports 0-based start / 1-based-inclusive end coordinates (BED-like);
SUPPA's event_id embeds 1-based coordinates directly. Converting every
rMATS "*_0base"/ES-suffixed start column by +1 and leaving end columns
(*End/EE-suffixed) unchanged makes the two directly comparable. Confirmed
in 3/3 spot checks (one SE, one A3SS and one MXE event)
that SUPPA's embedded coordinate set is then an exact SUBSET of rMATS's
adjusted coordinate set - used here as the match rule instead of a
type-specific semantic column mapping (safer given SUPPA's event_id omits
some columns entirely for A5SS/A3SS/MXE, only including the coordinates
that actually define that event type).
"""
import csv
import re
import os

PROJECT_DIR = os.path.expanduser("/path/to/autism_isoform/yim_chd8_isoform_analysis")
STAGE = "P25"
RMATS_DIR = f"{PROJECT_DIR}/07_downstream_analysis/rmats/{STAGE}"
SUPPA_DIR = f"{PROJECT_DIR}/07_downstream_analysis/suppa/{STAGE}"

FDR_CUTOFF = 0.05
DPSI_CUTOFF = 0.1  # matches the established crossref convention (05_cross_reference_rmats.R)

# rMATS event type -> (SUPPA event type, start columns to +1, end columns as-is)
TYPE_MAP = {
    "SE":   ("SE", ["exonStart_0base", "upstreamES", "downstreamES"], ["exonEnd", "upstreamEE", "downstreamEE"]),
    "A5SS": ("A5", ["longExonStart_0base", "shortES", "flankingES"], ["longExonEnd", "shortEE", "flankingEE"]),
    "A3SS": ("A3", ["longExonStart_0base", "shortES", "flankingES"], ["longExonEnd", "shortEE", "flankingEE"]),
    "MXE":  ("MX", ["1stExonStart_0base", "2ndExonStart_0base", "upstreamES", "downstreamES"],
                   ["1stExonEnd", "2ndExonEnd", "upstreamEE", "downstreamEE"]),
    "RI":   ("RI", ["riExonStart_0base", "upstreamES", "downstreamES"], ["riExonEnd", "upstreamEE", "downstreamEE"]),
}


def load_rmats_significant(event_type):
    start_cols, end_cols = TYPE_MAP[event_type][1], TYPE_MAP[event_type][2]
    f = f"{RMATS_DIR}/{event_type}.MATS.JC.txt"
    events = []
    with open(f, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            try:
                fdr = float(row["FDR"])
                dpsi = float(row["IncLevelDifference"])
            except (ValueError, TypeError):
                continue
            if fdr <= FDR_CUTOFF and abs(dpsi) >= DPSI_CUTOFF:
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


def parse_suppa_event_id(event_id, suppa_type):
    # e.g. <ENSMUSG id>.<version>;SE:<chr>:<e1>-<s2>:<e2>-<s3>:<strand>
    gene_id, rest = event_id.split(";", 1)
    parts = rest.split(":")
    et = parts[0]
    chrom = parts[1]
    strand = parts[-1]
    coord_fields = parts[2:-1]
    coords = set()
    for field in coord_fields:
        for num in re.findall(r"\d+", field):
            coords.add(int(num))
    return gene_id, chrom, strand, coords


def load_suppa_significant(suppa_type):
    f = f"{SUPPA_DIR}/{STAGE}_{suppa_type}_diffsplice.dpsi"
    events = []
    with open(f, newline="") as fh:
        next(fh)  # header
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            event_id, dpsi_s, pval_s = parts[0], parts[1], parts[2]
            try:
                dpsi = float(dpsi_s)
                pval = float(pval_s)
            except ValueError:
                continue
            if pval <= FDR_CUTOFF and abs(dpsi) >= DPSI_CUTOFF:
                gene_id, chrom, strand, coords = parse_suppa_event_id(event_id, suppa_type)
                events.append({
                    "GeneID": gene_id, "chr": chrom, "strand": strand,
                    "coords": coords, "dPSI": dpsi, "pval": pval, "event_id": event_id,
                })
    return events


total_rmats = 0
total_coord_match = 0
total_gene_match_only = 0
total_no_match = 0
detail_rows = []

for rmats_et, (suppa_et, _, _) in TYPE_MAP.items():
    rmats_events = load_rmats_significant(rmats_et)
    suppa_events = load_suppa_significant(suppa_et)
    print(f"{rmats_et}/{suppa_et}: {len(rmats_events)} rMATS-significant events, {len(suppa_events)} SUPPA-significant events")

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
        elif len(candidates) > 0:
            total_gene_match_only += 1
            status = "gene_match_only"
        else:
            total_no_match += 1
            status = "no_match"
        detail_rows.append({
            "EventType": rmats_et, "GeneID": re_["GeneID"], "geneSymbol": re_["geneSymbol"],
            "rMATS_ID": re_["ID"], "rMATS_dPSI": re_["dPSI"], "rMATS_FDR": re_["FDR"],
            "status": status,
            "matched_SUPPA_event_id": coord_match["event_id"] if coord_match else "",
            "matched_SUPPA_dPSI": coord_match["dPSI"] if coord_match else "",
        })

print(f"\n=== TOTAL across all 5 event types ===")
print(f"rMATS-significant events: {total_rmats}")
print(f"  Coordinate-level match with a SUPPA-significant event: {total_coord_match} ({100*total_coord_match/total_rmats:.2f}%)")
print(f"  Same gene has a SUPPA hit, but NO matching coordinates: {total_gene_match_only} ({100*total_gene_match_only/total_rmats:.2f}%)")
print(f"  No match at all (gene or coordinate):                  {total_no_match} ({100*total_no_match/total_rmats:.2f}%)")

out_file = f"{PROJECT_DIR}/07_downstream_analysis/rmats_suppa_crossref/coordinate_level_overlap_{STAGE}.csv"
with open(out_file, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(detail_rows[0].keys()))
    writer.writeheader()
    writer.writerows(detail_rows)
print(f"\nWrote {len(detail_rows)} rows -> {out_file}")
