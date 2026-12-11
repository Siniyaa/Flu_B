#!/usr/bin/env python3
"""Screen a consensus alignment for vaccine-strain contamination and chimeras.

Rationale
---------
Local sequencing of the study cohort was affected by carryover of the vaccine
strain B/Brisbane/60/2008. Contaminated consensus sequences are genuine
sequences of the wrong virus, so they pass ordinary quality control and are only
detectable by comparison against the contaminant itself. This script reproduces
the screen: for every record it reports the distance to the contaminant and to
the study reference, classifies the record, and flags chimeric consensus
sequences in which some windows match the contaminant and others the true virus.

Usage
-----
    python scripts/qc_contaminant_screen.py alignment.fasta \
        --contaminant B/Brisbane/60/2008 \
        --reference B/Austria/1359417/2021 \
        --out results/qc_contaminant_screen.csv

Thresholds are explicit arguments rather than hidden constants; the defaults are
those used for the study cohort and should be re-checked for any other dataset.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from sequence_io import codetermined_length, nucleotide_distance, read_fasta


def window_assignments(seq: str, contaminant: str, reference: str, window: int) -> list[str]:
    """Classify each alignment window as contaminant-like, reference-like or ambiguous."""
    calls: list[str] = []
    for start in range(0, len(seq), window):
        chunk = slice(start, start + window)
        d_cont = nucleotide_distance(seq[chunk], contaminant[chunk])
        d_ref = nucleotide_distance(seq[chunk], reference[chunk])
        if d_cont == d_ref:
            calls.append("ambiguous")
        else:
            calls.append("contaminant" if d_cont < d_ref else "reference")
    return calls


def classify(d_cont: int, d_ref: int, threshold: int) -> str:
    if d_cont <= threshold and d_cont < d_ref:
        return "contaminant"
    return "retained"


def screen(path: Path, contaminant: str, reference: str, threshold: int, window: int) -> list[dict]:
    records = read_fasta(path)
    for required in (contaminant, reference):
        if required not in records:
            raise SystemExit(f"identifier not present in alignment: {required}")
    cont_seq = records[contaminant]
    ref_seq = records[reference]
    rows: list[dict] = []
    for name, seq in records.items():
        if name in (contaminant, reference):
            continue
        d_cont = nucleotide_distance(seq, cont_seq)
        d_ref = nucleotide_distance(seq, ref_seq)
        calls = window_assignments(seq, cont_seq, ref_seq, window)
        informative = [c for c in calls if c != "ambiguous"]
        chimeric = len(set(informative)) > 1 and min(
            informative.count("contaminant"), informative.count("reference")
        ) >= 2
        status = classify(d_cont, d_ref, threshold)
        if status == "retained" and chimeric:
            status = "chimera"
        rows.append(
            {
                "sequence": name,
                "codetermined_sites": codetermined_length(seq, ref_seq),
                "distance_to_contaminant": d_cont,
                "distance_to_reference": d_ref,
                "contaminant_windows": informative.count("contaminant"),
                "reference_windows": informative.count("reference"),
                "status": status,
            }
        )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("--contaminant", required=True, help="identifier of the contaminant sequence in the alignment")
    parser.add_argument("--reference", required=True, help="identifier of the study reference sequence")
    parser.add_argument("--threshold", type=int, default=10, help="maximum distance to the contaminant for a contaminant call")
    parser.add_argument("--window", type=int, default=200, help="alignment window used for the chimera check")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = screen(args.alignment, args.contaminant, args.reference, args.threshold, args.window)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    counts: dict[str, int] = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    for status in sorted(counts):
        print(f"{status}: {counts[status]}")
    print(f"written: {args.out}")


if __name__ == "__main__":
    main()
