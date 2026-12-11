#!/usr/bin/env python3
"""Apply the genotypic antiviral marker panel and report carriage with intervals.

The panel is declared in config/antiviral_panel.json: 34 neuraminidase positions
in B numbering, three polymerase acidic positions and one polymerase basic 1
position, each with the residue carried by the reference. Every panel position is
verified against the reference residue before use, because marker tables compiled
from influenza A cannot be transferred to influenza B without that check: a
position at which influenza B already carries the substituted residue would score
every virus as a carrier.

Carriage is reported with Wilson confidence intervals, so a zero is reported as a
bounded upper limit rather than as an absence. Panel performance against recorded
inhibition phenotype is computed when a phenotype table is supplied.

Usage
-----
    python scripts/antiviral_panel_screen.py \
        --protein NA=na_protein_aligned.fasta --protein PA=pa_protein_aligned.fasta \
        --panel config/antiviral_panel.json --reference B/Austria/1359417/2021 \
        --out results/panel_calls.csv --summary-out results/panel_carriage.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

from sequence_io import read_fasta, translate


def wilson_interval(successes: int, total: int, z: float = 1.959963985) -> tuple[float, float]:
    """Wilson score interval; defined for zero counts, unlike the normal approximation."""
    if total == 0:
        return (0.0, 1.0)
    p = successes / total
    denominator = 1 + z * z / total
    centre = (p + z * z / (2 * total)) / denominator
    half = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total)) / denominator
    return (max(0.0, centre - half), min(1.0, centre + half))


def verify_reference(panel: dict, proteins: dict[str, dict[str, str]], reference: str) -> list[str]:
    """Check that the reference carries the declared residue at every panel position."""
    problems: list[str] = []
    for segment, positions in panel["positions"].items():
        records = proteins.get(segment)
        if records is None:
            continue
        if reference not in records:
            problems.append(f"{segment}: reference {reference} absent from alignment")
            continue
        ref_seq = records[reference]
        for item in positions:
            idx = int(item["position"]) - 1
            observed = ref_seq[idx] if idx < len(ref_seq) else "?"
            if observed != item["reference_residue"]:
                problems.append(
                    f"{item['label']}: declared {item['reference_residue']}, reference carries {observed}"
                )
    return problems


def call_panel(panel: dict, proteins: dict[str, dict[str, str]], reference: str, masked: set[int]) -> list[dict]:
    specimens: set[str] = set()
    for records in proteins.values():
        specimens.update(name for name in records if name != reference)
    rows: list[dict] = []
    for name in sorted(specimens):
        row: dict[str, str] = {"specimen": name}
        for segment, positions in panel["positions"].items():
            records = proteins.get(segment)
            for item in positions:
                label = item["label"]
                if segment == "NA" and int(item["position"]) in masked:
                    row[label] = "masked"
                    continue
                if records is None or name not in records:
                    row[label] = "not sequenced"
                    continue
                seq = records[name]
                idx = int(item["position"]) - 1
                residue = seq[idx] if idx < len(seq) else "-"
                if residue in "-X":
                    row[label] = "unresolved"
                elif residue == item["reference_residue"]:
                    row[label] = "WT"
                else:
                    row[label] = f"{item['reference_residue']}{item['position']}{residue}"
        rows.append(row)
    return rows


def carriage_summary(rows: list[dict], panel: dict) -> list[dict]:
    summary: list[dict] = []
    labels = [item["label"] for positions in panel["positions"].values() for item in positions]
    for label in labels:
        scorable = [r for r in rows if r.get(label) not in (None, "not sequenced", "unresolved", "masked")]
        carriers = [r for r in scorable if r[label] != "WT"]
        low, high = wilson_interval(len(carriers), len(scorable))
        summary.append(
            {
                "position": label,
                "scorable": len(scorable),
                "carriers": len(carriers),
                "percent": round(100 * len(carriers) / len(scorable), 3) if scorable else "",
                "ci_low_percent": round(100 * low, 3),
                "ci_high_percent": round(100 * high, 3),
                "substitutions": ";".join(sorted({r[label] for r in carriers})),
            }
        )
    return summary


def performance(rows: list[dict], phenotypes: dict[str, str], panel: dict) -> list[dict]:
    """Sensitivity and specificity of the panel against recorded inhibition phenotype."""
    labels = [item["label"] for positions in panel["positions"].values() for item in positions]
    tp = fp = tn = fn = 0
    for row in rows:
        phenotype = phenotypes.get(row["specimen"])
        if phenotype is None:
            continue
        resistant = phenotype.strip().lower() in {"resistant", "reduced", "reduced inhibition", "highly reduced inhibition"}
        carrier = any(row.get(label) not in (None, "WT", "unresolved", "masked", "not sequenced") for label in labels)
        if resistant and carrier:
            tp += 1
        elif resistant and not carrier:
            fn += 1
        elif not resistant and carrier:
            fp += 1
        else:
            tn += 1
    def ratio(numerator: int, denominator: int) -> dict:
        low, high = wilson_interval(numerator, denominator)
        return {
            "value_percent": round(100 * numerator / denominator, 2) if denominator else "",
            "ci_low_percent": round(100 * low, 2),
            "ci_high_percent": round(100 * high, 2),
            "numerator": numerator,
            "denominator": denominator,
        }
    return [
        {"metric": "sensitivity", **ratio(tp, tp + fn)},
        {"metric": "specificity", **ratio(tn, tn + fp)},
        {"metric": "positive predictive value", **ratio(tp, tp + fp)},
        {"metric": "negative predictive value", **ratio(tn, tn + fn)},
    ]


def parse_protein_arguments(values: list[str]) -> dict[str, Path]:
    mapping: dict[str, Path] = {}
    for value in values:
        if "=" not in value:
            raise SystemExit(f"expected SEGMENT=path, received: {value}")
        segment, path = value.split("=", 1)
        mapping[segment.strip().upper()] = Path(path)
    return mapping


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein", action="append", required=True, metavar="SEGMENT=FASTA")
    parser.add_argument("--panel", type=Path, default=Path("config/antiviral_panel.json"))
    parser.add_argument("--reference", required=True)
    parser.add_argument("--translate", action="store_true", help="inputs are aligned coding sequences")
    parser.add_argument("--phenotypes", type=Path, help="CSV with columns specimen,phenotype")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path)
    parser.add_argument("--performance-out", type=Path)
    args = parser.parse_args()

    panel = json.loads(args.panel.read_text(encoding="utf-8"))
    masked = {int(c) for c in panel.get("masked_neuraminidase_codons", [])}
    proteins: dict[str, dict[str, str]] = {}
    for segment, path in parse_protein_arguments(args.protein).items():
        records = read_fasta(path)
        if args.translate:
            records = {name: translate(seq) for name, seq in records.items()}
        proteins[segment] = records

    problems = verify_reference(panel, proteins, args.reference)
    if problems:
        print("panel verification failed; the reference does not carry the declared residue:")
        for problem in problems:
            print("  " + problem)
        raise SystemExit(1)
    print(f"panel verified against {args.reference}: "
          f"{sum(len(v) for v in panel['positions'].values())} positions")

    rows = call_panel(panel, proteins, args.reference, masked)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"written: {args.out}")

    if args.summary_out:
        summary = carriage_summary(rows, panel)
        with args.summary_out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(summary[0].keys()))
            writer.writeheader()
            writer.writerows(summary)
        print(f"written: {args.summary_out}")

    if args.phenotypes and args.performance_out:
        with args.phenotypes.open("r", encoding="utf-8", newline="") as handle:
            phenotypes = {row["specimen"]: row["phenotype"] for row in csv.DictReader(handle)}
        metrics = performance(rows, phenotypes, panel)
        with args.performance_out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(metrics[0].keys()))
            writer.writeheader()
            writer.writerows(metrics)
        print(f"written: {args.performance_out}")


if __name__ == "__main__":
    main()
