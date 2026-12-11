#!/usr/bin/env python3
"""Antigenic-site distance from the vaccine component.

For every haemagglutinin sequence the script counts amino-acid differences from
the reference at the 58 HA1 residues that make up the five antigenic sites of
influenza B (120-loop, 150-loop, 160-loop, 190-helix and 210-loop), using mature
HA1 numbering. Site definitions are read from config/antigenic_sites.json so the
residue set is declared in one place rather than written into the code.

Input is an aligned HA1 protein FASTA, or an aligned coding-sequence FASTA with
--translate. Output is one row per sequence plus an optional per-year summary
when a metadata file supplying collection dates is given.

Usage
-----
    python scripts/antigenic_distance.py ha1_aligned.fasta \
        --reference B/Austria/1359417/2021 \
        --sites config/antigenic_sites.json \
        --metadata metadata.tsv --date-column date \
        --out results/antigenic_distance.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from pathlib import Path

from sequence_io import read_fasta, translate


def site_positions(config: dict) -> dict[int, str]:
    """Return {mature HA1 position: site name} for every scored residue."""
    positions: dict[int, str] = {}
    for site, (start, end) in config["sites"].items():
        for pos in range(int(start), int(end) + 1):
            positions[pos] = site
    return positions


def distances(records: dict[str, str], reference: str, positions: dict[int, str]) -> list[dict]:
    ref = records[reference]
    rows: list[dict] = []
    for name, seq in records.items():
        if name == reference:
            continue
        differences: list[str] = []
        scorable = 0
        per_site: dict[str, int] = {site: 0 for site in set(positions.values())}
        for pos, site in sorted(positions.items()):
            idx = pos - 1
            if idx >= len(seq) or idx >= len(ref):
                continue
            query, subject = seq[idx], ref[idx]
            if query in "-X" or subject in "-X":
                continue
            scorable += 1
            if query != subject:
                differences.append(f"{subject}{pos}{query}")
                per_site[site] += 1
        row = {
            "sequence": name,
            "scored_residues": scorable,
            "antigenic_distance": len(differences),
            "substitutions": ";".join(differences),
        }
        row.update({f"site_{site}": per_site[site] for site in sorted(per_site)})
        rows.append(row)
    return rows


def summarise_by_year(rows: list[dict], dates: dict[str, str]) -> list[dict]:
    buckets: dict[str, list[int]] = {}
    for row in rows:
        date = dates.get(row["sequence"], "")
        year = date[:4]
        if len(year) == 4 and year.isdigit():
            buckets.setdefault(year, []).append(row["antigenic_distance"])
    summary = []
    for year in sorted(buckets):
        values = buckets[year]
        summary.append(
            {
                "year": year,
                "n": len(values),
                "mean_antigenic_distance": round(statistics.fmean(values), 3),
                "proportion_with_three_or_more": round(sum(v >= 3 for v in values) / len(values), 4),
            }
        )
    return summary


def read_metadata(path: Path, id_column: str, date_column: str) -> dict[str, str]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
        reader = csv.DictReader(handle, delimiter=delimiter)
        return {row[id_column]: row.get(date_column, "") for row in reader}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--sites", type=Path, default=Path("config/antigenic_sites.json"))
    parser.add_argument("--translate", action="store_true", help="input is an aligned coding sequence rather than protein")
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--id-column", default="strain")
    parser.add_argument("--date-column", default="date")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path)
    args = parser.parse_args()

    records = read_fasta(args.alignment)
    if args.translate:
        records = {name: translate(seq) for name, seq in records.items()}
    if args.reference not in records:
        raise SystemExit(f"reference not present in alignment: {args.reference}")

    config = json.loads(args.sites.read_text(encoding="utf-8"))
    positions = site_positions(config)
    rows = distances(records, args.reference, positions)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"scored residues per sequence: {len(positions)}")
    print(f"sequences: {len(rows)}")
    print(f"written: {args.out}")

    if args.metadata and args.summary_out:
        dates = read_metadata(args.metadata, args.id_column, args.date_column)
        summary = summarise_by_year(rows, dates)
        with args.summary_out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(summary[0].keys()))
            writer.writeheader()
            writer.writerows(summary)
        print(f"written: {args.summary_out}")


if __name__ == "__main__":
    main()
