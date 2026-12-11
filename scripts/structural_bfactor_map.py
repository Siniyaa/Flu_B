#!/usr/bin/env python3
"""Map per-residue variant frequency onto a structure and measure ligand distances.

Two operations are provided, both used for the structural figures:

bfactor
    Compute the percentage of cohort sequences differing from the reference at
    each residue and write that value into the temperature-factor column of a PDB
    file, so the colouring of a structural figure is reproducible from the
    deposited coordinates and the alignment alone. A PyMOL script that applies the
    colouring is written alongside.

distances
    Report the minimum atom-to-atom distance from each requested residue to a
    ligand, used to place substitutions relative to the inhibitor-binding site.

Residue numbering in deposited structures need not match the numbering used for
the sequence analysis. The chain sequence is therefore aligned to the reference
protein and the resulting offset is reported; it can be overridden with --offset.

Usage
-----
    python scripts/structural_bfactor_map.py bfactor 4FQM.pdb ha1_aligned.fasta \
        --reference B/Austria/1359417/2021 --chain A --out work/4FQM_frequency.pdb

    python scripts/structural_bfactor_map.py distances 4CPM.pdb \
        --ligand OSE --residues 342,378,407 --chain A
"""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

from sequence_io import read_fasta

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}


def parse_atoms(path: Path) -> list[dict]:
    atoms: list[dict] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atoms.append(
            {
                "record": line[:6].strip(),
                "name": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21].strip(),
                "resseq": line[22:26].strip(),
                "x": float(line[30:38]), "y": float(line[38:46]), "z": float(line[46:54]),
                "line": line,
            }
        )
    return atoms


def chain_sequence(atoms: list[dict], chain: str) -> dict[int, str]:
    sequence: dict[int, str] = {}
    for atom in atoms:
        if atom["record"] != "ATOM" or atom["chain"] != chain:
            continue
        if atom["resname"] not in THREE_TO_ONE:
            continue
        try:
            number = int(atom["resseq"])
        except ValueError:
            continue
        sequence.setdefault(number, THREE_TO_ONE[atom["resname"]])
    return sequence


def best_offset(structure: dict[int, str], reference: str) -> tuple[int, float]:
    """Find the offset that maximises identity between structure and reference numbering."""
    numbers = sorted(structure)
    best = (0, -1.0)
    for offset in range(-60, 61):
        matches = total = 0
        for number in numbers:
            index = number + offset - 1
            if 0 <= index < len(reference):
                total += 1
                matches += structure[number] == reference[index]
        if total >= 20:
            identity = matches / total
            if identity > best[1]:
                best = (offset, identity)
    return best


def variant_frequency(records: dict[str, str], reference: str) -> dict[int, float]:
    ref = records[reference]
    counts: dict[int, int] = defaultdict(int)
    scorable: dict[int, int] = defaultdict(int)
    for name, seq in records.items():
        if name == reference:
            continue
        for index, (query, subject) in enumerate(zip(seq, ref), start=1):
            if query in "-X" or subject in "-X":
                continue
            scorable[index] += 1
            if query != subject:
                counts[index] += 1
    return {
        position: 100.0 * counts[position] / scorable[position]
        for position in scorable
        if scorable[position] > 0
    }


def write_bfactor_pdb(path: Path, out: Path, chain: str, offset: int, frequency: dict[int, float]) -> int:
    written = 0
    lines_out: list[str] = []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[21].strip() == chain:
            try:
                number = int(line[22:26])
            except ValueError:
                lines_out.append(line)
                continue
            value = frequency.get(number + offset, 0.0)
            lines_out.append(f"{line[:60]}{value:6.2f}{line[66:]}")
            written += 1
        else:
            lines_out.append(line)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines_out) + "\n", encoding="utf-8")
    return written


def write_pymol_script(out: Path, pdb: Path, chain: str) -> None:
    script = f"""# Colour {pdb.name} by per-residue variant frequency held in the B-factor column.
load {pdb.name}
hide everything
show surface
spectrum b, white_yellow_orange_red, chain {chain}, minimum=0, maximum=80
set surface_quality, 1
set ray_shadows, 0
bg_color white
"""
    out.write_text(script, encoding="utf-8")


def minimum_distances(atoms: list[dict], chain: str, residues: list[int], ligand: str, offset: int) -> list[dict]:
    ligand_atoms = [a for a in atoms if a["resname"] == ligand]
    if not ligand_atoms:
        raise SystemExit(f"ligand not found in structure: {ligand}")
    rows: list[dict] = []
    for residue in residues:
        target = residue - offset
        selected = [a for a in atoms if a["chain"] == chain and a["resseq"] == str(target)]
        if not selected:
            rows.append({"residue": residue, "structure_residue": target, "minimum_distance_angstrom": ""})
            continue
        best = min(
            math.dist((a["x"], a["y"], a["z"]), (b["x"], b["y"], b["z"]))
            for a in selected
            for b in ligand_atoms
        )
        rows.append({"residue": residue, "structure_residue": target, "minimum_distance_angstrom": round(best, 2)})
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    b = sub.add_parser("bfactor")
    b.add_argument("pdb", type=Path)
    b.add_argument("alignment", type=Path)
    b.add_argument("--reference", required=True)
    b.add_argument("--chain", default="A")
    b.add_argument("--offset", type=int)
    b.add_argument("--out", type=Path, required=True)

    d = sub.add_parser("distances")
    d.add_argument("pdb", type=Path)
    d.add_argument("--ligand", required=True, help="residue name of the ligand, for example OSE")
    d.add_argument("--residues", required=True, help="comma-separated residue numbers in analysis numbering")
    d.add_argument("--chain", default="A")
    d.add_argument("--offset", type=int, default=0)

    args = parser.parse_args()
    atoms = parse_atoms(args.pdb)

    if args.command == "bfactor":
        records = read_fasta(args.alignment)
        if args.reference not in records:
            raise SystemExit(f"reference not present in alignment: {args.reference}")
        frequency = variant_frequency(records, args.reference)
        structure = chain_sequence(atoms, args.chain)
        if args.offset is None:
            offset, identity = best_offset(structure, records[args.reference])
            print(f"numbering offset {offset:+d} (identity {identity:.2%} over the aligned chain)")
        else:
            offset = args.offset
            print(f"numbering offset {offset:+d} (supplied)")
        written = write_bfactor_pdb(args.pdb, args.out, args.chain, offset, frequency)
        write_pymol_script(args.out.with_suffix(".pml"), args.out, args.chain)
        print(f"atoms rewritten: {written}")
        print(f"written: {args.out} and {args.out.with_suffix('.pml')}")
    else:
        residues = [int(v) for v in args.residues.split(",") if v.strip()]
        for row in minimum_distances(atoms, args.chain, residues, args.ligand, args.offset):
            print(f"residue {row['residue']}: {row['minimum_distance_angstrom']} A")


if __name__ == "__main__":
    main()
