# Structural mapping of variant frequency

`scripts/structural_bfactor_map.py` replaces the earlier collection of interactive PyMOL
commands with two reproducible operations.

## Variant frequency in the temperature-factor column

```bash
python scripts/structural_bfactor_map.py bfactor 4FQM.pdb work/HA/ha1_protein_aligned.fasta \
  --reference B/Austria/1359417/2021 --chain A \
  --out work/structures/4FQM_frequency.pdb
```

The percentage of cohort sequences differing from the reference at each residue is written
into the temperature-factor column, and a PyMOL script that applies the colouring is
written alongside. A figure produced this way is reproducible from the deposited
coordinates and the alignment alone, with no manual selections.

Residue numbering in a deposited structure need not match the numbering used for the
sequence analysis. The chain sequence is aligned to the reference and the offset is
reported with the identity achieved; `--offset` overrides it. Structures used for the
study figures are 4FQM for the haemagglutinin trimer and 4CPL for the neuraminidase.

## Distance to a bound inhibitor

```bash
python scripts/structural_bfactor_map.py distances 4CPM.pdb \
  --ligand OSE --residues 342,378,407 --chain A
```

Minimum atom-to-atom distances from each requested residue to the ligand, used to place
substitutions relative to the inhibitor-binding site. The complex structure 4CPM carries
oseltamivir; the 19 residues within 5 A of the inhibitor define the binding site used in
the analysis.

Distances describe geometry. A substitution far from the pocket is not thereby shown to be
phenotypically silent, and a substitution near it is not thereby shown to confer reduced
inhibition; both require a phenotypic assay.
