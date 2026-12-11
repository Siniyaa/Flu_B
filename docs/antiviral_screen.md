# Genotypic antiviral marker screening

`scripts/antiviral_panel_screen.py` applies the 38-position panel declared in
`config/antiviral_panel.json`: 34 neuraminidase positions in B numbering, three polymerase
acidic positions and one polymerase basic 1 position, each with the residue carried by the
reference.

```bash
python scripts/antiviral_panel_screen.py \
  --protein NA=work/NA/na_protein_aligned.fasta \
  --protein PA=work/PA/pa_protein_aligned.fasta \
  --protein PB1=work/PB1/pb1_protein_aligned.fasta \
  --panel config/antiviral_panel.json \
  --reference B/Austria/1359417/2021 \
  --out results/panel_calls.csv \
  --summary-out results/panel_carriage.csv \
  --phenotypes data/phenotypes.csv --performance-out results/panel_performance.csv
```

The screen refuses to run if the reference does not carry the declared residue at every
position. That check is not a formality. Marker tables compiled for influenza A cannot be
transferred to influenza B without it: at several polymerase acidic positions influenza B
already carries the substituted residue, so an unverified panel would score every virus as
a carrier and return a confident, meaningless result.

Neuraminidase codons 333 and 336 are masked from all analyses on quality-control grounds
and are reported as `masked` rather than as wild type.

Carriage is reported with Wilson intervals, which are defined when the count is zero. A
position at which nothing is found is therefore reported as an upper bound on the
frequency rather than as an absence.

With a phenotype table the script reports sensitivity, specificity and predictive values
against recorded inhibition phenotype. This is the number that governs how a negative
screen may be read: where the panel detects a minority of phenotypically resistant
viruses, a negative result bounds the probability of resistance rather than excluding it.
