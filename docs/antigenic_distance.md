# Antigenic-site distance from the vaccine component

`scripts/antigenic_distance.py` counts amino-acid differences from the vaccine reference
at the 58 HA1 residues that form the five antigenic sites of influenza B haemagglutinin.
The residue set is declared in `config/antigenic_sites.json`:

| Site | Mature HA1 residues |
| --- | --- |
| 120-loop | 116-137 |
| 150-loop | 141-150 |
| 160-loop | 165-167 |
| 190-helix | 194-202 |
| 210-loop | 203-216 |

```bash
python scripts/antigenic_distance.py work/HA/ha1_protein_aligned.fasta \
  --reference B/Austria/1359417/2021 \
  --sites config/antigenic_sites.json \
  --metadata raw_data/HA/metadata.tsv --date-column date \
  --out results/antigenic_distance.csv \
  --summary-out results/antigenic_distance_by_year.csv
```

Output is one row per sequence: the number of scored residues, the antigenic distance, the
substitutions themselves and a per-site breakdown. With metadata the script also writes a
per-year summary giving the mean distance and the proportion of sequences carrying three or
more antigenic-site substitutions.

Two points of interpretation belong with any use of this script. Positions are mature HA1
numbering; Auspice reports open-reading-frame positions, and the conversion is ORF minus 15
up to mature residue 161 and minus 12 beyond, so mature 197 is ORF 209. And a count of
amino-acid differences is a genetic distance, not an antigenic distance: it bounds where
antigenic characterisation would be informative, and does not substitute for it.
