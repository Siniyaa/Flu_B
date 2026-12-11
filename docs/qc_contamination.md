# Quality control: vaccine-strain contamination and chimeras

Local sequencing of the study cohort was affected by carryover of the vaccine strain
B/Brisbane/60/2008. A contaminated consensus sequence is a real sequence of the wrong
virus: it has no ambiguous bases, no unusual composition and no assembly warning, so it
passes ordinary quality control and is detectable only by comparison against the
contaminant itself.

`scripts/qc_contaminant_screen.py` reproduces that comparison.

```bash
python scripts/qc_contaminant_screen.py work/HA/aligned.fasta \
  --contaminant B/Brisbane/60/2008 \
  --reference B/Austria/1359417/2021 \
  --threshold 10 --window 200 \
  --out results/qc_contaminant_screen.csv
```

For each record the script reports the nucleotide distance to the contaminant and to the
study reference over co-determined positions, the number of alignment windows that match
each, and a status:

| Status | Meaning |
| --- | --- |
| `contaminant` | within `--threshold` of the contaminant and closer to it than to the reference |
| `chimera` | windows assign to both the contaminant and the true virus, at least two each |
| `retained` | neither of the above |

What the screen does not do: it does not identify the laboratory source, and it cannot
distinguish contamination from a genuine infection with a virus closely related to the
contaminant. Run identifiers, re-sequencing records and reference-control records are
needed for that, and should be retained alongside the consensus files.

Thresholds are arguments rather than constants. The defaults are those used for the study
cohort, where genuine contemporary isolates sat about 43 nucleotides from the contaminant
and contaminated records about one; a different cohort requires its own inspection of the
distance distribution before a threshold is chosen.
