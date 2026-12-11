# Software checks

## Automated checks

```bash
python -m compileall -q scripts tests
python -m unittest discover -s tests -v
bash -n scripts/run_phylogenetic_pipeline.sh scripts/run_all.sh
```

The GitHub workflow reruns the Python checks under Python 3.11. They cover:

- FASTA and metadata matching, duplicate identifiers, reference sequence and CDS checks,
  ambiguity filtering, and exclusion of clinical columns from browser exports.
- Newick path lengths, terminal annotation rows, deterministic colour strips and invalid
  branch-scale handling in the iTOL exporter.
- Command construction, reference selection, parameter-confirmation guards, IQ-TREE versus
  TreeTime seeds, geographic trait options and separate HA and NA builds.
- Translation and distance helpers, including the handling of gaps and ambiguity codes.
- Antigenic-site scoring: the shipped site definition totals 58 residues, and residues that
  are unresolved in a sequence are excluded from both the numerator and the denominator.
- Antiviral panel screening: the shipped panel holds 38 positions (34 neuraminidase, three
  polymerase acidic, one polymerase basic 1); reference verification rejects a panel whose
  declared residue is not the one the reference carries; Wilson intervals bound a zero.
- Contamination screening: contaminant, chimeric and retained records are classified
  correctly on artificial sequences.
- Reproduction number: the chain-size distribution integrates to one in the subcritical
  range, the observed-size distribution is normalised, and a cluster-size distribution with
  more large clusters yields a larger estimate than a singleton-dominated one.

The checks test code paths, not study results. They require no study data: every fixture is
an artificial sequence or table written by the test itself.
