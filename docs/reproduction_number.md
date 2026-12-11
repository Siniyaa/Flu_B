# Effective reproduction number from identical-sequence clusters

`scripts/reproduction_number.py` estimates the effective reproduction number from the size
distribution of clusters of identical sequences, which separates two explanations of a
locally predominant subclade that frequency data alone cannot: a local transmission
advantage, or a larger share of arrivals.

```bash
python scripts/reproduction_number.py work/HA/identical_clusters.csv \
  --size-column size --rho 0.01 --out results/reproduction_number.csv

python scripts/reproduction_number.py work/HA/aligned.fasta \
  --from-alignment --rho 0.01
```

Model. Under a branching process with negative-binomial offspring distribution of mean R
and dispersion k, the probability that a transmission chain reaches total size j is the
chain-size distribution of Blumberg and Lloyd-Smith (2013). Each infection is sequenced
independently with probability rho, so an observed cluster of size m arises from a chain of
size j at least m with binomial probability; the likelihood is evaluated on observed sizes
conditioned on at least one sequenced case.

Parameters and their status:

- `--rho` is supplied, not estimated. Cluster sizes alone do not identify it. The script
  prints a sensitivity analysis across a grid of values, and the estimate of R should be
  reported with the assumed rho and its sensitivity.
- `--r-max` bounds R below one by default, because the chain-size distribution is proper
  only while the process is subcritical. Raising it estimates R conditional on chain
  extinction, which is a different quantity.
- The dispersion k is estimated but is weakly identified by cluster sizes; it should not be
  reported as a headline result.

The interval on R is a profile-likelihood interval at the 95% level.

Identical sequences do not establish transmission links between individual patients. The
estimate describes the population from which the clusters were drawn.
