#!/usr/bin/env python3
"""Effective reproduction number from the size distribution of identical-sequence clusters.

Method
------
Sequences that are identical over the segment analysed are grouped into clusters.
Under a branching process with negative-binomial offspring distribution, mean R
and dispersion k, the probability that a transmission chain reaches total size j
is

    P(j) = Gamma(kj + j - 1) / (Gamma(kj) j!) * (R/k)^(j-1) / (1 + R/k)^(kj + j - 1)

(Blumberg and Lloyd-Smith, 2013). Each infection is sequenced independently with
probability rho, so an observed cluster of size m arises from a chain of size
j >= m with binomial probability, and the likelihood is evaluated on the observed
sizes conditioned on at least one sequenced case. R is estimated by maximum
likelihood and its confidence interval by profile likelihood; because rho is not
identifiable from cluster sizes alone it is supplied, and a sensitivity analysis
over a grid of rho values is reported alongside the primary estimate.

Usage
-----
    python scripts/reproduction_number.py clusters.csv --size-column size --rho 0.01
    python scripts/reproduction_number.py alignment.fasta --from-alignment --rho 0.01
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter
from pathlib import Path

from sequence_io import read_fasta

MAX_CHAIN = 250


def log_chain_probability(j: int, r: float, k: float) -> float:
    """Log probability that a chain reaches total size j under negative-binomial offspring."""
    return (
        math.lgamma(k * j + j - 1)
        - math.lgamma(k * j)
        - math.lgamma(j + 1)
        + (j - 1) * math.log(r / k)
        - (k * j + j - 1) * math.log1p(r / k)
    )


def observed_size_distribution(r: float, k: float, rho: float, max_chain: int = MAX_CHAIN) -> list[float]:
    """Probability of observing a cluster of size m >= 1 given sequencing probability rho."""
    chain = [0.0] + [math.exp(log_chain_probability(j, r, k)) for j in range(1, max_chain + 1)]
    observed = [0.0] * (max_chain + 1)
    for j in range(1, max_chain + 1):
        pj = chain[j]
        if pj <= 0.0:
            continue
        for m in range(1, j + 1):
            log_binom = (
                math.lgamma(j + 1) - math.lgamma(m + 1) - math.lgamma(j - m + 1)
                + m * math.log(rho) + (j - m) * math.log1p(-rho)
            )
            observed[m] += pj * math.exp(log_binom)
    total = sum(observed)
    if total <= 0:
        return observed
    return [value / total for value in observed]


def log_likelihood(sizes: list[int], r: float, k: float, rho: float) -> float:
    if not (0 < r < 10) or not (0 < k < 100):
        return -math.inf
    distribution = observed_size_distribution(r, k, rho)
    total = 0.0
    for size in sizes:
        p = distribution[size] if size < len(distribution) else 0.0
        if p <= 0.0:
            return -math.inf
        total += math.log(p)
    return total


def grid_maximise(sizes: list[int], rho: float, r_max: float = 0.99) -> tuple[float, float, float]:
    """Coarse grid over (R, k) followed by a local refinement of R.

    The chain-size distribution is a proper distribution only while the process
    is subcritical, so R is bounded below one by default. Raising r_max estimates
    R conditional on chain extinction, which is a different quantity and should
    be reported as such.
    """
    k_values = [0.01, 0.05, 0.1, 0.3, 1.0, 5.0]
    best = (-math.inf, 0.5, 0.5)
    steps = max(2, int(round(r_max / 0.05)))
    for r in [round(0.05 * i, 3) for i in range(1, steps + 1)]:
        for k in k_values:
            value = log_likelihood(sizes, r, k, rho)
            if value > best[0]:
                best = (value, r, k)
    centre, k_hat = best[1], best[2]
    for r in [round(centre + 0.005 * step, 4) for step in range(-10, 11)]:
        if r <= 0 or r > r_max:
            continue
        value = log_likelihood(sizes, r, k_hat, rho)
        if value > best[0]:
            best = (value, r, k_hat)
    return best[1], best[2], best[0]


def profile_interval(sizes: list[int], rho: float, k_hat: float, peak: float) -> tuple[float, float]:
    """Profile-likelihood interval on R at the 95% level (chi-square cut-off 1.92)."""
    cutoff = peak - 1.920729
    r_values = [round(0.01 * i, 4) for i in range(1, 100)]
    inside = [r for r in r_values if log_likelihood(sizes, r, k_hat, rho) >= cutoff]
    if not inside:
        return (float("nan"), float("nan"))
    return (min(inside), max(inside))


def cluster_sizes_from_alignment(path: Path) -> list[int]:
    records = read_fasta(path)
    counts = Counter(seq.replace("-", "") for seq in records.values())
    return sorted(counts.values(), reverse=True)


def read_sizes(path: Path, column: str) -> list[int]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".tab"} else ","
        return [int(row[column]) for row in csv.DictReader(handle, delimiter=delimiter)]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("input", type=Path, help="cluster-size table, or an alignment with --from-alignment")
    parser.add_argument("--from-alignment", action="store_true")
    parser.add_argument("--size-column", default="size")
    parser.add_argument("--rho", type=float, default=0.01, help="probability that an infection is sequenced")
    parser.add_argument("--r-max", type=float, default=0.99,
                        help="upper bound on R; above one the chain-size model conditions on extinction")
    parser.add_argument("--sensitivity", default="0.0025,0.005,0.01,0.02,0.05,0.1,0.25",
                        help="comma-separated rho values for the sensitivity analysis")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    sizes = cluster_sizes_from_alignment(args.input) if args.from_alignment else read_sizes(args.input, args.size_column)
    if not sizes:
        raise SystemExit("no clusters found")

    r_hat, k_hat, peak = grid_maximise(sizes, args.rho, args.r_max)
    low, high = profile_interval(sizes, args.rho, k_hat, peak)
    print(f"clusters: {len(sizes)}  sequences: {sum(sizes)}  largest: {max(sizes)}")
    print(f"rho = {args.rho}: R = {r_hat:.3f} (95% CI {low:.3f}-{high:.3f}), k = {k_hat}")

    rows = [{"rho": args.rho, "R": r_hat, "ci_low": low, "ci_high": high, "k": k_hat, "clusters": len(sizes)}]
    for rho in [float(v) for v in args.sensitivity.split(",") if v]:
        if rho == args.rho:
            continue
        r_s, k_s, _ = grid_maximise(sizes, rho, args.r_max)
        rows.append({"rho": rho, "R": r_s, "ci_low": "", "ci_high": "", "k": k_s, "clusters": len(sizes)})
        print(f"rho = {rho}: R = {r_s:.3f}, k = {k_s}")

    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        with args.out.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"written: {args.out}")


if __name__ == "__main__":
    main()
