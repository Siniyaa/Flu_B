# Influenza B/Victoria genomic surveillance: analysis code

Code and documentation for the influenza B/Victoria analyses of UAE sentinel surveillance
sequences against contemporaneous global comparators. Phylogenetic inference uses
**Nextstrain/Augur**; trees are explored in **Auspice** and annotated in **iTOL**. The
remaining components screen consensus sequences for vaccine-strain contamination, measure
antigenic-site distance from the vaccine component, apply a genotypic antiviral marker
panel, estimate the effective reproduction number from identical-sequence clusters, map
variant frequency onto experimentally determined structures, and test haemagglutinin-
neuraminidase substitution co-occurrence.

## Cohort

Local sequencing produced 457 influenza B genomes, of which 102 were excluded at quality
control, predominantly B/Brisbane/60/2008 vaccine-strain contamination and
contaminant-to-isolate chimeras, leaving 355 retained genomes collected between January
2022 and June 2023. UAE isolates deposited in GISAID extend the antigenic series to
December 2025. All UAE records are removed from every global comparator before use.

## Analysis components

| Component | Script | Documentation |
| --- | --- | --- |
| Nextstrain phylogenetic workflow | `scripts/run_nextstrain.py` | [Nextstrain workflow](docs/nextstrain_workflow.md) |
| Input settings and execution records | `config/analysis.json` | [Configuration and provenance](docs/configuration_provenance.md) |
| Contamination and chimera screening | `scripts/qc_contaminant_screen.py` | [Quality control](docs/qc_contamination.md) |
| Antigenic-site distance from the vaccine component | `scripts/antigenic_distance.py` | [Antigenic distance](docs/antigenic_distance.md) |
| Genotypic antiviral marker screening | `scripts/antiviral_panel_screen.py` | [Antiviral screening](docs/antiviral_screen.md) |
| Effective reproduction number | `scripts/reproduction_number.py` | [Reproduction number](docs/reproduction_number.md) |
| Structural mapping of variant frequency | `scripts/structural_bfactor_map.py` | [Structural mapping](docs/structural_mapping.md) |
| HA-NA substitution co-occurrence | `scripts/summarize_ha_na_clade_separation.py` | [HA-NA analysis](docs/ha_na_analysis.md) |
| iTOL tree visualisation | `scripts/export_itol.py` | [iTOL visualisation](docs/itol_visualisation.md) |

## Workflow

```text
UAE and global consensus sequences + metadata
    -> contamination and chimera screening       (qc_contaminant_screen.py)
    -> input validation and quality filtering
    -> MAFFT alignment                           (augur align)
    -> IQ-TREE maximum-likelihood phylogeny      (augur tree)
    -> TreeTime temporal refinement              (augur refine)
    -> ancestral sequences and translation       (augur ancestral / translate)
    -> ancestral geographic traits               (augur traits)
    -> Auspice dataset                           (augur export v2)
    -> iTOL tree upload, annotation and visualisation

retained alignment
    -> antigenic-site distance                   (antigenic_distance.py)
    -> antiviral marker panel and performance    (antiviral_panel_screen.py)
    -> reproduction number from clusters         (reproduction_number.py)
    -> variant frequency on 4FQM / 4CPL          (structural_bfactor_map.py)
```

HA and NA are processed separately. HA-NA matching uses terminal virus identifiers, not
shared internal-node labels in independently inferred trees.

## Repository contents

```text
config/                    Input paths, segment parameters, Auspice settings,
                           antiviral panel and antigenic-site definitions
scripts/                   Workflow drivers, screening and analysis scripts
data/                      Aggregate clade, burden and association tables
results/                   Supplied aggregate statistical summaries
docs/                      Analysis instructions and interpretation
tests/                     Automated software checks
.github/workflows/         Python continuous-integration checks
environment.yml            Phylogenetic workflow environment
requirements.txt           Python helper dependencies
```

Rendered figures are generated locally from the scripts and the aggregate tables rather
than stored here.

## Installation

```bash
conda env create -f environment.yml
conda activate flu-b-phylogeny
```

The environment specifies Augur, MAFFT and IQ-TREE versions documented in the available
analysis records. It is not an original environment lockfile. After installation, record
the resolved environment:

```bash
conda env export --no-builds > environment.resolved.yml
```

For the Python helpers and software checks, `pip install -r requirements.txt` is
sufficient; it does not install the external phylogenetic tools. Auspice viewing requires a
Nextstrain CLI/runtime; iTOL is used through its web interface.

## Study inputs and configuration

Supply the study inputs locally:

```text
raw_data/
  HA/
    sequences.fasta
    metadata.tsv
    reference.gb
  NA/
    sequences.fasta
    metadata.tsv
    reference.gb
```

FASTA headers must match metadata `strain` identifiers. The reference must be present in
the FASTA and metadata and must match the reference GenBank record. Metadata require
`strain` and `date`; the default trait analysis also requires `country` and `region`.

Review `config/analysis.json` before running and set `parameters_confirmed` to `true` only
after the paths, references, quality-control thresholds, substitution model and clock
settings have been checked against the analysis records. See
[configuration and provenance](docs/configuration_provenance.md).

## Running the components

```bash
# phylogenetic builds
python scripts/run_nextstrain.py --segment HA --dry-run
bash scripts/run_phylogenetic_pipeline.sh config/analysis.json 4

# screening and measurement
python scripts/qc_contaminant_screen.py work/HA/aligned.fasta \
  --contaminant B/Brisbane/60/2008 --reference B/Austria/1359417/2021 \
  --out results/qc_contaminant_screen.csv
python scripts/antigenic_distance.py work/HA/ha1_protein_aligned.fasta \
  --reference B/Austria/1359417/2021 --out results/antigenic_distance.csv
python scripts/antiviral_panel_screen.py --protein NA=work/NA/na_protein_aligned.fasta \
  --reference B/Austria/1359417/2021 --out results/panel_calls.csv \
  --summary-out results/panel_carriage.csv
python scripts/reproduction_number.py work/HA/identical_clusters.csv --rho 0.01

# aggregate HA-NA analyses from the supplied tables
bash scripts/run_all.sh
```

## Software checks

```bash
python -m compileall -q scripts tests
python -m unittest discover -s tests -v
bash -n scripts/run_phylogenetic_pipeline.sh scripts/run_all.sh
```

The checks exercise helper functions and command construction on small artificial
fixtures. They do not run the external inference chain and do not reproduce study results.
See [software checks](docs/software_checks.md).

## Data and reproducibility

The automated workflow begins with consensus FASTA files. Laboratory sequencing,
read-level quality control, assembly, lineage validation and background selection are
upstream steps. A full rebuild requires the original inputs and a confirmed configuration.

Raw study sequences, clinical metadata and manuscripts are not included in this
repository. Review identifiers, metadata and applicable data-use permissions before
publishing generated trees or uploading them to an external service.

## Software documentation

- [Augur 27.2.0](https://docs.nextstrain.org/projects/augur/en/27.2.0/)
- [Nextstrain viewing](https://docs.nextstrain.org/projects/cli/en/stable/commands/view/)
- [iTOL help](https://itol.embl.de/help.cgi)
