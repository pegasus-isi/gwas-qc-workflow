# GWAS QC Pegasus Workflow

A [Pegasus WMS](https://pegasus.isi.edu/) workflow for genome-wide association study (GWAS) quality control. Implements a multi-step QC pipeline covering allele validation, call rate filtering, heterozygosity outlier detection, PCA-based ancestry estimation, twin/duplicate detection, and post-QC dataset generation.

## Pipeline Overview

```
input.map ──> map_file_security ──> auto_map_clean ──┬──> plink_call_rates ──> calculate_missing_rate
input.bed                                            │       ──> qc_threshold_check ──> aggregate_het_outliers ──┐
input.bim                                            │                                                           │
input.fam                                            └──> auto_preprocess ──> downstream_investigation ──────────┘
                                                                                                                  │
                                                          ancestry_estimation <───────────────────────────────────┘
                                                                  │
                                                          evaluate_self_identify
                                                                  │
                                                          results_evaluation
                                                                  │
                                                          multiethnic_intersect
                                                                  │
                                                          add_pca_merge
                                                                  │
                                                          twins_check
                                                                  │
                                                          interval_samples
                                                                  │
                                                          subset_experts
                                                                  │
                                                          overlap_validation
                                                                  │
                                                          config_generation ──┬──> gwas_config
                                                                             └──> analysis_config
                                                                                        │
                                                                              final_aggregation ──> postqc.bed/bim/fam
```

| Step | Tool | Description |
|------|------|-------------|
| 1. map_file_security | Python | Validate MAP file alleles (ACGT/indels) |
| 2. auto_map_clean | PLINK | Clean genotypes and regenerate sample IDs |
| 3. plink_call_rates | PLINK | Extract per-sample and per-SNP call rates |
| 4. calculate_missing_rate | Python | Calculate missing data rates, apply thresholds |
| 5. qc_threshold_check | PLINK | Filter samples/SNPs failing call rate QC |
| 6. aggregate_het_outliers | PLINK | Detect heterozygosity outliers |
| 7. auto_preprocess | PLINK | Automated preprocessing (dedup, strand flip) |
| 8. downstream_investigation | Python | Additional quality investigation |
| 9. ancestry_estimation | PLINK | PCA-based ancestry estimation |
| 10. evaluate_self_identify | Python | Compare genetic vs self-reported ancestry |
| 11. results_evaluation | Python | Evaluate results and generate plot data |
| 12. multiethnic_intersect | Python | Multiethnic ancestry intersection |
| 13. add_pca_merge | Python | Merge PCA results across cases |
| 14. twins_check | PLINK | IBD-based twin/duplicate detection |
| 15. interval_samples | Python | Process interval samples after dedup |
| 16. subset_experts | Python | Create expert-validated subsets |
| 17. overlap_validation | Python | Validate overlap rules |
| 18. config_generation | Python | Generate intermediate config data |
| 19a. gwas_config | Python | Write gwas_config.json |
| 19b. analysis_config | Python | Write analysis_config.json |
| 20. final_aggregation | PLINK | Produce post-QC dataset and summary |
| 21. generate_visualizations | Python/matplotlib | Generate QC visualization plots |

## Input DAG
The following diagram illustrates the input workflow specification that was provided to Claude to generate the corresponding executable workflow.
![Input Workflow DAG](images/Experiment1DAG-2025-12-22-173021.png)

## DAG Visualization

The following diagram shows the workflow DAG:

![Gwas Workflow DAG](images/workflow.png)

## Test Data

A script is provided to generate synthetic but valid PLINK test data with built-in QC test scenarios.

### Generate Test Data

```bash
python3 generate_test_data.py
```

This creates study data in `data/test/` (100 samples, 500 SNPs) and a reference panel in `references/` (50 samples across 5 populations: EUR, AFR, EAS, SAS, AMR).

#### Customization Options

```bash
python3 generate_test_data.py \
    --n-samples 500 \
    --n-snps 2000 \
    --n-ref-samples 100 \
    --bad-alleles 10 \
    --high-missing-samples 8 \
    --het-outlier-samples 5 \
    --twin-pairs 3
```

| Option | Default | Description |
|--------|---------|-------------|
| `--n-samples` | `100` | Number of study samples |
| `--n-snps` | `500` | Number of SNPs |
| `--n-ref-samples` | `50` | Number of reference panel samples |
| `--bad-alleles` | `5` | Number of SNPs with invalid alleles |
| `--high-missing-samples` | `5` | Number of samples with ~15% missing rate |
| `--het-outlier-samples` | `3` | Number of samples with extreme heterozygosity (~70% het) |
| `--twin-pairs` | `2` | Number of twin/duplicate sample pairs |
| `--output-dir` | `data/test/` | Output directory for study data |

#### Injected Test Scenarios

The generated data includes specific scenarios that exercise each QC step:

| Scenario | What It Tests | Expected Behavior |
|----------|---------------|-------------------|
| SNPs with invalid alleles (X, Z, 1/2) | `map_file_security` | Flagged in security report |
| Samples with ~15% missing rate | `calculate_missing_rate`, `qc_threshold_check` | Filtered at call rate threshold |
| Samples with ~70% heterozygosity | `aggregate_het_outliers` | Detected as het outliers beyond SD threshold |
| Twin pairs (identical genotypes) | `twins_check` | Detected via IBD estimation (PI_HAT > 0.9) |
| 5-population reference panel | `ancestry_estimation` | Provides structure for PCA projection |
| Mixed case/control phenotypes | `evaluate_self_identify`, `add_pca_merge` | Enables case vs control PCA comparison |

### Run Workflow with Test Data

```bash
# Build the container first (details under Setup below)
apptainer build Apptainer/GWAS_QC_Container.sif Apptainer/GWAS_QC_Container.def

# Generate test data
python3 generate_test_data.py

# Generate workflow
./workflow_generator.py \
    --bed data/test/test.bed \
    --bim data/test/test.bim \
    --fam data/test/test.fam \
    --map data/test/test.map \
    --ref-panel references/ref_panel.bed \
    --output workflow.yml \
    -e condorpool          # plain HTCondor pool; or -s access-pegasus.yml

# Plan and submit (the generator prints this command; it never submits)
pegasus-plan --dir submit -s condorpool -o local --output-dir "$PWD/output" --submit workflow.yml
```

Or run every step, including submit and monitoring, from the notebook
`GWAS-QC-Workflow.ipynb` (`jupyter lab GWAS-QC-Workflow.ipynb`). See
[Sites](#sites) for hosted site catalogs.

## Directory Structure

```
gwas-qc-workflow/
├── workflow_generator.py          # Pegasus workflow generator
├── GWAS-QC-Workflow.ipynb         # Notebook: generate, plan, submit, monitor (imports the generator)
├── generate_test_data.py          # Synthetic test data generator
├── bin/
│   ├── map_file_security.py       # Allele validation wrapper
│   ├── auto_map_clean.py          # ID regeneration wrapper
│   ├── plink_call_rates.py        # Call rate extraction wrapper
│   ├── calculate_missing_rate.py  # Missing rate calculation wrapper
│   ├── qc_threshold_check.py      # QC threshold filter wrapper
│   ├── aggregate_het_outliers.py  # Het outlier detection wrapper
│   ├── auto_preprocess.py         # Preprocessing wrapper
│   ├── downstream_investigation.py# Quality investigation wrapper
│   ├── ancestry_estimation.py     # PCA ancestry wrapper
│   ├── evaluate_self_identify.py  # SIR evaluation wrapper
│   ├── results_evaluation.py      # Results evaluation wrapper
│   ├── multiethnic_intersect.py   # Multiethnic intersection wrapper
│   ├── add_pca_merge.py           # PCA merge wrapper
│   ├── twins_check.py             # Twin/duplicate detection wrapper
│   ├── interval_samples.py        # Interval sample processing wrapper
│   ├── subset_experts.py          # Expert subset creation wrapper
│   ├── overlap_validation.py      # Overlap validation wrapper
│   ├── config_generation.py       # Config generation wrapper
│   ├── final_aggregation.py       # Final aggregation wrapper
│   └── generate_visualizations.py # QC visualization generator
├── Docker/
│   └── GWAS_QC_Dockerfile         # Container with PLINK + Python
├── data/
│   └── test/                      # Test input data
├── references/                    # Reference panel files
├── run_manual.sh                  # Manual test script
└── README.md
```

## Prerequisites

- [Pegasus WMS](https://pegasus.isi.edu/) >= 5.0
- [HTCondor](https://htcondor.org/) >= 10.2
- Python 3.8+
- Docker or Singularity (for container execution)
- PLINK 1.9

## Setup

### 1. Build the Container

```bash
cd gwas-qc-workflow
apptainer build Apptainer/GWAS_QC_Container.sif Apptainer/GWAS_QC_Container.def

# Verify
apptainer exec Apptainer/GWAS_QC_Container.sif plink --version
```

No registry push — Pegasus stages the `.sif` like any other input file, and
`workflow_generator.py` looks for `Apptainer/GWAS_QC_Container.sif` by default
(override with `--container-sif`).

This image is **x86_64-only**: it installs the `plink_linux_x86_64` release, so a
`.sif` built on aarch64 would contain a `plink` binary that cannot execute. And
Apptainer cannot build on macOS at all — build on an x86_64 Linux host. See
[`APPTAINER.md`](APPTAINER.md). The legacy `Docker/GWAS_QC_Dockerfile` is kept as a fallback.

<details>
<summary>Optional: publish the image to ghcr.io</summary>

Useful for sharing one build across a team or citing an immutable artifact. Needs a
GitHub token with `write:packages`.

```bash
echo "$GHCR_TOKEN" | apptainer registry login --username <github-user> \
    --password-stdin oras://ghcr.io

TAG=$(git rev-parse --short HEAD)
apptainer push Apptainer/GWAS_QC_Container.sif \
    oras://ghcr.io/pegasus-isi/gwas-qc-workflow:$TAG

# On the submit host, pull back to the path the generator expects
apptainer pull Apptainer/GWAS_QC_Container.sif \
    oras://ghcr.io/pegasus-isi/gwas-qc-workflow:$TAG
```

Do **not** put the `oras://` URL in the transformation catalog — Pegasus supports
`docker://`, `shub://`, `library://`, `shifter://` and `file://`, not `oras://`.
Treat ghcr.io as a distribution channel and keep staging the local `.sif`. Details in
[`APPTAINER.md`](APPTAINER.md).

</details>

### 2. Prepare Input Data

Place your PLINK files in a data directory:
- `.bed` - Binary genotype file
- `.bim` - Variant information file
- `.fam` - Sample information file
- `.map` - MAP file with variant positions

Place reference panel files in `references/`:
- Reference panel `.bed` file for ancestry estimation (e.g., 1000 Genomes)

## Usage

### Generate Workflow

```bash
./workflow_generator.py \
    --bed data/input.bed \
    --bim data/input.bim \
    --fam data/input.fam \
    --map data/input.map \
    --ref-panel references/ref_panel.bed \
    --output workflow.yml
```

### CLI Options

| Option | Default | Description |
|--------|---------|-------------|
| `--bed` | (required) | PLINK .bed genotype file |
| `--bim` | (required) | PLINK .bim variant file |
| `--fam` | (required) | PLINK .fam sample file |
| `--map` | (required) | PLINK .map file |
| `--ref-panel` | (required) | Reference panel for ancestry estimation |
| `--call-rate-threshold` | `0.95` | Minimum call rate threshold |
| `--het-sd-threshold` | `3.0` | SD threshold for het outlier detection |
| `--container-sif` | `Apptainer/GWAS_QC_Container.sif` | Apptainer image, absolute or relative to the workflow directory |
| `-s`, `--hosted-site-catalog` | (none; `~/.pegasusrc` if set) | [Hosted site catalog](https://github.com/pegasushub/pegasus-site-catalogs/tree/main/conf) to plan against, e.g. `access-pegasus.yml`, `unity.yml` |
| `-e`, `--execution-site-name` | `compute` | Execution site name; `condorpool` on a plain HTCondor pool with no site catalog |
| `-o`, `--output` | `workflow.yml` | Output workflow file |

### Sites

Jobs run on a site named `compute`, which a site catalog you choose defines —
the [pegasus-gromacs](https://github.com/pegasus-isi/pegasus-gromacs) pattern.
The generator writes no site catalog, because where jobs run depends on your
resource provider and allocation, not on the workflow:

- **A hosted site catalog** from
  [pegasus-site-catalogs](https://github.com/pegasushub/pegasus-site-catalogs/tree/main/conf)
  (`access-pegasus.yml`, `unity.yml`, `nersc-perlmutter.yml`, ...): pass
  `-s <catalog>.yml`, or set it once for all workflows in `~/.pegasusrc`
  together with your allocation (`env.RESOURCE_USERNAME`,
  `env.RESOURCE_PROJECT`). Partitions and accounts come from the catalog.
- **A plain HTCondor pool with no site catalog** (a FABRIC slice, a laptop):
  generate with `-e condorpool`; Pegasus defines that site itself.

```bash
./workflow_generator.py --bed data/test/test.bed ... --ref-panel references/ref_panel.bed -s access-pegasus.yml
./workflow_generator.py --bed data/test/test.bed ... --ref-panel references/ref_panel.bed -e condorpool
```

The generator writes the workflow and catalogs and prints the `pegasus-plan`
command; it does not submit. The notebook `GWAS-QC-Workflow.ipynb` runs the same generator
class interactively — including a local HTCondor site catalog — and submits
from an explicit cell.

Where outputs land: `output/`. The notebook's local site catalog stages them
there, and the printed plan command passes `--output-dir "$PWD/output"`
(without it, `-e condorpool` or a hosted catalog, which define no `local`
site, would leave them in Pegasus's default `wf-output/`).

### Submit Workflow

```bash
pegasus-plan --dir submit -s compute -o local --output-dir "$PWD/output" --submit workflow.yml
```

### Monitor Workflow

```bash
pegasus-status <run-directory>
pegasus-statistics <run-directory>
```

## Outputs

The workflow produces the following final outputs in the `output/` directory:

| Output | Description |
|--------|-------------|
| `postqc.bed/bim/fam` | Post-QC cleaned genotype dataset |
| `qc_summary_report.json` | Comprehensive QC summary |
| `ancestry_results.json` | PCA-based ancestry estimates |
| `gwas_config.json` | Configuration for downstream GWAS |
| `analysis_config.json` | Configuration for downstream analysis |
| `map_security_report.json` | MAP file validation report |
| `missing_rate_report.json` | Missing rate QC report |
| `qc_threshold_report.json` | Call rate threshold report |
| `het_outliers.txt` | Heterozygosity outlier sample list |
| `het_report.json` | Heterozygosity QC report |
| `sir_report.json` | Self-identification evaluation report |
| `evaluation_summary.json` | Results evaluation summary |
| `twins_report.json` | Twin/duplicate detection report |
| `validated_results.json` | Overlap validation results |
| `id_mapping.csv` | Old-to-new sample ID mapping |
| `qc_fail_samples.txt` | Samples failing QC |
| `investigation_report.json` | Downstream investigation report |

### QC Visualization Plots

The workflow automatically generates five visualization plots in the `output/` directory:

| Plot | File | Description |
|------|------|-------------|
| PCA Scatter | `pca_scatter.png` | PC1 vs PC2 scatter plot for population stratification assessment |
| Sample Attrition | `sample_attrition.png` | Waterfall chart showing sample counts through each QC filter |
| Heterozygosity | `heterozygosity_distribution.png` | Heterozygosity rate distribution with mean and outlier threshold lines |
| Missing Rate | `missing_rate_summary.png` | Side-by-side bar charts of sample and SNP call rate pass/fail counts |
| Variant Validation | `variant_validation.png` | Pie chart of valid/invalid alleles with a table of flagged variants |

These plots are generated by the `generate_visualizations` step which runs after `final_aggregation` and consumes the JSON report files produced throughout the pipeline.

## Resource Requirements

| Step | Memory | Cores |
|------|--------|-------|
| map_file_security | 2 GB | 1 |
| auto_map_clean | 4 GB | 1 |
| plink_call_rates | 8 GB | 2 |
| calculate_missing_rate | 8 GB | 2 |
| qc_threshold_check | 4 GB | 1 |
| aggregate_het_outliers | 8 GB | 2 |
| auto_preprocess | 4 GB | 2 |
| downstream_investigation | 4 GB | 1 |
| ancestry_estimation | 16 GB | 4 |
| evaluate_self_identify | 4 GB | 1 |
| results_evaluation | 2 GB | 1 |
| multiethnic_intersect | 4 GB | 1 |
| add_pca_merge | 8 GB | 2 |
| twins_check | 4 GB | 1 |
| interval_samples | 4 GB | 1 |
| subset_experts | 4 GB | 1 |
| overlap_validation | 4 GB | 1 |
| config_generation | 2 GB | 1 |
| final_aggregation | 8 GB | 2 |
| generate_visualizations | 4 GB | 1 |

## Running on FABRIC

To run this workflow on the [FABRIC testbed](https://fabric-testbed.net/), provision an HTCondor cluster using FABlib, then generate and submit the workflow on the submit node.

## Dependencies

- **PLINK 1.9** - Genotype data manipulation and QC
- **Python 3.8+** - Wrapper script execution
- **numpy** - Numerical operations
- **pandas** - Data manipulation
- **scipy** - Statistical computations
- **matplotlib** - QC visualization plots
