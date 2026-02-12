#!/usr/bin/env python3

"""Final aggregation: produce post-QC dataset and summary report.

Combines all QC results, configs, and filtered genotype data to produce
the final post-QC cleaned genotype dataset and a comprehensive QC
summary report.
"""

import argparse
import json
import logging
import os
import subprocess
import sys

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description="Final aggregation of post-QC results"
    )
    parser.add_argument("--genotype-bed", required=True,
                        help="QC-filtered genotype BED")
    parser.add_argument("--genotype-bim", required=True,
                        help="QC-filtered genotype BIM")
    parser.add_argument("--genotype-fam", required=True,
                        help="QC-filtered genotype FAM")
    parser.add_argument("--gwas-config", required=True,
                        help="GWAS config JSON")
    parser.add_argument("--analysis-config", required=True,
                        help="Analysis config JSON")
    parser.add_argument("--validated-results", required=True,
                        help="Validated results JSON")
    parser.add_argument("--ancestry-results", required=True,
                        help="Ancestry results JSON")
    parser.add_argument("--het-report", required=True,
                        help="Heterozygosity report JSON")
    parser.add_argument("--missing-report", required=True,
                        help="Missing rate report JSON")
    parser.add_argument("--output-bed", required=True,
                        help="Output post-QC BED")
    parser.add_argument("--output-bim", required=True,
                        help="Output post-QC BIM")
    parser.add_argument("--output-fam", required=True,
                        help="Output post-QC FAM")
    parser.add_argument("--output-summary", required=True,
                        help="Output QC summary report JSON")
    args = parser.parse_args()

    logger.info("Final aggregation of post-QC results")

    for out in [args.output_bed, args.output_bim, args.output_fam,
                args.output_summary]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Load all reports
    with open(args.gwas_config, "r") as f:
        gwas_config = json.load(f)
    with open(args.analysis_config, "r") as f:
        analysis_config = json.load(f)
    with open(args.validated_results, "r") as f:
        validated = json.load(f)
    with open(args.ancestry_results, "r") as f:
        ancestry = json.load(f)
    with open(args.het_report, "r") as f:
        het_report = json.load(f)
    with open(args.missing_report, "r") as f:
        missing_report = json.load(f)

    # Create final post-QC genotype files
    out_prefix = args.output_bed
    if out_prefix.endswith(".bed"):
        out_prefix = out_prefix[:-4]

    cmd = [
        "plink",
        "--bed", args.genotype_bed,
        "--bim", args.genotype_bim,
        "--fam", args.genotype_fam,
        "--make-bed",
        "--out", out_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Count final samples and variants
    n_samples = 0
    with open(args.output_fam, "r") as f:
        for _ in f:
            n_samples += 1

    n_variants = 0
    with open(args.output_bim, "r") as f:
        for _ in f:
            n_variants += 1

    # Generate comprehensive summary report
    summary = {
        "pipeline": "GWAS QC",
        "final_samples": n_samples,
        "final_variants": n_variants,
        "qc_steps": {
            "missing_rate": {
                "threshold": missing_report.get("threshold", 0.95),
                "snps_removed": missing_report.get("snps_failing", 0),
                "samples_removed": missing_report.get("samples_failing", 0),
            },
            "heterozygosity": {
                "mean": het_report.get("mean_heterozygosity", 0),
                "sd": het_report.get("sd_heterozygosity", 0),
                "outliers_removed": het_report.get("outliers", 0),
            },
            "ancestry": {
                "total_samples": ancestry.get("summary", {}).get(
                    "total_samples", 0
                ),
                "pcs_computed": ancestry.get("summary", {}).get(
                    "n_pcs_computed", 0
                ),
            },
            "validation": {
                "concordant": validated.get("concordant", 0),
                "discordant": validated.get("discordant", 0),
            },
        },
        "configs_generated": ["gwas_config.json", "analysis_config.json"],
        "output_files": [
            args.output_bed, args.output_bim, args.output_fam,
        ],
    }

    with open(args.output_summary, "w") as f:
        json.dump(summary, f, indent=2)

    logger.info(
        f"Post-QC dataset: {n_samples} samples, {n_variants} variants"
    )
    logger.info(f"Summary: {args.output_summary}")


if __name__ == "__main__":
    main()
