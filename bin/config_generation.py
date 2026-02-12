#!/usr/bin/env python3

"""Generate configuration files for downstream GWAS and analysis.

Produces gwas_config.json and analysis_config.json based on validated
QC results, PCA data, and heterozygosity/missing rate reports.

Supports three modes:
  - default: generate intermediate config data
  - gwas: generate gwas_config.json from config data
  - analysis: generate analysis_config.json from config data
"""

import argparse
import json
import logging
import os
import sys

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description="Generate configuration files"
    )
    parser.add_argument("--validated-results", required=True,
                        help="Validated results JSON")
    parser.add_argument("--pca-merged", required=True,
                        help="Merged PCA results")
    parser.add_argument("--pca-cases", required=True,
                        help="PCA cases file")
    parser.add_argument("--het-report", required=True,
                        help="Heterozygosity report JSON")
    parser.add_argument("--missing-report", required=True,
                        help="Missing rate report JSON")
    parser.add_argument("--output", required=True,
                        help="Output config data JSON")
    parser.add_argument("--mode", choices=["default", "gwas", "analysis"],
                        default="default",
                        help="Config generation mode")
    parser.add_argument("--config-input", default=None,
                        help="Input config data JSON (for gwas/analysis modes)")
    parser.add_argument("--config-output", default=None,
                        help="Output config file (for gwas/analysis modes)")
    args = parser.parse_args()

    logger.info(f"Mode: {args.mode}")

    for out in [args.output]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    if args.config_output:
        out_dir = os.path.dirname(args.config_output)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    if args.mode == "default":
        # Generate intermediate config data
        with open(args.validated_results, "r") as f:
            validated = json.load(f)
        with open(args.het_report, "r") as f:
            het_report = json.load(f)
        with open(args.missing_report, "r") as f:
            missing_report = json.load(f)

        # Count PCA samples
        n_pca = 0
        with open(args.pca_merged, "r") as f:
            for line in f:
                n_pca += 1
            n_pca = max(0, n_pca - 1)  # subtract header

        config_data = {
            "validated_samples": validated.get("overlap", 0),
            "concordant_samples": validated.get("concordant", 0),
            "het_mean": het_report.get("mean_heterozygosity", 0),
            "het_sd": het_report.get("sd_heterozygosity", 0),
            "het_outliers": het_report.get("outliers", 0),
            "missing_threshold": missing_report.get("threshold", 0.95),
            "snps_passing": missing_report.get("snps_passing", 0),
            "samples_passing": missing_report.get("samples_passing", 0),
            "n_pca_samples": n_pca,
        }

        with open(args.output, "w") as f:
            json.dump(config_data, f, indent=2)

        logger.info("Config data generated")

    elif args.mode == "gwas":
        # Generate GWAS config
        with open(args.config_input, "r") as f:
            config_data = json.load(f)

        gwas_config = {
            "type": "gwas",
            "n_samples": config_data.get("samples_passing", 0),
            "n_snps": config_data.get("snps_passing", 0),
            "covariates": ["PC1", "PC2", "PC3", "PC4", "PC5",
                           "PC6", "PC7", "PC8", "PC9", "PC10"],
            "het_filter": {
                "mean": config_data.get("het_mean", 0),
                "sd": config_data.get("het_sd", 0),
                "outliers_removed": config_data.get("het_outliers", 0),
            },
            "missing_filter": {
                "threshold": config_data.get("missing_threshold", 0.95),
            },
        }

        with open(args.config_output, "w") as f:
            json.dump(gwas_config, f, indent=2)

        logger.info(f"GWAS config: {args.config_output}")

    elif args.mode == "analysis":
        # Generate analysis config
        with open(args.config_input, "r") as f:
            config_data = json.load(f)

        analysis_config = {
            "type": "analysis",
            "n_pca_samples": config_data.get("n_pca_samples", 0),
            "concordant_ancestry": config_data.get("concordant_samples", 0),
            "validated_samples": config_data.get("validated_samples", 0),
            "pca_components": 20,
            "ancestry_method": "PCA_projection",
        }

        with open(args.config_output, "w") as f:
            json.dump(analysis_config, f, indent=2)

        logger.info(f"Analysis config: {args.config_output}")


if __name__ == "__main__":
    main()
