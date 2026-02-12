#!/usr/bin/env python3

"""Results evaluation: determine output format and produce plot data.

Evaluates the SIR comparison results and ancestry data to produce
an evaluation summary and data suitable for visualization.
"""

import argparse
import csv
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
        description="Results evaluation and plot data generation"
    )
    parser.add_argument("--sir-report", required=True,
                        help="SIR evaluation report JSON")
    parser.add_argument("--ancestry-vs-sir", required=True,
                        help="Ancestry vs SIR comparison CSV")
    parser.add_argument("--pca-eigenvec", required=True,
                        help="PCA eigenvectors")
    parser.add_argument("--output-summary", required=True,
                        help="Output evaluation summary JSON")
    parser.add_argument("--output-plot-data", required=True,
                        help="Output plot data CSV")
    args = parser.parse_args()

    logger.info(f"SIR report: {args.sir_report}")

    for out in [args.output_summary, args.output_plot_data]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Load SIR report
    with open(args.sir_report, "r") as f:
        sir_report = json.load(f)

    # Load comparison data
    comparisons = []
    with open(args.ancestry_vs_sir, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            comparisons.append(row)

    # Load PCA eigenvectors for plot data
    pca_data = []
    with open(args.pca_eigenvec, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 4:
                pca_data.append({
                    "FID": fields[0],
                    "IID": fields[1],
                    "PC1": fields[2],
                    "PC2": fields[3],
                })

    # Generate evaluation summary
    summary = {
        "total_samples": len(comparisons),
        "sir_method": sir_report.get("method", "unknown"),
        "output_type": "study_results",
        "pca_samples": len(pca_data),
    }

    with open(args.output_summary, "w") as f:
        json.dump(summary, f, indent=2)

    # Generate plot data
    with open(args.output_plot_data, "w", newline="") as f:
        fieldnames = ["FID", "IID", "PC1", "PC2"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(pca_data)

    logger.info(f"Evaluation complete: {len(comparisons)} samples")


if __name__ == "__main__":
    main()
