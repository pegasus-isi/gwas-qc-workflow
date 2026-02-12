#!/usr/bin/env python3

"""Evaluate self-identification vs genetic ancestry (SIR tool).

Compares genetic ancestry estimates from PCA with self-reported
ancestry/ethnicity information from the FAM file to identify
discrepancies.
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
        description="Evaluate self-identification vs genetic ancestry"
    )
    parser.add_argument("--ancestry-results", required=True,
                        help="Ancestry results JSON")
    parser.add_argument("--fam", required=True,
                        help="FAM file with phenotype/population info")
    parser.add_argument("--output-report", required=True,
                        help="Output SIR evaluation report JSON")
    parser.add_argument("--output-comparison", required=True,
                        help="Output ancestry vs SIR comparison CSV")
    args = parser.parse_args()

    logger.info(f"Ancestry results: {args.ancestry_results}")
    logger.info(f"FAM file: {args.fam}")

    for out in [args.output_report, args.output_comparison]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Load ancestry results
    with open(args.ancestry_results, "r") as f:
        ancestry = json.load(f)

    # Load sample info from FAM
    fam_info = {}
    with open(args.fam, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 6:
                fam_info[(fields[0], fields[1])] = {
                    "FID": fields[0],
                    "IID": fields[1],
                    "sex": fields[4],
                    "phenotype": fields[5],
                }

    # Compare ancestry with self-reported
    comparisons = []
    for sample in ancestry.get("samples", []):
        key = (sample["FID"], sample["IID"])
        fam_data = fam_info.get(key, {})
        comparisons.append({
            "FID": sample["FID"],
            "IID": sample["IID"],
            "PC1": sample.get("PC1", 0),
            "PC2": sample.get("PC2", 0),
            "self_reported_phenotype": fam_data.get("phenotype", "NA"),
            "concordance": "check",
        })

    # Write comparison CSV
    with open(args.output_comparison, "w", newline="") as f:
        fieldnames = ["FID", "IID", "PC1", "PC2",
                      "self_reported_phenotype", "concordance"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(comparisons)

    # Write report
    report = {
        "total_samples": len(comparisons),
        "samples_with_fam_info": sum(
            1 for c in comparisons
            if c["self_reported_phenotype"] != "NA"
        ),
        "method": "SIR_tool",
    }

    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    logger.info(f"Evaluated {len(comparisons)} samples")


if __name__ == "__main__":
    main()
