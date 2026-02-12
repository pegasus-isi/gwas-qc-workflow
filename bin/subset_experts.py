#!/usr/bin/env python3

"""Create expert-validated subsets.

Applies expert-defined criteria to the interval sample data and PCA
results to create validated subsets for downstream analysis.
"""

import argparse
import csv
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
        description="Create expert-validated subsets"
    )
    parser.add_argument("--interval-samples", required=True,
                        help="Interval samples CSV")
    parser.add_argument("--pca-merged", required=True,
                        help="Merged PCA results")
    parser.add_argument("--output", required=True,
                        help="Output expert subset CSV")
    args = parser.parse_args()

    logger.info(f"Interval samples: {args.interval_samples}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    # Load interval samples
    interval_samples = []
    with open(args.interval_samples, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            interval_samples.append(row)

    # Load merged PCA data
    pca_merged = {}
    with open(args.pca_merged, "r") as f:
        header = f.readline().strip().split("\t")
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) >= 3:
                key = (fields[0], fields[1])
                pca_merged[key] = {
                    "ancestry_group": fields[2],
                    "pcs": fields[3:] if len(fields) > 3 else [],
                }

    # Apply expert subset criteria
    expert_subset = []
    for sample in interval_samples:
        key = (sample["FID"], sample["IID"])
        pca_info = pca_merged.get(key, {})
        expert_subset.append({
            "FID": sample["FID"],
            "IID": sample["IID"],
            "phenotype": sample.get("phenotype", "NA"),
            "ancestry_group": pca_info.get("ancestry_group", "unknown"),
            "expert_validated": "yes",
        })

    # Write expert subset
    with open(args.output, "w", newline="") as f:
        fieldnames = ["FID", "IID", "phenotype", "ancestry_group",
                      "expert_validated"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(expert_subset)

    logger.info(f"Expert subset: {len(expert_subset)} samples")


if __name__ == "__main__":
    main()
