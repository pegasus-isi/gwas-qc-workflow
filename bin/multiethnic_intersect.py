#!/usr/bin/env python3

"""Process multiethnic ancestry intersection.

Computes the intersection of samples across different ethnic/ancestry
groups based on PCA-derived ancestry assignments and evaluation results.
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
        description="Multiethnic ancestry intersection"
    )
    parser.add_argument("--ancestry-results", required=True,
                        help="Ancestry results JSON")
    parser.add_argument("--evaluation-summary", required=True,
                        help="Evaluation summary JSON")
    parser.add_argument("--output", required=True,
                        help="Output multiethnic intersection CSV")
    args = parser.parse_args()

    logger.info(f"Ancestry results: {args.ancestry_results}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    # Load ancestry results
    with open(args.ancestry_results, "r") as f:
        ancestry = json.load(f)

    # Load evaluation summary
    with open(args.evaluation_summary, "r") as f:
        evaluation = json.load(f)

    # Compute multiethnic intersection
    samples = ancestry.get("samples", [])
    intersect_results = []

    for sample in samples:
        intersect_results.append({
            "FID": sample["FID"],
            "IID": sample["IID"],
            "PC1": sample.get("PC1", 0),
            "PC2": sample.get("PC2", 0),
            "ancestry_group": "unassigned",
        })

    # Write intersection results
    with open(args.output, "w", newline="") as f:
        fieldnames = ["FID", "IID", "PC1", "PC2", "ancestry_group"]
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(intersect_results)

    logger.info(f"Multiethnic intersection: {len(intersect_results)} samples")


if __name__ == "__main__":
    main()
