#!/usr/bin/env python3

"""Process interval samples after twin/duplicate removal.

Handles the interval sample selection, applying twin removal results
and PCA case data to produce a refined sample set.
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
        description="Process interval samples"
    )
    parser.add_argument("--deduplicated-samples", required=True,
                        help="Deduplicated sample list")
    parser.add_argument("--twins-report", required=True,
                        help="Twins report JSON")
    parser.add_argument("--pca-cases", required=True,
                        help="PCA cases file")
    parser.add_argument("--output", required=True,
                        help="Output interval samples CSV")
    args = parser.parse_args()

    logger.info(f"Deduplicated samples: {args.deduplicated_samples}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    # Load deduplicated samples
    dedup_samples = set()
    with open(args.deduplicated_samples, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 2:
                dedup_samples.add((fields[0], fields[1]))

    # Load PCA case data
    pca_cases = {}
    with open(args.pca_cases, "r") as f:
        header = f.readline().strip().split("\t")
        for line in f:
            fields = line.strip().split("\t")
            if len(fields) >= 3:
                key = (fields[0], fields[1])
                pca_cases[key] = {
                    "phenotype": fields[2],
                    "pcs": fields[3:] if len(fields) > 3 else [],
                }

    # Write interval samples
    with open(args.output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["FID", "IID", "phenotype", "in_dedup", "interval"])
        for key in sorted(dedup_samples):
            case_info = pca_cases.get(key, {})
            writer.writerow([
                key[0], key[1],
                case_info.get("phenotype", "NA"),
                "yes",
                "included",
            ])

    logger.info(f"Interval samples: {len(dedup_samples)}")


if __name__ == "__main__":
    main()
