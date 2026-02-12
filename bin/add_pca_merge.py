#!/usr/bin/env python3

"""Merge PCA results across cases and merged datasets.

Combines PCA eigenvectors with multiethnic intersection data to produce
merged PCA results and case-specific PCA results.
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
        description="Merge PCA results across cases and datasets"
    )
    parser.add_argument("--pca-eigenvec", required=True,
                        help="PCA eigenvectors file")
    parser.add_argument("--multiethnic", required=True,
                        help="Multiethnic intersection CSV")
    parser.add_argument("--genotype-fam", required=True,
                        help="Genotype FAM file")
    parser.add_argument("--output-merged", required=True,
                        help="Output merged PCA results")
    parser.add_argument("--output-cases", required=True,
                        help="Output case-specific PCA results")
    args = parser.parse_args()

    logger.info(f"PCA eigenvec: {args.pca_eigenvec}")

    for out in [args.output_merged, args.output_cases]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Load PCA eigenvectors
    pca_data = {}
    with open(args.pca_eigenvec, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 4:
                key = (fields[0], fields[1])
                pca_data[key] = fields[2:]

    # Load multiethnic data
    multiethnic = {}
    with open(args.multiethnic, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (row["FID"], row["IID"])
            multiethnic[key] = row.get("ancestry_group", "unknown")

    # Load case/control status from FAM
    sample_status = {}
    with open(args.genotype_fam, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 6:
                key = (fields[0], fields[1])
                sample_status[key] = fields[5]  # phenotype column

    # Write merged PCA results
    with open(args.output_merged, "w") as f:
        f.write("FID\tIID\tancestry_group\t" +
                "\t".join([f"PC{i}" for i in range(1, 21)]) + "\n")
        for key, pcs in pca_data.items():
            group = multiethnic.get(key, "unknown")
            f.write(f"{key[0]}\t{key[1]}\t{group}\t" +
                    "\t".join(pcs[:20]) + "\n")

    # Write case-specific PCA results
    with open(args.output_cases, "w") as f:
        f.write("FID\tIID\tphenotype\t" +
                "\t".join([f"PC{i}" for i in range(1, 21)]) + "\n")
        for key, pcs in pca_data.items():
            status = sample_status.get(key, "NA")
            f.write(f"{key[0]}\t{key[1]}\t{status}\t" +
                    "\t".join(pcs[:20]) + "\n")

    logger.info(f"Merged PCA: {len(pca_data)} samples")


if __name__ == "__main__":
    main()
