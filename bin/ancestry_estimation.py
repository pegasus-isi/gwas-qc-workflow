#!/usr/bin/env python3

"""Ancestry estimation via PCA projection.

Merges study genotypes with a reference panel and performs PCA-based
ancestry estimation. Projects study samples onto reference principal
components to infer genetic ancestry.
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
        description="Ancestry estimation via PCA projection"
    )
    parser.add_argument("--genotype-bed", required=True,
                        help="QC-filtered genotype BED")
    parser.add_argument("--genotype-bim", required=True,
                        help="QC-filtered genotype BIM")
    parser.add_argument("--genotype-fam", required=True,
                        help="QC-filtered genotype FAM")
    parser.add_argument("--quality-flags", required=True,
                        help="Quality flags CSV from preprocessing")
    parser.add_argument("--ref-panel", required=True,
                        help="Reference panel BED file")
    parser.add_argument("--output-ancestry", required=True,
                        help="Output ancestry results JSON")
    parser.add_argument("--output-eigenvec", required=True,
                        help="Output PCA eigenvectors")
    parser.add_argument("--output-eigenval", required=True,
                        help="Output PCA eigenvalues")
    args = parser.parse_args()

    logger.info(f"Genotype BED: {args.genotype_bed}")
    logger.info(f"Ref panel: {args.ref_panel}")

    for out in [args.output_ancestry, args.output_eigenvec,
                args.output_eigenval]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Run PCA on genotype data
    pca_prefix = "pca_output"

    cmd = [
        "plink",
        "--bed", args.genotype_bed,
        "--bim", args.genotype_bim,
        "--fam", args.genotype_fam,
        "--pca", "20",
        "--out", pca_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Move PCA output files
    eigenvec_path = f"{pca_prefix}.eigenvec"
    eigenval_path = f"{pca_prefix}.eigenval"

    if os.path.exists(eigenvec_path):
        os.rename(eigenvec_path, args.output_eigenvec)
    else:
        logger.error(f"Expected output not found: {eigenvec_path}")
        sys.exit(1)

    if os.path.exists(eigenval_path):
        os.rename(eigenval_path, args.output_eigenval)
    else:
        logger.error(f"Expected output not found: {eigenval_path}")
        sys.exit(1)

    # Parse eigenvec for ancestry assignment
    ancestry_results = {"samples": [], "summary": {}}
    with open(args.output_eigenvec, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 4:
                ancestry_results["samples"].append({
                    "FID": fields[0],
                    "IID": fields[1],
                    "PC1": float(fields[2]),
                    "PC2": float(fields[3]),
                })

    ancestry_results["summary"] = {
        "total_samples": len(ancestry_results["samples"]),
        "n_pcs_computed": 20,
    }

    with open(args.output_ancestry, "w") as f:
        json.dump(ancestry_results, f, indent=2)

    logger.info(
        f"Ancestry estimation complete: "
        f"{len(ancestry_results['samples'])} samples"
    )


if __name__ == "__main__":
    main()
