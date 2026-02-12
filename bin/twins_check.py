#!/usr/bin/env python3

"""Check for twin/duplicate samples using IBD estimation.

Uses PLINK --genome to compute identity-by-descent (IBD) estimates
and identifies sample pairs with high relatedness (potential twins
or duplicates).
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
        description="Twin/duplicate sample detection"
    )
    parser.add_argument("--genotype-bed", required=True,
                        help="QC-filtered genotype BED")
    parser.add_argument("--genotype-bim", required=True,
                        help="QC-filtered genotype BIM")
    parser.add_argument("--genotype-fam", required=True,
                        help="QC-filtered genotype FAM")
    parser.add_argument("--pca-merged", required=True,
                        help="Merged PCA results")
    parser.add_argument("--output-report", required=True,
                        help="Output twins report JSON")
    parser.add_argument("--output-samples", required=True,
                        help="Output deduplicated sample list")
    args = parser.parse_args()

    logger.info(f"Genotype BED: {args.genotype_bed}")

    for out in [args.output_report, args.output_samples]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Run PLINK --genome for IBD estimation
    ibd_prefix = "ibd_check"
    cmd = [
        "plink",
        "--bed", args.genotype_bed,
        "--bim", args.genotype_bim,
        "--fam", args.genotype_fam,
        "--genome",
        "--min", "0.185",
        "--out", ibd_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Parse IBD results
    genome_file = f"{ibd_prefix}.genome"
    related_pairs = []
    twins = []
    samples_to_remove = set()

    if os.path.exists(genome_file):
        with open(genome_file, "r") as f:
            header = f.readline().strip().split()
            for line in f:
                fields = line.strip().split()
                if len(fields) == len(header):
                    rec = dict(zip(header, fields))
                    pi_hat = float(rec.get("PI_HAT", 0))
                    related_pairs.append(rec)
                    if pi_hat > 0.9:
                        twins.append(rec)
                        # Remove one from each twin pair
                        samples_to_remove.add(
                            (rec.get("FID2", ""), rec.get("IID2", ""))
                        )

    # Get all samples from FAM
    all_samples = []
    with open(args.genotype_fam, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 2:
                all_samples.append((fields[0], fields[1]))

    # Write deduplicated sample list
    with open(args.output_samples, "w") as f:
        for fid, iid in all_samples:
            if (fid, iid) not in samples_to_remove:
                f.write(f"{fid}\t{iid}\n")

    # Write report
    report = {
        "total_samples": len(all_samples),
        "related_pairs": len(related_pairs),
        "twin_pairs": len(twins),
        "samples_removed": len(samples_to_remove),
        "samples_retained": len(all_samples) - len(samples_to_remove),
        "has_twins": len(twins) > 0,
    }

    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    logger.info(
        f"Found {len(twins)} twin pairs, "
        f"removed {len(samples_to_remove)} duplicates"
    )


if __name__ == "__main__":
    main()
