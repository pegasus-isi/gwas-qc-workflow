#!/usr/bin/env python3

"""Aggregate QC metrics and identify heterozygosity outliers.

Computes per-sample heterozygosity using PLINK --het, identifies outliers
beyond a specified number of standard deviations, and produces a QC-filtered
genotype dataset.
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


def parse_het_file(filepath):
    """Parse PLINK .het file and compute heterozygosity rates."""
    samples = []
    with open(filepath, "r") as f:
        header = f.readline().strip().split()
        for line in f:
            fields = line.strip().split()
            if len(fields) == len(header):
                rec = dict(zip(header, fields))
                o_hom = float(rec.get("O(HOM)", 0))
                n_nm = float(rec.get("N(NM)", 1))
                het_rate = (n_nm - o_hom) / n_nm if n_nm > 0 else 0
                rec["het_rate"] = het_rate
                samples.append(rec)
    return samples


def main():
    parser = argparse.ArgumentParser(
        description="Aggregate heterozygosity outlier detection"
    )
    parser.add_argument("--bed", required=True, help="Input BED file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--fam", required=True, help="Input FAM file")
    parser.add_argument("--qc-pass-samples", required=True,
                        help="QC-passing samples list")
    parser.add_argument("--het-sd-threshold", type=float, default=3.0,
                        help="SD threshold for het outliers")
    parser.add_argument("--output-outliers", required=True,
                        help="Output het outliers list")
    parser.add_argument("--output-report", required=True,
                        help="Output het report JSON")
    parser.add_argument("--output-bed", required=True,
                        help="Output QC-filtered BED")
    parser.add_argument("--output-bim", required=True,
                        help="Output QC-filtered BIM")
    parser.add_argument("--output-fam", required=True,
                        help="Output QC-filtered FAM")
    args = parser.parse_args()

    logger.info(f"Input BED: {args.bed}")
    logger.info(f"Het SD threshold: {args.het_sd_threshold}")

    for out in [args.output_outliers, args.output_report, args.output_bed,
                args.output_bim, args.output_fam]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Run PLINK --het to compute heterozygosity
    tmp_prefix = "het_check"
    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--keep", args.qc_pass_samples,
        "--het",
        "--out", tmp_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Parse het file and find outliers
    het_file = f"{tmp_prefix}.het"
    if not os.path.exists(het_file):
        logger.error(f"Expected output not found: {het_file}")
        sys.exit(1)

    samples = parse_het_file(het_file)
    het_rates = [s["het_rate"] for s in samples]

    if het_rates:
        mean_het = sum(het_rates) / len(het_rates)
        variance = sum((x - mean_het) ** 2 for x in het_rates) / len(het_rates)
        sd_het = variance ** 0.5
    else:
        mean_het = 0
        sd_het = 0

    lower_bound = mean_het - args.het_sd_threshold * sd_het
    upper_bound = mean_het + args.het_sd_threshold * sd_het

    outliers = []
    non_outliers = []
    for s in samples:
        if s["het_rate"] < lower_bound or s["het_rate"] > upper_bound:
            outliers.append(s)
        else:
            non_outliers.append(s)

    # Write outliers list
    with open(args.output_outliers, "w") as f:
        for s in outliers:
            f.write(f"{s['FID']}\t{s['IID']}\n")

    # Write report
    report = {
        "mean_heterozygosity": mean_het,
        "sd_heterozygosity": sd_het,
        "sd_threshold": args.het_sd_threshold,
        "lower_bound": lower_bound,
        "upper_bound": upper_bound,
        "total_samples": len(samples),
        "outliers": len(outliers),
        "non_outliers": len(non_outliers),
    }

    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    # Create filtered genotype files (exclude outliers)
    out_prefix = args.output_bed
    if out_prefix.endswith(".bed"):
        out_prefix = out_prefix[:-4]

    # Write non-outlier keep list
    keep_file = "het_keep.txt"
    with open(keep_file, "w") as f:
        for s in non_outliers:
            f.write(f"{s['FID']}\t{s['IID']}\n")

    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--keep", keep_file,
        "--make-bed",
        "--out", out_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    logger.info(f"Outliers: {len(outliers)}, Kept: {len(non_outliers)}")


if __name__ == "__main__":
    main()
