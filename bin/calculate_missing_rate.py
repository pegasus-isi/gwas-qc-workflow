#!/usr/bin/env python3

"""Calculate SNP-level and sample-level missing data rates.

Reads PLINK .imiss and .lmiss files, applies call rate thresholds,
and identifies SNPs/samples that fail QC.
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


def parse_miss_file(filepath):
    """Parse a PLINK .imiss or .lmiss file."""
    records = []
    with open(filepath, "r") as f:
        header = f.readline().strip().split()
        for line in f:
            fields = line.strip().split()
            if len(fields) == len(header):
                records.append(dict(zip(header, fields)))
    return records


def main():
    parser = argparse.ArgumentParser(
        description="Calculate missing rates and apply thresholds"
    )
    parser.add_argument("--sample-rates", required=True,
                        help="Input sample call rates (.imiss)")
    parser.add_argument("--snp-rates", required=True,
                        help="Input SNP call rates (.lmiss)")
    parser.add_argument("--threshold", type=float, default=0.95,
                        help="Minimum call rate threshold")
    parser.add_argument("--output-report", required=True,
                        help="Output JSON report")
    parser.add_argument("--output-filtered-snps", required=True,
                        help="Output list of SNPs failing QC")
    args = parser.parse_args()

    logger.info(f"Sample rates: {args.sample_rates}")
    logger.info(f"SNP rates: {args.snp_rates}")
    logger.info(f"Threshold: {args.threshold}")

    for out in [args.output_report, args.output_filtered_snps]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    max_missing = 1.0 - args.threshold

    # Parse sample missing rates
    sample_records = parse_miss_file(args.sample_rates)
    sample_fail = []
    for rec in sample_records:
        f_miss = float(rec.get("F_MISS", 0))
        if f_miss > max_missing:
            sample_fail.append(rec)

    # Parse SNP missing rates
    snp_records = parse_miss_file(args.snp_rates)
    snp_fail = []
    for rec in snp_records:
        f_miss = float(rec.get("F_MISS", 0))
        if f_miss > max_missing:
            snp_fail.append(rec)

    # Write filtered SNPs list
    with open(args.output_filtered_snps, "w") as f:
        for rec in snp_fail:
            f.write(rec.get("SNP", "") + "\n")

    # Write report
    report = {
        "threshold": args.threshold,
        "max_missing_rate": max_missing,
        "total_samples": len(sample_records),
        "samples_passing": len(sample_records) - len(sample_fail),
        "samples_failing": len(sample_fail),
        "total_snps": len(snp_records),
        "snps_passing": len(snp_records) - len(snp_fail),
        "snps_failing": len(snp_fail),
    }

    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    logger.info(
        f"Samples: {report['samples_passing']}/{report['total_samples']} pass"
    )
    logger.info(
        f"SNPs: {report['snps_passing']}/{report['total_snps']} pass"
    )


if __name__ == "__main__":
    main()
