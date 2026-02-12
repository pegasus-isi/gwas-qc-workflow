#!/usr/bin/env python3

"""Extract PLINK call rates per sample and per SNP.

Uses PLINK --missing to compute per-sample (imiss) and per-SNP (lmiss)
missing data rates from cleaned genotype files.
"""

import argparse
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
        description="Extract PLINK call rates"
    )
    parser.add_argument("--bed", required=True, help="Input BED file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--fam", required=True, help="Input FAM file")
    parser.add_argument("--output-sample-rates", required=True,
                        help="Output sample call rates (.imiss)")
    parser.add_argument("--output-snp-rates", required=True,
                        help="Output SNP call rates (.lmiss)")
    args = parser.parse_args()

    logger.info(f"Input BED: {args.bed}")

    for out in [args.output_sample_rates, args.output_snp_rates]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Use a temporary prefix for PLINK output
    tmp_prefix = "plink_missing"

    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--missing",
        "--out", tmp_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Move PLINK output files to expected locations
    imiss_path = f"{tmp_prefix}.imiss"
    lmiss_path = f"{tmp_prefix}.lmiss"

    if os.path.exists(imiss_path):
        os.rename(imiss_path, args.output_sample_rates)
    else:
        logger.error(f"Expected output not found: {imiss_path}")
        sys.exit(1)

    if os.path.exists(lmiss_path):
        os.rename(lmiss_path, args.output_snp_rates)
    else:
        logger.error(f"Expected output not found: {lmiss_path}")
        sys.exit(1)

    logger.info(f"Sample call rates: {args.output_sample_rates}")
    logger.info(f"SNP call rates: {args.output_snp_rates}")


if __name__ == "__main__":
    main()
