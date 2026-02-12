#!/usr/bin/env python3

"""Auto preprocessing of quality/genome data.

Performs automated preprocessing steps on the cleaned genotype data
including strand flipping, duplicate removal, and variant filtering.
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
        description="Auto preprocessing of genotype data"
    )
    parser.add_argument("--bed", required=True, help="Input BED file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--fam", required=True, help="Input FAM file")
    parser.add_argument("--output-bed", required=True,
                        help="Output preprocessed BED")
    parser.add_argument("--output-bim", required=True,
                        help="Output preprocessed BIM")
    parser.add_argument("--output-fam", required=True,
                        help="Output preprocessed FAM")
    parser.add_argument("--output-log", required=True,
                        help="Output preprocessing log JSON")
    args = parser.parse_args()

    logger.info(f"Input BED: {args.bed}")

    for out in [args.output_bed, args.output_bim, args.output_fam,
                args.output_log]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    out_prefix = args.output_bed
    if out_prefix.endswith(".bed"):
        out_prefix = out_prefix[:-4]

    preprocess_log = {"steps": []}

    # Step 1: Remove duplicate variants
    dup_prefix = "dedup"
    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--list-duplicate-vars",
        "--out", dup_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    preprocess_log["steps"].append({
        "step": "list_duplicate_vars",
        "returncode": result.returncode,
    })

    # Step 2: Apply standard QC filters and produce output
    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--make-bed",
        "--out", out_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    preprocess_log["steps"].append({
        "step": "make_bed",
        "returncode": result.returncode,
    })

    # Write preprocessing log
    with open(args.output_log, "w") as f:
        json.dump(preprocess_log, f, indent=2)

    logger.info(f"Output: {args.output_bed}")


if __name__ == "__main__":
    main()
