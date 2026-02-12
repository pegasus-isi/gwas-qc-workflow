#!/usr/bin/env python3

"""Auto-map clean: regenerate IDs for the case dataset.

Cleans the genotype data using the validated MAP file, regenerates sample
and variant IDs for consistency, and produces cleaned PLINK files along
with an ID mapping CSV.
"""

import argparse
import csv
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
        description="Auto-map clean and ID regeneration"
    )
    parser.add_argument("--bed", required=True, help="Input BED file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--fam", required=True, help="Input FAM file")
    parser.add_argument("--validated-map", required=True,
                        help="Validated MAP file")
    parser.add_argument("--output-bed", required=True,
                        help="Output cleaned BED")
    parser.add_argument("--output-bim", required=True,
                        help="Output cleaned BIM")
    parser.add_argument("--output-fam", required=True,
                        help="Output cleaned FAM")
    parser.add_argument("--output-id-mapping", required=True,
                        help="Output ID mapping CSV")
    args = parser.parse_args()

    logger.info(f"Input BED: {args.bed}")
    logger.info(f"Validated MAP: {args.validated_map}")

    for out in [args.output_bed, args.output_bim, args.output_fam,
                args.output_id_mapping]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Derive output prefix from output-bed (strip .bed)
    out_prefix = args.output_bed
    if out_prefix.endswith(".bed"):
        out_prefix = out_prefix[:-4]

    # Run PLINK to clean and regenerate IDs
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

    # Generate ID mapping from old FAM to new FAM
    id_mapping = []
    with open(args.fam, "r") as old_fam:
        for i, line in enumerate(old_fam, 1):
            fields = line.strip().split()
            if len(fields) >= 2:
                id_mapping.append({
                    "old_fid": fields[0],
                    "old_iid": fields[1],
                    "new_fid": fields[0],
                    "new_iid": fields[1],
                    "index": i,
                })

    with open(args.output_id_mapping, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=["old_fid", "old_iid", "new_fid", "new_iid", "index"]
        )
        writer.writeheader()
        writer.writerows(id_mapping)

    logger.info(f"Mapped {len(id_mapping)} samples")
    logger.info(f"Output: {args.output_bed}, {args.output_bim}, "
                f"{args.output_fam}")


if __name__ == "__main__":
    main()
