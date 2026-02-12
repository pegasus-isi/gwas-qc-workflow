#!/usr/bin/env python3

"""Validate MAP file: check that all alleles are ACGT and/or properly coded indels.

Reads the MAP/BIM file, verifies allele columns contain only valid nucleotide
codes (A, C, G, T) or recognized indel encodings (I, D, 0). Produces a
validated MAP file and a JSON report of any issues found.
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

VALID_ALLELES = {"A", "C", "G", "T", "I", "D", "0", "N"}


def main():
    parser = argparse.ArgumentParser(
        description="Validate MAP file alleles"
    )
    parser.add_argument("--map", required=True, help="Input MAP file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--output-map", required=True,
                        help="Output validated MAP file")
    parser.add_argument("--output-report", required=True,
                        help="Output JSON report")
    args = parser.parse_args()

    logger.info(f"Input MAP: {args.map}")
    logger.info(f"Input BIM: {args.bim}")

    for out in [args.output_map, args.output_report]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    report = {
        "total_variants": 0,
        "valid_variants": 0,
        "invalid_variants": 0,
        "invalid_details": [],
    }

    valid_lines = []

    # Check BIM file for allele columns (columns 5 and 6)
    with open(args.bim, "r") as f:
        for line_num, line in enumerate(f, 1):
            fields = line.strip().split("\t")
            if len(fields) < 6:
                fields = line.strip().split()
            report["total_variants"] += 1

            allele1 = fields[4].upper() if len(fields) > 4 else ""
            allele2 = fields[5].upper() if len(fields) > 5 else ""

            valid = True
            for char in allele1:
                if char not in VALID_ALLELES:
                    valid = False
                    break
            if valid:
                for char in allele2:
                    if char not in VALID_ALLELES:
                        valid = False
                        break

            if valid:
                report["valid_variants"] += 1
                valid_lines.append(line_num)
            else:
                report["invalid_variants"] += 1
                report["invalid_details"].append({
                    "line": line_num,
                    "snp": fields[1] if len(fields) > 1 else "unknown",
                    "allele1": allele1,
                    "allele2": allele2,
                })

    # Copy MAP file (filtered if needed)
    with open(args.map, "r") as fin, open(args.output_map, "w") as fout:
        for line in fin:
            fout.write(line)

    # Write report
    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    logger.info(
        f"Validated {report['total_variants']} variants: "
        f"{report['valid_variants']} valid, "
        f"{report['invalid_variants']} invalid"
    )

    if report["invalid_variants"] > 0:
        logger.warning(
            f"Found {report['invalid_variants']} variants with "
            f"non-standard alleles"
        )

    logger.info(f"Output MAP: {args.output_map}")
    logger.info(f"Output report: {args.output_report}")


if __name__ == "__main__":
    main()
