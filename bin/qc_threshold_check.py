#!/usr/bin/env python3

"""QC threshold check: filter samples and SNPs that fail call rate QC.

Applies the missing rate threshold to generate pass/fail sample lists
and a threshold evaluation report.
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
        description="QC threshold check and sample filtering"
    )
    parser.add_argument("--missing-report", required=True,
                        help="Missing rate report JSON")
    parser.add_argument("--filtered-snps", required=True,
                        help="List of SNPs failing QC")
    parser.add_argument("--bed", required=True, help="Input BED file")
    parser.add_argument("--bim", required=True, help="Input BIM file")
    parser.add_argument("--fam", required=True, help="Input FAM file")
    parser.add_argument("--threshold", type=float, default=0.95,
                        help="Call rate threshold")
    parser.add_argument("--output-pass", required=True,
                        help="Output passing samples list")
    parser.add_argument("--output-fail", required=True,
                        help="Output failing samples list")
    parser.add_argument("--output-report", required=True,
                        help="Output threshold report JSON")
    args = parser.parse_args()

    logger.info(f"Missing report: {args.missing_report}")
    logger.info(f"Threshold: {args.threshold}")

    for out in [args.output_pass, args.output_fail, args.output_report]:
        out_dir = os.path.dirname(out)
        if out_dir:
            os.makedirs(out_dir, exist_ok=True)

    # Load missing rate report
    with open(args.missing_report, "r") as f:
        missing_report = json.load(f)

    # Run PLINK to filter by missing rate
    max_missing = 1.0 - args.threshold
    tmp_prefix = "qc_filtered"

    cmd = [
        "plink",
        "--bed", args.bed,
        "--bim", args.bim,
        "--fam", args.fam,
        "--geno", str(max_missing),
        "--mind", str(max_missing),
        "--make-just-fam",
        "--out", tmp_prefix,
    ]

    logger.info(f"Running: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        sys.exit(result.returncode)

    # Read passing samples from PLINK output
    pass_samples = set()
    fam_out = f"{tmp_prefix}.fam"
    if os.path.exists(fam_out):
        with open(fam_out, "r") as f:
            for line in f:
                fields = line.strip().split()
                if len(fields) >= 2:
                    pass_samples.add((fields[0], fields[1]))

    # Read all samples from original FAM
    all_samples = []
    with open(args.fam, "r") as f:
        for line in f:
            fields = line.strip().split()
            if len(fields) >= 2:
                all_samples.append((fields[0], fields[1]))

    # Write pass/fail lists
    with open(args.output_pass, "w") as f:
        for fid, iid in all_samples:
            if (fid, iid) in pass_samples:
                f.write(f"{fid}\t{iid}\n")

    with open(args.output_fail, "w") as f:
        for fid, iid in all_samples:
            if (fid, iid) not in pass_samples:
                f.write(f"{fid}\t{iid}\n")

    # Write report
    report = {
        "threshold": args.threshold,
        "total_samples": len(all_samples),
        "passing_samples": len(pass_samples),
        "failing_samples": len(all_samples) - len(pass_samples),
        "missing_report_summary": missing_report,
    }

    with open(args.output_report, "w") as f:
        json.dump(report, f, indent=2)

    logger.info(
        f"Pass: {len(pass_samples)}, "
        f"Fail: {len(all_samples) - len(pass_samples)}"
    )


if __name__ == "__main__":
    main()
