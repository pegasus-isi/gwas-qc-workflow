#!/usr/bin/env python3

"""Validate overlap rules across expert subsets and multiethnic data.

Checks for consistency between expert-validated subsets and multiethnic
ancestry assignments, producing a validated results file.
"""

import argparse
import csv
import json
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
        description="Overlap validation of expert subsets"
    )
    parser.add_argument("--expert-subset", required=True,
                        help="Expert subset CSV")
    parser.add_argument("--multiethnic", required=True,
                        help="Multiethnic intersection CSV")
    parser.add_argument("--output", required=True,
                        help="Output validated results JSON")
    args = parser.parse_args()

    logger.info(f"Expert subset: {args.expert_subset}")

    out_dir = os.path.dirname(args.output)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    # Load expert subset
    expert_data = {}
    with open(args.expert_subset, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (row["FID"], row["IID"])
            expert_data[key] = row

    # Load multiethnic data
    multiethnic_data = {}
    with open(args.multiethnic, "r") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (row["FID"], row["IID"])
            multiethnic_data[key] = row

    # Validate overlap
    validated = {
        "total_expert": len(expert_data),
        "total_multiethnic": len(multiethnic_data),
        "overlap": 0,
        "concordant": 0,
        "discordant": 0,
        "samples": [],
    }

    for key in expert_data:
        if key in multiethnic_data:
            validated["overlap"] += 1
            expert_group = expert_data[key].get("ancestry_group", "")
            multi_group = multiethnic_data[key].get("ancestry_group", "")
            concordant = expert_group == multi_group
            if concordant:
                validated["concordant"] += 1
            else:
                validated["discordant"] += 1
            validated["samples"].append({
                "FID": key[0],
                "IID": key[1],
                "expert_group": expert_group,
                "multiethnic_group": multi_group,
                "concordant": concordant,
            })

    with open(args.output, "w") as f:
        json.dump(validated, f, indent=2)

    logger.info(
        f"Overlap: {validated['overlap']}, "
        f"Concordant: {validated['concordant']}, "
        f"Discordant: {validated['discordant']}"
    )


if __name__ == "__main__":
    main()
