#!/usr/bin/env python3

"""Generate synthetic PLINK test data for the GWAS QC workflow.

Creates valid .bed/.bim/.fam/.map files with realistic characteristics
including:
  - Multiple chromosomes with plausible SNP positions
  - A mix of case/control samples across families
  - Intentionally bad alleles in a few SNPs (to test map_file_security)
  - Samples with higher missing rates (to test QC thresholds)
  - A pair of near-identical samples (to test twins_check)
  - Variation in heterozygosity (to test het outlier detection)

Usage:
    python3 generate_test_data.py [--n-samples 100] [--n-snps 500]
"""

import argparse
import os
import random
import struct
import sys

random.seed(42)


def write_fam(filepath, n_samples):
    """Write a .fam file with case/control samples."""
    samples = []
    with open(filepath, "w") as f:
        for i in range(1, n_samples + 1):
            fid = f"FAM{i:04d}"
            iid = f"IND{i:04d}"
            father = "0"
            mother = "0"
            sex = 1 if i % 2 == 1 else 2  # alternating M/F
            # ~60% controls (1), ~40% cases (2)
            phenotype = 2 if i % 5 in (0, 1) else 1
            f.write(f"{fid}\t{iid}\t{father}\t{mother}\t{sex}\t{phenotype}\n")
            samples.append((fid, iid, sex, phenotype))
    return samples


def write_bim(filepath, n_snps, inject_bad_alleles=5):
    """Write a .bim file with SNPs across multiple chromosomes."""
    allele_pairs = [("A", "G"), ("C", "T"), ("A", "C"), ("G", "T"), ("A", "T")]
    snps = []
    bad_snp_indices = set(random.sample(range(n_snps), min(inject_bad_alleles, n_snps)))

    with open(filepath, "w") as f:
        for i in range(n_snps):
            chrom = (i % 22) + 1
            snp_id = f"rs{10000 + i}"
            cm = 0
            bp = 10000 + (i // 22) * 5000 + random.randint(0, 4999)
            if i in bad_snp_indices:
                # Inject invalid alleles to test map_file_security
                a1, a2 = random.choice([("X", "G"), ("A", "Z"), ("1", "2")])
            else:
                a1, a2 = random.choice(allele_pairs)
            f.write(f"{chrom}\t{snp_id}\t{cm}\t{bp}\t{a1}\t{a2}\n")
            snps.append((chrom, snp_id, cm, bp, a1, a2))
    return snps, bad_snp_indices


def write_map(filepath, snps):
    """Write a .map file (4-column variant of .bim)."""
    with open(filepath, "w") as f:
        for chrom, snp_id, cm, bp, a1, a2 in snps:
            f.write(f"{chrom}\t{snp_id}\t{cm}\t{bp}\n")


def write_bed(filepath, n_samples, n_snps, high_missing_samples=None,
              twin_pairs=None, high_het_samples=None):
    """Write a valid PLINK .bed file (SNP-major mode).

    Genotype encoding (2 bits per sample):
      00 = homozygous A1/A1
      01 = missing
      10 = heterozygous A1/A2
      11 = homozygous A2/A2
    """
    if high_missing_samples is None:
        high_missing_samples = set()
    if twin_pairs is None:
        twin_pairs = []
    if high_het_samples is None:
        high_het_samples = set()

    # Build twin mapping: second twin copies genotypes from first
    twin_map = {}
    for s1, s2 in twin_pairs:
        twin_map[s2] = s1

    bytes_per_snp = (n_samples + 3) // 4

    with open(filepath, "wb") as f:
        # Magic bytes + SNP-major mode
        f.write(struct.pack("BBB", 0x6C, 0x1B, 0x01))

        for snp_idx in range(n_snps):
            # Generate genotypes for all samples for this SNP
            genotypes = []
            for sample_idx in range(n_samples):
                if sample_idx in high_missing_samples and random.random() < 0.15:
                    # 15% missing rate for high-missing samples
                    genotypes.append(0b01)
                elif sample_idx in high_het_samples:
                    # Force mostly heterozygous for het outlier samples
                    r = random.random()
                    if r < 0.7:
                        genotypes.append(0b10)  # het
                    elif r < 0.85:
                        genotypes.append(0b00)  # hom A1
                    else:
                        genotypes.append(0b11)  # hom A2
                else:
                    # Normal genotype distribution (HWE-ish)
                    r = random.random()
                    if r < 0.25:
                        genotypes.append(0b00)  # hom A1 (p^2 ~ 0.25)
                    elif r < 0.75:
                        genotypes.append(0b10)  # het (2pq ~ 0.50)
                    elif r < 0.98:
                        genotypes.append(0b11)  # hom A2 (q^2 ~ 0.23)
                    else:
                        genotypes.append(0b01)  # missing (~2%)

            # Apply twin copying
            for s2, s1 in twin_map.items():
                if s1 < len(genotypes) and s2 < len(genotypes):
                    genotypes[s2] = genotypes[s1]

            # Pack genotypes into bytes (4 samples per byte, LSB first)
            snp_bytes = bytearray(bytes_per_snp)
            for sample_idx in range(n_samples):
                byte_idx = sample_idx // 4
                bit_offset = (sample_idx % 4) * 2
                snp_bytes[byte_idx] |= (genotypes[sample_idx] << bit_offset)

            f.write(bytes(snp_bytes))


def write_ref_panel(data_dir, snps, n_ref_samples=50):
    """Write a minimal reference panel .bed/.bim/.fam for ancestry estimation."""
    ref_prefix = os.path.join(data_dir, "ref_panel")
    n_snps = len(snps)

    # Write ref FAM (use population labels as FID)
    populations = ["EUR", "AFR", "EAS", "SAS", "AMR"]
    with open(ref_prefix + ".fam", "w") as f:
        for i in range(1, n_ref_samples + 1):
            pop = populations[i % len(populations)]
            f.write(f"{pop}\tREF{i:04d}\t0\t0\t0\t-9\n")

    # Write ref BIM (same SNPs as study data, but only valid alleles)
    allele_pairs = [("A", "G"), ("C", "T"), ("A", "C"), ("G", "T"), ("A", "T")]
    with open(ref_prefix + ".bim", "w") as f:
        for chrom, snp_id, cm, bp, a1, a2 in snps:
            # Use valid alleles regardless of study data
            valid_a1, valid_a2 = random.choice(allele_pairs)
            f.write(f"{chrom}\t{snp_id}\t{cm}\t{bp}\t{valid_a1}\t{valid_a2}\n")

    # Write ref BED with population-structured genotypes
    bytes_per_snp = (n_ref_samples + 3) // 4
    with open(ref_prefix + ".bed", "wb") as f:
        f.write(struct.pack("BBB", 0x6C, 0x1B, 0x01))
        for snp_idx in range(n_snps):
            snp_bytes = bytearray(bytes_per_snp)
            for sample_idx in range(n_ref_samples):
                pop_idx = (sample_idx - 1) % len(populations)
                # Create population-specific allele frequencies
                freq_shift = pop_idx * 0.15
                r = random.random()
                if r < 0.2 + freq_shift:
                    geno = 0b00
                elif r < 0.7 + freq_shift * 0.3:
                    geno = 0b10
                else:
                    geno = 0b11
                byte_idx = sample_idx // 4
                bit_offset = (sample_idx % 4) * 2
                snp_bytes[byte_idx] |= (geno << bit_offset)
            f.write(bytes(snp_bytes))

    # Write ref MAP
    write_map(ref_prefix + ".map", snps)

    return ref_prefix


def main():
    parser = argparse.ArgumentParser(
        description="Generate synthetic PLINK test data for GWAS QC workflow"
    )
    parser.add_argument("--n-samples", type=int, default=100,
                        help="Number of samples (default: 100)")
    parser.add_argument("--n-snps", type=int, default=500,
                        help="Number of SNPs (default: 500)")
    parser.add_argument("--n-ref-samples", type=int, default=50,
                        help="Number of reference panel samples (default: 50)")
    parser.add_argument("--bad-alleles", type=int, default=5,
                        help="Number of SNPs with invalid alleles (default: 5)")
    parser.add_argument("--high-missing-samples", type=int, default=5,
                        help="Number of samples with high missing rate (default: 5)")
    parser.add_argument("--het-outlier-samples", type=int, default=3,
                        help="Number of samples with extreme heterozygosity (default: 3)")
    parser.add_argument("--twin-pairs", type=int, default=2,
                        help="Number of twin/duplicate pairs (default: 2)")
    parser.add_argument("--output-dir", type=str, default=None,
                        help="Output directory (default: data/test/)")
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = args.output_dir or os.path.join(script_dir, "data", "test")
    os.makedirs(data_dir, exist_ok=True)

    ref_dir = os.path.join(script_dir, "references")
    os.makedirs(ref_dir, exist_ok=True)

    n = args.n_samples
    m = args.n_snps

    print("=" * 60)
    print("GWAS QC Test Data Generator")
    print("=" * 60)
    print(f"  Samples:              {n}")
    print(f"  SNPs:                 {m}")
    print(f"  Reference samples:    {args.n_ref_samples}")
    print(f"  Bad-allele SNPs:      {args.bad_alleles}")
    print(f"  High-missing samples: {args.high_missing_samples}")
    print(f"  Het outlier samples:  {args.het_outlier_samples}")
    print(f"  Twin pairs:           {args.twin_pairs}")
    print(f"  Output dir:           {data_dir}")
    print(f"  Reference dir:        {ref_dir}")
    print("=" * 60)

    # Select special sample indices
    all_indices = list(range(n))
    random.shuffle(all_indices)

    idx = 0
    high_missing = set(all_indices[idx:idx + args.high_missing_samples])
    idx += args.high_missing_samples

    het_outliers = set(all_indices[idx:idx + args.het_outlier_samples])
    idx += args.het_outlier_samples

    twin_pairs = []
    for _ in range(args.twin_pairs):
        if idx + 1 < n:
            twin_pairs.append((all_indices[idx], all_indices[idx + 1]))
            idx += 2

    # Generate study data
    prefix = os.path.join(data_dir, "test")

    print("\nGenerating FAM file...")
    samples = write_fam(prefix + ".fam", n)
    print(f"  {len(samples)} samples written")

    print("Generating BIM file...")
    snps, bad_indices = write_bim(prefix + ".bim", m,
                                  inject_bad_alleles=args.bad_alleles)
    print(f"  {len(snps)} SNPs written ({len(bad_indices)} with invalid alleles)")

    print("Generating MAP file...")
    write_map(prefix + ".map", snps)

    print("Generating BED file...")
    write_bed(prefix + ".bed", n, m,
              high_missing_samples=high_missing,
              twin_pairs=twin_pairs,
              high_het_samples=het_outliers)
    bed_size = os.path.getsize(prefix + ".bed")
    print(f"  {bed_size:,} bytes written")

    # Generate reference panel
    print("\nGenerating reference panel...")
    ref_prefix = write_ref_panel(ref_dir, snps, n_ref_samples=args.n_ref_samples)
    print(f"  {args.n_ref_samples} reference samples across 5 populations")

    # Print summary of injected test scenarios
    print("\n" + "=" * 60)
    print("Test Scenarios Injected")
    print("=" * 60)

    print(f"\nInvalid alleles in SNPs (should be caught by map_file_security):")
    for i in sorted(bad_indices):
        print(f"  {snps[i][1]} on chr{snps[i][0]}: {snps[i][4]}/{snps[i][5]}")

    print(f"\nHigh missing-rate samples (should fail QC threshold):")
    for idx in sorted(high_missing):
        fid, iid = samples[idx][0], samples[idx][1]
        print(f"  {fid} {iid}")

    print(f"\nHigh heterozygosity samples (should be het outliers):")
    for idx in sorted(het_outliers):
        fid, iid = samples[idx][0], samples[idx][1]
        print(f"  {fid} {iid}")

    print(f"\nTwin/duplicate pairs (should be detected by IBD):")
    for s1, s2 in twin_pairs:
        f1, i1 = samples[s1][0], samples[s1][1]
        f2, i2 = samples[s2][0], samples[s2][1]
        print(f"  {f1} {i1} <-> {f2} {i2}")

    # Print run instructions
    print("\n" + "=" * 60)
    print("To generate the workflow:")
    print("=" * 60)
    print(f"""
./workflow_generator.py \\
    --bed {prefix}.bed \\
    --bim {prefix}.bim \\
    --fam {prefix}.fam \\
    --map {prefix}.map \\
    --ref-panel {ref_prefix}.bed \\
    --output workflow.yml
""")

    print("Files created:")
    for ext in [".bed", ".bim", ".fam", ".map"]:
        path = prefix + ext
        size = os.path.getsize(path)
        print(f"  {path} ({size:,} bytes)")
    for ext in [".bed", ".bim", ".fam", ".map"]:
        path = ref_prefix + ext
        size = os.path.getsize(path)
        print(f"  {path} ({size:,} bytes)")


if __name__ == "__main__":
    main()
