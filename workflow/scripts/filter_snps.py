#!/usr/bin/env python
"""SNP filter: the gradient forest SNP set (--maf 0) and the genotype PCA/ADMIXTURE set
(--maf genotypes.structure_maf).

Counts are over the individuals mapped to a population with coordinates
(qc/sample_pop.tsv); other VCF samples are kept in the output but not counted.
In order, a site is removed when it is
  1. not a biallelic SNP;
  2. monomorphic: minor allele count (MAC) 0 among those individuals;
  3. a singleton: MAC 1 (the minor allele is carried by one gene copy);
  4. (--maf > 0) of minor allele frequency below --maf, over the called genotypes;
  5. (--thin 1) not the first SNP of its locus that passes the filters above.
     The locus is the VCF ID column: in de novo RAD-seq VCFs (e.g. Stacks) the ID
     is the RAD locus, shared by every SNP on it, and CHROM is a placeholder.
     Sites with no ID (".") are never thinned, so a VCF without IDs, or with a
     unique ID per SNP, is unchanged. Thinning comes after the MAF filter, so a
     locus is kept whenever any of its SNPs passes.
Writes the kept sites (all VCF samples, header unchanged) to --out-vcf (gzip), a
table of counts to --out-summary (category, n_snps), and how thinning applied to
--out-thinning (item, value).
"""
import argparse
import gzip
import sys
from collections import Counter

import numpy as np
import pandas as pd
from cyvcf2 import VCF

CATEGORIES = ["total", "not_biallelic_snp", "monomorphic", "singleton", "below_maf", "other_snp_on_locus", "kept"]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vcf", required=True)
    p.add_argument("--sample-pop", required=True)
    p.add_argument("--thin", type=int, choices=(0, 1), default=1, help="1 = one SNP per locus (VCF ID)")
    p.add_argument("--maf", type=float, default=0.0, help="minimum minor allele frequency; 0 = none")
    p.add_argument("--out-vcf", required=True)
    p.add_argument("--out-summary", required=True)
    p.add_argument("--out-thinning", required=True)
    a = p.parse_args()
    if not 0 <= a.maf < 0.5:
        sys.exit(f"ERROR: --maf must be in [0, 0.5), got {a.maf}")

    ids = set(pd.read_csv(a.sample_pop, sep="\t", dtype=str).vcf_id)
    vcf = VCF(a.vcf, gts012=False, lazy=True, threads=2)
    use = np.array([s in ids for s in vcf.samples])
    if use.sum() < 2:
        sys.exit("ERROR: fewer than 2 mapped individuals in the VCF")

    n = Counter()
    seen = set()          # loci with a kept SNP
    loci = set()          # loci with a SNP passing the filters before thinning
    n_no_id = 0
    with gzip.open(a.out_vcf, "wt", compresslevel=4) as out:
        out.write(vcf.raw_header)
        for v in vcf:
            n["total"] += 1
            if len(v.ALT) != 1 or not v.is_snp:
                n["not_biallelic_snp"] += 1
                continue
            gt = v.gt_types[use]  # 0 hom-ref, 1 het, 2 unknown, 3 hom-alt
            n_copies = 2 * int((gt != 2).sum())
            alt = int((gt == 1).sum() + 2 * (gt == 3).sum())
            mac = min(alt, n_copies - alt)
            if mac == 0:
                n["monomorphic"] += 1
                continue
            if mac == 1:
                n["singleton"] += 1
                continue
            if mac / n_copies < a.maf:
                n["below_maf"] += 1
                continue
            locus = v.ID
            if locus in (None, "."):
                n_no_id += 1
            else:
                loci.add(locus)
                if a.thin and locus in seen:
                    n["other_snp_on_locus"] += 1
                    continue
                seen.add(locus)
            out.write(str(v))
            n["kept"] += 1
    if n["kept"] == 0:
        sys.exit("ERROR: no SNPs left after filtering")

    summ = pd.DataFrame({"category": CATEGORIES, "n_snps": [n[c] for c in CATEGORIES]})
    summ.to_csv(a.out_summary, sep="\t", index=False)

    n_snps = n["kept"] + n["other_snp_on_locus"]
    if n_no_id == n_snps:
        status = "no locus IDs in the VCF (ID column '.'); not thinned"
    elif len(loci) + n_no_id == n_snps:
        status = "already one SNP per locus (every VCF ID is unique)"
    elif a.thin:
        status = "thinned to one SNP per locus (the first SNP of each VCF ID that passes the filters)"
    else:
        status = "not thinned (thinning turned off); loci have several SNPs"
    thin = pd.DataFrame({
        "item": ["thinning", "maf_min", "snps_before_thinning", "loci", "snps_without_id", "snps_kept"],
        "value": [status, f"{a.maf:g}", n_snps, len(loci), n_no_id, n["kept"]],
    })
    thin.to_csv(a.out_thinning, sep="\t", index=False)
    print(summ.to_string(index=False))
    print(thin.to_string(index=False))


if __name__ == "__main__":
    main()
