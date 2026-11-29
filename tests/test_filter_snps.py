"""filter_snps.py: biallelic SNPs, no monomorphic SNPs or singletons, MAF cut-off for the
PCA/ADMIXTURE set only, then one SNP per locus."""
import gzip

import pandas as pd
import pytest

from conftest import run_script

HEAD = """##fileformat=VCFv4.2
##contig=<ID=un>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta1\ta2\tb1\tb2\tx
"""
# x is in the VCF but not mapped to a population: not counted. 4 mapped individuals =
# 8 gene copies, so MAC 2 = MAF 0.25 and MAC 3 = MAF 0.375 (cut-off 0.3 in the tests)
BODY = [
    ("L0", "G,T", ["0/1", "0/0", "0/0", "0/0", "0/0"]),  # 1 multiallelic
    ("L0", "G", ["0/0", "0/0", "0/0", "./.", "1/1"]),    # 2 monomorphic among mapped individuals
    ("L1", "G", ["0/1", "0/0", "./.", "0/0", "0/1"]),    # 3 singleton (x not counted)
    ("L1", "G", ["0/1", "0/1", "0/0", "0/0", "0/0"]),    # 4 MAC 2: first on L1 for GF; below MAF
    ("L1", "G", ["1/1", "0/1", "0/0", "0/0", "0/0"]),    # 5 MAC 3: thinned for GF; first on L1 above MAF
    ("L2", "G", ["0/0", "0/0", "1/1", "1/1", "0/0"]),    # 6 MAC 4: kept in both
    ("L3", "G", ["1/1", "1/1", "1/1", "0/1", "0/0"]),    # 7 ALT is major; minor (REF) count 1: singleton
    (".", "G", ["0/1", "0/1", "0/0", "0/0", "0/0"]),     # 8 no ID, MAC 2: GF only
    (".", "G", ["0/1", "1/1", "0/0", "0/0", "0/0"]),     # 9 no ID, MAC 3: both
]


def run(tmp_path, body=BODY, thin=1, maf=0, check=True):
    vcf = tmp_path / "t.vcf"
    vcf.write_text(HEAD + "".join(f"un\t{i + 1}\t{sid}\tA\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n"
                                  for i, (sid, alt, g) in enumerate(body)))
    sp = tmp_path / "sp.tsv"
    sp.write_text("vcf_id\tpopid\na1\t1\na2\t1\nb1\t2\nb2\t2\n")
    out = {k: tmp_path / f"{k}_{maf}_{thin}" for k in ("vcf.gz", "summary.tsv", "thin.tsv")}
    p = run_script("filter_snps.py", "--vcf", vcf, "--sample-pop", sp, "--thin", thin, "--maf", maf,
                   "--out-vcf", out["vcf.gz"], "--out-summary", out["summary.tsv"],
                   "--out-thinning", out["thin.tsv"], check=check)
    return p, out


def kept_positions(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().splitlines()
    assert any(l.startswith("#CHROM") and l.endswith("\tx") for l in lines)  # all samples kept
    return [int(l.split("\t")[1]) for l in lines if not l.startswith("#")]


def tables(out):
    summ = dict(pd.read_csv(out["summary.tsv"], sep="\t").values)
    thin = dict(pd.read_csv(out["thin.tsv"], sep="\t", dtype=str).values)
    return summ, thin


def test_gradient_forest_set(tmp_path):
    """no MAF filter: first non-singleton SNP of each locus"""
    _, out = run(tmp_path)
    assert kept_positions(out["vcf.gz"]) == [4, 6, 8, 9]
    summ, thin = tables(out)
    assert summ == {"total": 9, "not_biallelic_snp": 1, "monomorphic": 1, "singleton": 2,
                    "below_maf": 0, "other_snp_on_locus": 1, "kept": 4}
    assert thin["thinning"].startswith("thinned to one SNP per locus")
    assert (thin["maf_min"], thin["snps_before_thinning"], thin["loci"], thin["snps_without_id"],
            thin["snps_kept"]) == ("0", "5", "2", "2", "4")


def test_maf_before_thinning(tmp_path):
    """L1 is kept through SNP 5, its first SNP above the MAF cut-off"""
    _, out = run(tmp_path, maf=0.3)
    assert kept_positions(out["vcf.gz"]) == [5, 6, 9]
    summ, thin = tables(out)
    assert summ["below_maf"] == 2 and summ["other_snp_on_locus"] == 0 and summ["kept"] == 3
    assert thin["maf_min"] == "0.3" and thin["thinning"].startswith("already one SNP per locus")


def test_no_thinning(tmp_path):
    _, out = run(tmp_path, thin=0)
    assert kept_positions(out["vcf.gz"]) == [4, 5, 6, 8, 9]
    summ, thin = tables(out)
    assert summ["other_snp_on_locus"] == 0 and summ["kept"] == 5
    assert thin["thinning"].startswith("not thinned (thinning turned off)")


@pytest.mark.parametrize("ids,status", [
    ([".", "."], "no locus IDs"),
    (["s1", "s2"], "already one SNP per locus"),
])
def test_status_when_nothing_to_thin(tmp_path, ids, status):
    g = ["0/1", "1/1", "0/0", "0/0", "0/0"]
    _, out = run(tmp_path, body=[(i, "G", g) for i in ids])
    summ, thin = tables(out)
    assert summ["kept"] == 2 and thin["thinning"].startswith(status)


def test_nothing_left(tmp_path):
    p, _ = run(tmp_path, body=[("s1", "G", ["0/1", "0/0", "0/0", "0/0", "0/0"])], check=False)
    assert p.returncode != 0 and "no SNPs left" in p.stderr


def test_bad_maf(tmp_path):
    p, _ = run(tmp_path, maf=0.6, check=False)
    assert p.returncode != 0 and "--maf must be" in p.stderr
