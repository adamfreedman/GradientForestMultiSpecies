# Input validation, the SNP filter, VCF -> population allele frequencies, and a genotype PCA.


rule validate_inputs:
    input:
        vcf=sample_col("vcf"),
        popmap=sample_col("popmap"),
        latlongs=sample_col("latlongs"),
        tif=rules.prep_env_stack.output.tif,
    output:
        report=sp_dir("qc/validation.txt"),
        sample_pop=sp_dir("qc/sample_pop.tsv"),
        unmapped=sp_dir("qc/unmapped_samples.tsv"),
    params:
        regex=lambda wc: SAMPLES.loc[wc.species, "id_regex"],
        snap=config["env"].get("max_snap_km", 0),
    log:
        f"{OUT}/logs/{{species}}/validate_inputs.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/validate_inputs.py --vcf {input.vcf} --popmap {input.popmap} "
        "--latlongs {input.latlongs} --env-tif {input.tif} --id-regex '{params.regex}' "
        "--max-snap-km {params.snap} --out-report {output.report} "
        "--out-sample-pop {output.sample_pop} --out-unmapped {output.unmapped} > {log} 2>&1"


rule filter_snps:
    """SNPs used by gradient forest, the genotype PCA and ADMIXTURE: biallelic SNPs with a
    minor allele count of at least 2 among the mapped individuals, thinned to one SNP per
    locus (VCF ID) unless thin_per_locus is false (run_slurm.sh --no-thinning)"""
    input:
        vcf=sample_col("vcf"),
        sample_pop=sp_dir("qc/sample_pop.tsv"),
    output:
        vcf=sp_dir("genotypes/filtered.vcf.gz"),
        summary=sp_dir("genotypes/snp_prefilter_summary.tsv"),
        thinning=sp_dir("genotypes/thinning.tsv"),
    params:
        thin=int(THIN_PER_LOCUS),
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        f"{OUT}/logs/{{species}}/filter_snps.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/filter_snps.py --vcf {input.vcf} --sample-pop {input.sample_pop} "
        "--thin {params.thin} --out-vcf {output.vcf} --out-summary {output.summary} "
        "--out-thinning {output.thinning} > {log} 2>&1"


rule filter_snps_structure:
    """SNPs for the genotype PCA and ADMIXTURE: as filter_snps (gradient forest), plus MAF >=
    genotypes.structure_maf, applied before thinning, so a locus is kept whenever any of its
    SNPs passes"""
    input:
        vcf=sample_col("vcf"),
        sample_pop=sp_dir("qc/sample_pop.tsv"),
    output:
        vcf=sp_dir("genotypes/filtered_structure.vcf.gz"),
        summary=sp_dir("genotypes/structure_prefilter_summary.tsv"),
        thinning=sp_dir("genotypes/structure_thinning.tsv"),
    params:
        thin=int(THIN_PER_LOCUS),
        maf=STRUCTURE_MAF,
    resources:
        mem_mb=4000,
        runtime=120,
    log:
        f"{OUT}/logs/{{species}}/filter_snps_structure.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/filter_snps.py --vcf {input.vcf} --sample-pop {input.sample_pop} "
        "--thin {params.thin} --maf {params.maf} --out-vcf {output.vcf} --out-summary {output.summary} "
        "--out-thinning {output.thinning} > {log} 2>&1"


rule vcf_to_popfreq:
    input:
        vcf=rules.filter_snps.output.vcf,
        sample_pop=sp_dir("qc/sample_pop.tsv"),
        sites=sp_dir("env_sites.tsv"),
    output:
        freq=sp_dir("genotypes/popfreq.tsv"),
        summary=sp_dir("genotypes/snp_filter_summary.tsv"),
        pops=sp_dir("genotypes/pop_counts.tsv"),
        snp_info=sp_dir("genotypes/snp_info.tsv"),
    params:
        min_ind=min_ind_per_pop,
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        f"{OUT}/logs/{{species}}/vcf_to_popfreq.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/vcf_to_popfreq.py --vcf {input.vcf} --sample-pop {input.sample_pop} "
        "--env-sites {input.sites} --min-ind-per-pop {params.min_ind} "
        "--out {output.freq} --out-summary {output.summary} --out-pops {output.pops} "
        "--out-snp-info {output.snp_info} > {log} 2>&1"


rule genotype_pca:
    """PCA of individual genotypes: population structure and sample QC (not used by GF)."""
    input:
        vcf=rules.filter_snps_structure.output.vcf,
        sample_pop=sp_dir("qc/sample_pop.tsv"),
        sites=sp_dir("env_sites.tsv"),
        pops=sp_dir("genotypes/pop_counts.tsv"),
    output:
        variance=sp_dir("pca/variance_explained.tsv"),
        scores=sp_dir("pca/sample_scores.tsv"),
        info=sp_dir("pca/pca_info.tsv"),
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        f"{OUT}/logs/{{species}}/genotype_pca.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/genotype_pca.py --vcf {input.vcf} --sample-pop {input.sample_pop} "
        "--env-sites {input.sites} --pop-counts {input.pops} --out-variance {output.variance} "
        "--out-scores {output.scores} --out-info {output.info} > {log} 2>&1"


rule pca_population_check:
    """Individuals closer (on the first PCs) to another population's median than to their own."""
    input:
        scores=sp_dir("pca/sample_scores.tsv"),
    output:
        sp_dir("pca/population_check.tsv"),
    params:
        args=(
            f"--n-pcs {PCA_CHECK.get('n_pcs', 4)} --min-ratio {PCA_CHECK.get('min_ratio', 2)} "
            f"--min-spread-ratio {PCA_CHECK.get('min_spread_ratio', 3)}"
        ),
    log:
        f"{OUT}/logs/{{species}}/pca_population_check.log",
    conda:
        "../envs/py_geo.yaml"
    shell:
        "python {SCRIPTS}/pca_population_check.py --scores {input.scores} {params.args} --out {output} > {log} 2>&1"


rule plot_genotype_pca:
    input:
        scores=sp_dir("pca/sample_scores.tsv"),
        check=sp_dir("pca/population_check.tsv"),
        variance=sp_dir("pca/variance_explained.tsv"),
        info=sp_dir("pca/pca_info.tsv"),
    output:
        expand(sp_dir("pca/pca_{pair}.{ext}"), pair=["pc1_pc2", "pc1_pc3"], ext=["pdf", "png"], allow_missing=True),
    params:
        outdir=sp_dir("pca"),
    log:
        f"{OUT}/logs/{{species}}/plot_genotype_pca.log",
    conda:
        "../envs/r_gf.yaml"
    shell:
        "Rscript {SCRIPTS}/plot_genotype_pca.R --species='{wildcards.species}' --scores={input.scores} "
        "--variance={input.variance} --info={input.info} --check={input.check} --outdir={params.outdir} > {log} 2>&1"
