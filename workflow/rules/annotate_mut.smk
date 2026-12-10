# ====================================================================
# SNV / INDEL ANNOTATION (per tumor, per tool, per seqtype, per mode)
# ====================================================================
#
# Mirrors the per-tool snv/annotate_snv.sh and indel/annotate_indel.sh
# scripts under PRCGAP-paper/analysis/point_mutation_analysis/scripts/
# annotation/. The `compare_current_reference` /
# `filter_diff_references` germline-comparison steps are still deferred.
# `check_homozygous` is replaced by `check_unassigned`: a somatic mutation is
# essentially never homozygous and what looks homozygous is LOH, so the
# homozygous relabeling is gone, but its other half -- dropping the unassigned
# copy of a variant a haplotype-assigned record already covers at the same
# reference coordinate -- is kept. Coordinate annotation is kept:
#
#   prep_mut ──► coordconv (snv) ──┐
#            └─► bed2vcf ─► transanno_liftvcf (indel) ──┐
#                                                       ├──► annotate_mut_main
#                                                       │     (add_lift_coords →
#                                                       │      gene → rmsk → size →
#                                                       │      misa → cen → segdup →
#                                                       │      other →
#                                                       │      check_unassigned →
#                                                       │      snv context →
#                                                       │      population →
#                                                       │      reversion →
#                                                       │      filter_pass)
#   annotate_mut_final: population_mask (SNV-density mask built from the SNV
#                       table, rule population_mask) → SNV cluster triage
#
# coordconv liftover is applied to SNV only — INDEL needs proper
# VCF-aware liftover that transforms ref/alt alleles, which transanno
# provides.
#
# Point-mutation calling runs per available sequencing type, so every path
# below carries a {seqtype} (hifi / ont) segment. Both callers share the same
# postprocess directory layout: <tool>_post/{tumor}/{seqtype}/... .


def _mut_other_vcf_path(wildcards):
    """The bgzipped+tabix-indexed VCF for the `other` cross-check, or None.

    The cross-check compares the two callers WITHIN the same seqtype, so it
    only applies when config mutation_caller selects both. With a single caller
    the `point_mutation_other` column is left empty rather than pulling the
    unselected caller's whole chain into the DAG.

    The raw `deepsomatic/{tumor}/{seqtype}` / `clairs/{tumor}/{seqtype}`
    directory outputs aren't tracked at the file level, so we always go
    through the postprocess + index pipeline:
      `<tool>_post/{tumor}/{seqtype}/output.vcf.gz` ──► `mut_vcf_index` rule
      ──► `<tool>_post/{tumor}/{seqtype}/output.tabix.vcf.gz` (+ `.tbi`)
    Both clairs and deepsomatic carry SNV+INDEL together at this stage
    (clairs_postprocess_prepare concatenates output.vcf + indel.vcf;
    deepsomatic_postprocess_prepare copies output.vcf as-is).
    """
    if len(mutation_callers()) < 2:
        return None
    other_tool = "deepsomatic" if wildcards.tool == "clairs" else "clairs"
    return "{}_post/{}/{}/output.tabix.vcf.gz".format(
        other_tool, wildcards.tumor, wildcards.seqtype)


def _mut_other_vcf(wildcards):
    """Input-list form of _mut_other_vcf_path: empty when there is no other caller."""
    path = _mut_other_vcf_path(wildcards)
    return [path] if path else []


def _per_tool_indel_vcf(wildcards):
    """The per-tool tabix-indexed somatic VCF whose INDEL records bed2vcf
    joins against. Same indexed-VCF target used for the `other` check.
    """
    return "{}_post/{}/{}/output.tabix.vcf.gz".format(
        wildcards.tool, wildcards.tumor, wildcards.seqtype)


def _coordconv_snv_input(wildcards, ref):
    if chain_file(wildcards.tumor, ref):
        return (
            "annotate_snv/" + wildcards.tumor + "/" + wildcards.tool + "/"
            + wildcards.seqtype + "/workspace/"
            + wildcards.tumor + "." + wildcards.tool + ".snv.coordconv_" + ref + ".bed"
        )
    return []


def _liftvcf_indel_input(wildcards, ref):
    if chain_file(wildcards.tumor, ref):
        return (
            "annotate_indel/" + wildcards.tumor + "/" + wildcards.tool + "/"
            + wildcards.seqtype + "/workspace/"
            + wildcards.tumor + "." + wildcards.tool + ".indel.liftvcf_" + ref + ".vcf.gz"
        )
    return []


def _lift_input(wildcards, ref):
    if wildcards.mode == "snv":
        return _coordconv_snv_input(wildcards, ref)
    return _liftvcf_indel_input(wildcards, ref)


def _lift_param(wildcards, ref):
    paths = _lift_input(wildcards, ref)
    if isinstance(paths, list):
        return ""
    return paths


# ====================================================================
# VCF INDEX: re-bgzip + tabix-index the postprocess output VCF.
#
# clairs_postprocess_prepare emits a regular-gzip concatenation of two
# gzip members (not bgzip), and deepsomatic_postprocess_prepare just
# `cp`s the raw VCF without a `.tbi`. Both downstream consumers
# (`bed2vcf.py` and `add_annotation_mut.py other`) use
# `pysam.TabixFile`, which needs bgzip + tbi. This rule normalizes
# both into a single tabix-ready form.
# ====================================================================

rule mut_vcf_index:
    input:
        vcf="{tool}_post/{tumor}/{seqtype}/output.vcf.gz",
    output:
        vcf="{tool}_post/{tumor}/{seqtype}/output.tabix.vcf.gz",
        tbi="{tool}_post/{tumor}/{seqtype}/output.tabix.vcf.gz.tbi",
    message:
        "--- bgzip+tabix index {wildcards.tool} VCF for {wildcards.tumor} ({wildcards.seqtype})"
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("mut_vcf_index", 1)
    resources:
        mem_mb=get_mem_mb("mut_vcf_index", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_vcf_index.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_vcf_index.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        # `clairs_postprocess_prepare` appends INDEL records after SNV
        # records without re-sorting, so we sort body lines by chrom/pos
        # before bgzipping. deepsomatic_postprocess_prepare's output is
        # already sorted but re-sorting it is idempotent.
        """
        ( zcat {input.vcf} > {output.vcf}.unsorted
          ( grep '^#' {output.vcf}.unsorted
            grep -v '^#' {output.vcf}.unsorted | sort -S $(( {resources.mem_mb} / 2 < 8192 ? {resources.mem_mb} / 2 : 8192 ))M --parallel={threads} -k1,1 -k2,2n
          ) | bgzip -c > {output.vcf}
          tabix -p vcf {output.vcf}
          rm {output.vcf}.unsorted
        ) &> {log}
        """


# ====================================================================
# PREP: split haplotyped.bed into SNV / INDEL filtered BED (14-column,
# no header — exactly the input format expected by coordconv (snv) and
# bed2vcf.py (indel)).
# ====================================================================

rule prep_mut:
    input:
        haplotyped=lambda wc: "{}_post/{}/{}/{}.haplotyped.bed".format(wc.tool, wc.tumor, wc.seqtype, wc.tumor),
    output:
        prep_bed="annotate_{mode}/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.{mode}.bed",
    message:
        "--- Preparing {wildcards.mode} BED for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    params:
        sample="{tumor}",
        tool="{tool}",
        mode="{mode}",
        work_dir="annotate_{mode}/{tumor}/{tool}/{seqtype}/workspace",
    wildcard_constraints:
        mode="snv|indel",
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("prep_mut", 1)
    resources:
        mem_mb=get_mem_mb("prep_mut", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_{mode}_prep.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_{mode}_prep.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        /bin/bash {ANNOT_DIR}/prep_mut.sh \
            "{input.haplotyped}" \
            "{params.work_dir}" \
            "{params.sample}" \
            "{params.tool}" \
            "{params.mode}" &> {log}
        """


# ====================================================================
# SNV: coordconv liftover (GRCh38 / CHM13). Mirrors snv/annotate_snv.sh
# lines 37-45.
# ====================================================================

rule coordconv_snv_grch38:
    input:
        bed="annotate_snv/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.snv.bed",
        chain=lambda wc: as_input(chain_file(wc.tumor, "GRCh38")),
    output:
        "annotate_snv/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.snv.coordconv_GRCh38.bed"
    message:
        "--- coordconv (GRCh38) SNV for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    params:
        chain=lambda wc: chain_file(wc.tumor, "GRCh38"),
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("coordconv_mut", 1)
    resources:
        mem_mb=get_mem_mb("coordconv_mut", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_snv_coordconv_GRCh38.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_snv_coordconv_GRCh38.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        coordconv -b {input.bed} -c {params.chain} > {output} 2> {log}
        """


rule coordconv_snv_chm13:
    input:
        bed="annotate_snv/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.snv.bed",
        chain=lambda wc: as_input(chain_file(wc.tumor, "chm13")),
    output:
        "annotate_snv/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.snv.coordconv_chm13.bed"
    message:
        "--- coordconv (chm13) SNV for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    params:
        chain=lambda wc: chain_file(wc.tumor, "chm13"),
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("coordconv_mut", 1)
    resources:
        mem_mb=get_mem_mb("coordconv_mut", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_snv_coordconv_chm13.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_snv_coordconv_chm13.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        coordconv -b {input.bed} -c {params.chain} > {output} 2> {log}
        """


# ====================================================================
# INDEL: bed2vcf → samtools faidx (concat hap1+hap2) → transanno liftvcf
# Mirrors indel/annotate_indel.sh lines 40-89.
# ====================================================================

rule bed2vcf_indel:
    input:
        bed="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.bed",
        vcf=_per_tool_indel_vcf,
    output:
        "annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.vcf"
    message:
        "--- bed2vcf INDEL for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("bed2vcf_mut", 1)
    resources:
        mem_mb=get_mem_mb("bed2vcf_mut", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_indel_bed2vcf.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_indel_bed2vcf.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        python3 {ANNOT_DIR}/bed2vcf.py \
            -i {input.bed} \
            -v {input.vcf} \
            -o {output} &> {log}
        """


rule indel_hap_reference:
    """Concatenate hap1+hap2 fasta and index with faidx. Required by
    transanno liftvcf as the *source* reference (the assembly the VCF
    was called against).
    """
    input:
        hap1=lambda wc: samples.loc[wc.tumor, "assembly_hap1"],
        hap2=lambda wc: samples.loc[wc.tumor, "assembly_hap2"],
    output:
        fa="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/reference.fa",
        fai="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/reference.fa.fai",
    message:
        "--- assembling concat hap1+hap2 reference for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("indel_hap_reference", 1)
    resources:
        mem_mb=get_mem_mb("indel_hap_reference", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_indel_hap_reference.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_indel_hap_reference.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        cat {input.hap1} {input.hap2} > {output.fa} 2> {log}
        samtools faidx {output.fa} 2>> {log}
        """


rule liftvcf_indel_grch38:
    input:
        vcf="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.vcf",
        ref_fa="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/reference.fa",
        chain=lambda wc: as_input(chain_file(wc.tumor, "GRCh38")),
    output:
        vcf="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.liftvcf_GRCh38.vcf.gz",
        rej="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.liftvcf_GRCh38.reject.vcf.gz",
    message:
        "--- transanno liftvcf (GRCh38) INDEL for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    params:
        chain=lambda wc: chain_file(wc.tumor, "GRCh38"),
        query=_opt_path("grch38_fasta"),
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("liftvcf_mut", 1)
    resources:
        mem_mb=get_mem_mb("liftvcf_mut", 16000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_indel_liftvcf_GRCh38.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_indel_liftvcf_GRCh38.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        transanno liftvcf -m \
            --chain {params.chain} \
            -o {output.vcf} \
            --reference {input.ref_fa} \
            --query {params.query} \
            --vcf {input.vcf} \
            --fail {output.rej} &> {log}
        """


rule liftvcf_indel_chm13:
    input:
        vcf="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.vcf",
        ref_fa="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/reference.fa",
        chain=lambda wc: as_input(chain_file(wc.tumor, "chm13")),
    output:
        vcf="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.liftvcf_chm13.vcf.gz",
        rej="annotate_indel/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.indel.liftvcf_chm13.reject.vcf.gz",
    message:
        "--- transanno liftvcf (chm13) INDEL for {wildcards.tumor} {wildcards.tool} ({wildcards.seqtype})"
    params:
        chain=lambda wc: chain_file(wc.tumor, "chm13"),
        query=_opt_path("chm13_fasta"),
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("liftvcf_mut", 1)
    resources:
        mem_mb=get_mem_mb("liftvcf_mut", 16000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_indel_liftvcf_chm13.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_indel_liftvcf_chm13.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        transanno liftvcf -m \
            --chain {params.chain} \
            -o {output.vcf} \
            --reference {input.ref_fa} \
            --query {params.query} \
            --vcf {input.vcf} \
            --fail {output.rej} &> {log}
        """


# ====================================================================
# MAIN: add_lift_coords → gene → rmsk → size → misa → cen → segdup →
# other → check_unassigned → snv context (SNV only) → population → reversion →
# filter
#   -> {tumor}.{tool}.{mode}.annotated_main.txt
# then FINAL (annotate_mut_final, below): population mask, SNV cluster triage
#   -> annotated.txt
# ====================================================================

def min_kmer_ratio(seqtype):
    """config min_kmer_ratio for the reads a call was made from (hifi 0.8, ont 0.6)."""
    return {"hifi": 0.8, "ont": 0.6, **(config.get("min_kmer_ratio") or {})}[seqtype]


def _mutation_filter_args(wildcards):
    """config mutation_filter / min_kmer_ratio -> options of add_annotation_mut.py filter."""
    f = config.get("mutation_filter") or {}
    opts = {"min_vaf": "--min-vaf", "min_depth": "--min-depth",
            "min_support": "--min-support", "max_population_af": "--max-population-af"}
    args = [f"--min-kmer-ratio {min_kmer_ratio(wildcards.seqtype)}"]
    args += [f"{flag} {f[key]}" for key, flag in opts.items() if key in f]
    if "exclude_rmsk_class" in f:
        args.append(f"--exclude-rmsk-class {','.join(f['exclude_rmsk_class']) or ','}")
    if f.get("exclude_misassembly") is False:
        args.append("--keep-misassembly")
    if f.get("exclude_centromere") is True:
        args.append("--exclude-centromere")
    return " ".join(args)


rule annotate_mut_main:
    input:
        prep_bed="annotate_{mode}/{tumor}/{tool}/{seqtype}/workspace/{tumor}.{tool}.{mode}.bed",
        other_vcf=_mut_other_vcf,
        hap1=lambda wc: samples.loc[wc.tumor, "assembly_hap1"],
        hap2=lambda wc: samples.loc[wc.tumor, "assembly_hap2"],
        grch38_lift=lambda wc: _lift_input(wc, "GRCh38"),
        chm13_lift=lambda wc: _lift_input(wc, "chm13"),
        gff=lambda wc: as_input(liftoff_gff(wc.tumor)),
        # SNV context reads the chains directly for the strand of each lift.
        chains=lambda wc: (as_input(chain_file(wc.tumor, "GRCh38"), chain_file(wc.tumor, "chm13"))
                           if wc.mode == "snv" else []),
    output:
        "annotate_{mode}/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.{mode}.annotated_main.txt"
    message:
        "--- Annotating {wildcards.mode} ({wildcards.tool}) for {wildcards.tumor} ({wildcards.seqtype})"
    params:
        sample="{tumor}",
        tool="{tool}",
        mode="{mode}",
        output_dir="annotate_{mode}/{tumor}/{tool}/{seqtype}",
        work_dir="annotate_{mode}/{tumor}/{tool}/{seqtype}/workspace",
        other_vcf=lambda wc: _mut_other_vcf_path(wc) or "",
        gff_file=lambda wc: liftoff_gff(wc.tumor),
        cgc=_opt_path("cancer_gene_census_tsv"),
        cmrg=_opt_path("cmrg_gene_tsv"),
        mane=_opt_path("mane_summary"),
        rmsk=_opt_path("repeat_masker_bed"),
        censat=_opt_path("censat_bed"),
        segdup=_opt_path("segdup_bed"),
        misa1=_opt_path("misassembly_hap1_bed"),
        misa2=_opt_path("misassembly_hap2_bed"),
        population=_opt_path("population_vcf"),
        # filter_pass thresholds (config mutation_filter) as `filter` options
        filter_args=_mutation_filter_args,
        grch38_lift=lambda wc: _lift_param(wc, "GRCh38"),
        chm13_lift=lambda wc: _lift_param(wc, "chm13"),
        grch38_fasta=_opt_path("grch38_fasta"),
        chm13_fasta=_opt_path("chm13_fasta"),
        grch38_chain=lambda wc: chain_file(wc.tumor, "GRCh38"),
        chm13_chain=lambda wc: chain_file(wc.tumor, "chm13"),
    wildcard_constraints:
        mode="snv|indel",
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    threads:
        get_threads("annotate_mut", 1)
    resources:
        mem_mb=get_mem_mb("annotate_mut", 16000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_{mode}.log"
    benchmark:
        "benchmarks/annotate_mut/{tumor}_{tool}_{seqtype}_{mode}.tsv"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        /bin/bash {ANNOT_DIR}/annotate_mut.sh \
            "{params.sample}" \
            "{params.tool}" \
            "{params.mode}" \
            "{input.prep_bed}" \
            "{params.other_vcf}" \
            "{input.hap1}" \
            "{input.hap2}" \
            "{params.output_dir}" \
            "{params.work_dir}" \
            "{ANNOT_DIR}" \
            "{params.gff_file}" \
            "{params.cgc}" \
            "{params.cmrg}" \
            "{params.mane}" \
            "{params.rmsk}" \
            "{params.censat}" \
            "{params.segdup}" \
            "{params.misa1}" \
            "{params.misa2}" \
            "{params.population}" \
            "{params.grch38_lift}" \
            "{params.chm13_lift}" \
            "{params.grch38_fasta}" \
            "{params.chm13_fasta}" \
            "{params.grch38_chain}" \
            "{params.chm13_chain}" \
            "{params.filter_args}" &> {log}
        """


# ====================================================================
# SNV CLUSTER TRIAGE (SNV, HiFi; per tumor, per tool)
# ====================================================================
#
# A cluster of somatic SNVs inside a centromere / satellite array is usually
# not one: reads forced through an SV breakpoint pile up mismatches over the
# stretch they should not cover. Each cluster is decided on a local assembly of
# the tumor HiFi reads over it:
#
#   cluster_triage_find      filter_pass calls in the censat annotation ->
#                            clusters (find_snv_clusters.py)
#   cluster_triage_assemble  hifiasm on the reads of each locus, every path
#                            placed on the contig with mm2-ivh
#                            (local_assembly_paths.py; cluster_triage image)
#   cluster_triage_judge     one verdict per cluster (judge_cluster_sv.py):
#                            1_SV_NEAR / 2_NO_SV_NO_SNV / 0_UNCOVERED -> filter,
#                            3_NO_SV_SNV -> real-mutation candidate
#   annotate_mut_final       cluster_id / cluster_triage columns; filter_pass
#                            False in clusters judged 1_ / 2_ / 0_
#
# Runs when run_cluster_triage (default true) and censat_bed are set, for SNV
# on HiFi. Otherwise annotate_mut_final adds the two columns as `-` and leaves
# filter_pass as it is, so the table layout is the same either way.

TRIAGE_DIR = os.path.join(SCRIPTS_DIR, "cluster_triage")
TRIAGE_WS = "annotate_snv/{tumor}/{tool}/hifi/cluster_triage"


def run_cluster_triage(wildcards):
    return (wildcards.mode == "snv" and wildcards.seqtype == "hifi"
            and bool(config.get("run_cluster_triage", True))
            and bool(config.get("censat_bed", "") or ""))


def _triage_param(key, default):
    return (config.get("cluster_triage") or {}).get(key, default)


rule cluster_triage_find:
    input:
        "annotate_snv/{tumor}/{tool}/hifi/{tumor}.{tool}.snv.annotated_main.txt"
    output:
        clusters=TRIAGE_WS + "/{tumor}.clusters.tsv",
        snv=TRIAGE_WS + "/{tumor}.cluster_snv.tsv",
    params:
        prefix=TRIAGE_WS + "/{tumor}",
        max_gap=_triage_param("max_gap", 1000),
        min_snv=_triage_param("min_snv", 3),
        min_density=_triage_param("min_density", 1.0),
    wildcard_constraints:
        tool="clairs|deepsomatic",
    resources:
        mem_mb=get_mem_mb("cluster_triage_find", 8000)
    log:
        "logs/cluster_triage/{tumor}_{tool}_find.log"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        python3 {TRIAGE_DIR}/find_snv_clusters.py {input} {params.prefix} \
            --max-gap {params.max_gap} --min-snv {params.min_snv} \
            --min-density {params.min_density} &> {log}
        """


rule cluster_triage_assemble:
    input:
        clusters=TRIAGE_WS + "/{tumor}.clusters.tsv",
        bam=lambda wc: "bam_refiner/{}/hifi/{}_bam_refined.sorted.bam".format(wc.tumor, wc.tumor),
        bai=lambda wc: "bam_refiner/{}/hifi/{}_bam_refined.sorted.bam.bai".format(wc.tumor, wc.tumor),
        hap1=lambda wc: samples.loc[wc.tumor, "assembly_hap1"],
        hap2=lambda wc: samples.loc[wc.tumor, "assembly_hap2"],
    output:
        paths=TRIAGE_WS + "/{tumor}.paths.tsv",
        events=TRIAGE_WS + "/{tumor}.events.tsv",
    params:
        # per-cluster local assemblies and placements (the judge reads the PAFs)
        outdir=TRIAGE_WS + "/{tumor}",
        # extracted contigs + hifiasm scratch; tens of GB, removed afterwards
        workdir=TRIAGE_WS + "/{tumor}_work",
        pad=_triage_param("pad", 50000),
        min_indel=_triage_param("min_indel", 100),
        top=_triage_param("top", 2),
    wildcard_constraints:
        tool="clairs|deepsomatic",
    threads:
        get_threads("cluster_triage_assemble", 8)
    resources:
        mem_mb=get_mem_mb("cluster_triage_assemble", 32000)
    log:
        "logs/cluster_triage/{tumor}_{tool}_assemble.log"
    benchmark:
        "benchmarks/cluster_triage/{tumor}_{tool}_assemble.tsv"
    singularity:
        config.get("singularity_images", {}).get("cluster_triage", "")
    shell:
        """
        mkdir -p {params.workdir}
        samtools faidx --fai-idx {params.workdir}/hap1.fa.fai {input.hap1}
        samtools faidx --fai-idx {params.workdir}/hap2.fa.fai {input.hap2}
        python3 {TRIAGE_DIR}/local_assembly_paths.py {input.clusters} \
            --tumour-bam {input.bam} \
            --reference {input.hap1} --reference-fai {params.workdir}/hap1.fa.fai \
            --reference2 {input.hap2} --reference2-fai {params.workdir}/hap2.fa.fai \
            --outdir {params.outdir} --workdir {params.workdir} \
            --events-out {output.events} \
            --pad {params.pad} --min-indel {params.min_indel} \
            --top {params.top} --top-per-allele --threads {threads} \
            > {output.paths} 2> {log}
        rm -rf {params.workdir}
        find {params.outdir} -name reads.fa -delete
        """


rule cluster_triage_judge:
    input:
        clusters=TRIAGE_WS + "/{tumor}.clusters.tsv",
        snv=TRIAGE_WS + "/{tumor}.cluster_snv.tsv",
        paths=TRIAGE_WS + "/{tumor}.paths.tsv",
    output:
        TRIAGE_WS + "/{tumor}.triage.tsv"
    params:
        dir=TRIAGE_WS,
        max_dist=_triage_param("max_dist", 2000),
        min_size=_triage_param("min_size", 100),
        min_mapq=_triage_param("min_mapq", 60),
    wildcard_constraints:
        tool="clairs|deepsomatic",
    resources:
        mem_mb=get_mem_mb("cluster_triage_judge", 8000)
    log:
        "logs/cluster_triage/{tumor}_{tool}_judge.log"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        python3 {TRIAGE_DIR}/judge_cluster_sv.py \
            --paths-dir {params.dir} --clusters {params.dir} --out {params.dir} \
            --samples {wildcards.tumor} --max-dist {params.max_dist} \
            --min-size {params.min_size} --min-mapq {params.min_mapq} &> {log}
        """


def _triage_inputs(wildcards):
    if not run_cluster_triage(wildcards):
        return {}
    ws = TRIAGE_WS.format(tumor=wildcards.tumor, tool=wildcards.tool)
    return {"snv": f"{ws}/{wildcards.tumor}.cluster_snv.tsv",
            "triage": f"{ws}/{wildcards.tumor}.triage.tsv"}


# ====================================================================
# POPULATION MASK (per tumor, per tool, per seqtype; SNV + INDEL)
# ====================================================================
#
# Where the normal has lost a haplotype (e.g. a V(D)J rearrangement in a T-cell
# clone), germline differences are called as somatic in a run, which shows up
# as SNVs matching common population variants packed together. Windows of
# population_mask.min_snv consecutive SNVs with max population_AF >= min_af
# within max_span bp are masked (population_mask.py build, from the SNV
# table); annotate_mut_final then sets filter_pass False for every SNV and
# INDEL inside (population_mask column, just before the cluster columns).

def _population_mask_param(key, default):
    return (config.get("population_mask") or {}).get(key, default)


rule population_mask:
    input:
        "annotate_snv/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.snv.annotated_main.txt"
    output:
        "annotate_snv/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.population_mask.bed"
    params:
        min_af=_population_mask_param("min_af", 0.01),
        min_snv=_population_mask_param("min_snv", 10),
        max_span=_population_mask_param("max_span", 1000000),
    wildcard_constraints:
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    resources:
        mem_mb=get_mem_mb("population_mask", 4000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_population_mask.log"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        python3 {ANNOT_DIR}/population_mask.py build -i {input} -o {output} \
            --min-af {params.min_af} --min-snv {params.min_snv} \
            --max-span {params.max_span} &> {log}
        """


rule annotate_mut_final:
    input:
        unpack(_triage_inputs),
        main="annotate_{mode}/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.{mode}.annotated_main.txt",
        mask="annotate_snv/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.population_mask.bed",
    output:
        "annotate_{mode}/{tumor}/{tool}/{seqtype}/{tumor}.{tool}.{mode}.annotated.txt"
    params:
        masked=lambda wc, output: output[0] + ".masked.tmp",
        triage=lambda wc, input: ("--cluster-snv {} --triage {}".format(input.snv, input.triage)
                                  if run_cluster_triage(wc) else ""),
    wildcard_constraints:
        mode="snv|indel",
        tool="clairs|deepsomatic",
        seqtype="hifi|ont",
    # Without an explicit request Snakemake asks for ~1 GB (from the input
    # size), and the job was killed at 1.8 GB vmem (MDS-D17-001, 2026-11-15).
    resources:
        mem_mb=get_mem_mb("annotate_mut_final", 8000)
    log:
        "logs/annotate_mut/{tumor}_{tool}_{seqtype}_{mode}_final.log"
    singularity:
        config.get("singularity_images", {}).get("annotation", "")
    shell:
        """
        python3 {ANNOT_DIR}/population_mask.py apply -i {input.main} -b {input.mask} \
            -o {params.masked} &> {log}
        python3 {TRIAGE_DIR}/apply_cluster_triage.py -i {params.masked} -o {output} \
            {params.triage} &>> {log}
        rm -f {params.masked}
        """
