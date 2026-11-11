#!/bin/bash
# SNV / INDEL annotation chain (per tumor, per tool ∈ {clairs, deepsomatic},
# per mode ∈ {snv, indel}).
#
# Runs inside the point_mutation_postprocess singularity container.
#
# Mirrors snv/annotate_snv.sh + indel/annotate_indel.sh from the
# reference scripts. Coordinate liftover is bundled in by the upstream
# coordconv (SNV) or transanno (INDEL) rules. The reference scripts'
# check_homozygous step is not run: a somatic mutation is essentially never
# homozygous, and records that look homozygous are LOH, so collapsing the two
# haplotypes into one label loses the haplotype assignment for no gain. The
# variant-comparison step (filter_diff_references against GRCh38/CHM13 normal
# call sets) is still deferred.
#
# Required positional args:
#   $1  SAMPLE       tumor sample name
#   $2  TOOL         clairs | deepsomatic
#   $3  MODE         snv | indel
#   $4  PREP_BED     14-col haplotyped.bed filtered to SNV or INDEL rows
#   $5  OTHER_VCF    other tool's vcf for the "other" cross-check step; empty to
#                    skip it and leave point_mutation_other blank
#   $6  HAP1_FA
#   $7  HAP2_FA
#   $8  OUTPUT_DIR
#   $9  WORK_DIR
#   $10 SCRIPT_DIR
#
# Optional positional args (pass "" to skip):
#   $11 LIFTOFF_GFF  tabix-indexed liftoff GFF (.gff.gz + .tbi)
#   $12 CGC_TSV
#   $13 CMRG_TSV
#   $14 MANE_SUMMARY  MANE summary TSV (MANE.GRCh38.vX.Y.summary.txt.gz)
#   $15 RMSK_BED
#   $16 CENSAT_BED
#   $17 SEGDUP_BED
#   $18 MISASSEMBLY_HAP1_BED
#   $19 MISASSEMBLY_HAP2_BED
#   $20 GNOMAD_VCF
#   $21 GRCH38_LIFT   coordconv output (SNV) or transanno VCF (INDEL)
#   $22 CHM13_LIFT    coordconv output (SNV) or transanno VCF (INDEL)
#   $23 TOMMO_VCF     ToMMo allele-frequency VCF (bgzip + tabix, one ALT per record)
#   $24 GRCH38_FASTA  SNV context on GRCh38 (needs $26 too)
#   $25 CHM13_FASTA   SNV context on CHM13 (needs $27 too)
#   $26 GRCH38_CHAIN  assembly -> GRCh38 chain (strand of the lifted SNV)
#   $27 CHM13_CHAIN   assembly -> CHM13 chain

set -xv
set -o errexit
set -o nounset
set -o pipefail

SAMPLE=$1
TOOL=$2
MODE=$3
PREP_BED=$4
OTHER_VCF=$5
HAP1_FA=$6
HAP2_FA=$7
OUTPUT_DIR=$8
WORK_DIR=$9
SCRIPT_DIR=${10}

LIFTOFF_GFF=${11:-}
CGC_TSV=${12:-}
CMRG_TSV=${13:-}
MANE_SUMMARY=${14:-}
RMSK_BED=${15:-}
CENSAT_BED=${16:-}
SEGDUP_BED=${17:-}
MISASSEMBLY_HAP1_BED=${18:-}
MISASSEMBLY_HAP2_BED=${19:-}
GNOMAD_VCF=${20:-}
GRCH38_LIFT=${21:-}
CHM13_LIFT=${22:-}
TOMMO_VCF=${23:-}
GRCH38_FASTA=${24:-}
CHM13_FASTA=${25:-}
GRCH38_CHAIN=${26:-}
CHM13_CHAIN=${27:-}

mkdir -p "${OUTPUT_DIR}" "${WORK_DIR}"

ADD="python3 ${SCRIPT_DIR}/add_annotation_mut.py"

PREFIX="${SAMPLE}.${TOOL}.${MODE}"

# 0. Add header + GRCh38/CHM13 lifted-coordinate columns. This is the
#    coordinate-annotation portion of compare_current_reference.py
#    (the GRCh38/CHM13 variant comparison part is deferred).
CUR="${WORK_DIR}/${PREFIX}.lifted.txt"
python3 "${SCRIPT_DIR}/add_lift_coords.py" \
    --mode "${MODE}" \
    -i "${PREP_BED}" \
    -o "${CUR}" \
    --grch38 "${GRCH38_LIFT}" \
    --chm13 "${CHM13_LIFT}"

# Append fixed-name column(s) filled with the not-evaluated placeholder, to keep
# the output schema invariant when an optional annotation step is skipped. The
# annotated table is parsed by fixed column position, so every optional column
# must always be present.
#
# The placeholder is `-`, the same one the annotation steps themselves emit for
# "looked, found nothing", and the one the SV table uses throughout. It is
# deliberately not `False`: a skipped step has not ruled anything out.
# `print $0, ...` leaves $0 untouched, so records on contigs whose names contain
# '#' (hifiasm HiC) are preserved verbatim.
append_empty_cols() {  # $1=in  $2=out  $3..=header names
    local in="$1" out="$2"; shift 2
    awk -v names="$*" 'BEGIN{FS=OFS="\t"; n=split(names, a, " ")}
        NR==1 { row=$0; for(i=1;i<=n;i++) row=row OFS a[i]; print row; next }
              { row=$0; for(i=1;i<=n;i++) row=row OFS "-"; print row }' "${in}" > "${out}"
}

# 1. gene
# The liftoff GFF alone is enough to name the gene and its transcripts; the
# cancer-gene-census, CMRG and MANE tables only refine that annotation, so each
# is passed only when configured. Without the MANE summary every protein-coding
# transcript over the site is reported instead of the selected one.
if [ -n "${LIFTOFF_GFF}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.gene.txt"
    ${ADD} gene -i "${CUR}" -o "${NEXT}" -g "${LIFTOFF_GFF}" \
        ${CGC_TSV:+-c "${CGC_TSV}"} \
        ${CMRG_TSV:+-m "${CMRG_TSV}"} \
        ${MANE_SUMMARY:+-t "${MANE_SUMMARY}"}
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.gene.txt"
    append_empty_cols "${CUR}" "${NEXT}" liftoff_gene liftoff_gene_info cgc cmrg
    CUR="${NEXT}"
fi

# 2. RepeatMasker
if [ -n "${RMSK_BED}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.rmsk.txt"
    ${ADD} rmsk -i "${CUR}" -o "${NEXT}" -b "${RMSK_BED}"
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.rmsk.txt"
    append_empty_cols "${CUR}" "${NEXT}" rmsk_class rmsk_type
    CUR="${NEXT}"
fi

# 3. Contig size
NEXT="${WORK_DIR}/${PREFIX}.size.txt"
${ADD} size -i "${CUR}" -o "${NEXT}" -f "${HAP1_FA}" -g "${HAP2_FA}"
CUR="${NEXT}"

# 4. misassembly (optional)
if [ -n "${MISASSEMBLY_HAP1_BED}" ] && [ -n "${MISASSEMBLY_HAP2_BED}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.misassembly.txt"
    ${ADD} misassembly -i "${CUR}" -o "${NEXT}" -b "${MISASSEMBLY_HAP1_BED}" -c "${MISASSEMBLY_HAP2_BED}"
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.misassembly.txt"
    append_empty_cols "${CUR}" "${NEXT}" misassembly
    CUR="${NEXT}"
fi

# 5. centromere
if [ -n "${CENSAT_BED}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.cen.txt"
    ${ADD} cen -i "${CUR}" -o "${NEXT}" -s "${CENSAT_BED}"
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.cen.txt"
    append_empty_cols "${CUR}" "${NEXT}" centromere
    CUR="${NEXT}"
fi

# 6. segdup
if [ -n "${SEGDUP_BED}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.segdup.txt"
    ${ADD} segdup -i "${CUR}" -o "${NEXT}" -s "${SEGDUP_BED}"
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.segdup.txt"
    append_empty_cols "${CUR}" "${NEXT}" segdup segdup_similarity
    CUR="${NEXT}"
fi

# 7. other (cross-check with the other tool's vcf; empty when only one caller
#    is selected, in which case the column is left blank)
if [ -n "${OTHER_VCF}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.other.txt"
    ${ADD} other -i "${CUR}" -o "${NEXT}" -j "${OTHER_VCF}"
    CUR="${NEXT}"
else
    NEXT="${WORK_DIR}/${PREFIX}.other.txt"
    append_empty_cols "${CUR}" "${NEXT}" point_mutation_other
    CUR="${NEXT}"
fi

# 8. check_unassigned: both haplotype contigs can carry the same variant, and
#    the two records lift to one reference position. Drop the unassigned copy
#    where a haplotype-assigned record already covers that position; keep both
#    when both are assigned. Run once per configured reference, and skipped
#    when neither is configured (with no lifted coordinates every row would
#    falsely match). This is the deduplication half of the reference scripts'
#    check_homozygous; the homozygous relabeling half is deliberately gone.
CHECK="python3 ${SCRIPT_DIR}/check_unassigned.py --mode ${MODE}"
if [ -n "${GRCH38_LIFT}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.checked_GRCh38.txt"
    ${CHECK} --reference GRCh38 -i "${CUR}" -o "${NEXT}"
    CUR="${NEXT}"
fi
if [ -n "${CHM13_LIFT}" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.checked.txt"
    ${CHECK} --reference chm13 -i "${CUR}" -o "${NEXT}"
    CUR="${NEXT}"
fi

# 9. Population allele frequency: gnomAD, then ToMMo. Each appends
#    <label>, <label>_AF, <label>_AC. Skipped (placeholder columns) when the VCF
#    is not configured or no GRCh38 chain was configured (the lookup uses
#    GRCh38_pos, which does not exist without liftover).
for POP in gnomad:gnomAD:"${GNOMAD_VCF}" tommo:ToMMo:"${TOMMO_VCF}"; do
    SUB=${POP%%:*}; REST=${POP#*:}; LABEL=${REST%%:*}; VCF=${REST#*:}
    NEXT="${WORK_DIR}/${PREFIX}.${SUB}.txt"
    if [ -n "${VCF}" ] && [ -n "${GRCH38_LIFT}" ]; then
        ${ADD} "${SUB}" -i "${CUR}" -o "${NEXT}" -k "${VCF}"
    else
        append_empty_cols "${CUR}" "${NEXT}" "${LABEL}" "${LABEL}_AF" "${LABEL}_AC"
    fi
    CUR="${NEXT}"
done

# 10. SNV context (SNV only): flanking bases on the assembly, and the strand,
#     alleles and flanking bases on GRCh38 / CHM13. The assembly FASTAs are
#     indexed into the workspace, since the input directory may not be
#     writable. A reference is evaluated only when both its FASTA and its chain
#     are configured; its columns are `-` otherwise.
if [ "${MODE}" = "snv" ]; then
    NEXT="${WORK_DIR}/${PREFIX}.context.txt"
    samtools faidx --fai-idx "${WORK_DIR}/hap1.fa.fai" "${HAP1_FA}"
    samtools faidx --fai-idx "${WORK_DIR}/hap2.fa.fai" "${HAP2_FA}"
    python3 "${SCRIPT_DIR}/add_snv_context.py" -i "${CUR}" -o "${NEXT}" \
        --hap1 "${HAP1_FA}" --hap1-fai "${WORK_DIR}/hap1.fa.fai" \
        --hap2 "${HAP2_FA}" --hap2-fai "${WORK_DIR}/hap2.fa.fai" \
        --grch38-fasta "${GRCH38_FASTA}" --grch38-chain "${GRCH38_CHAIN}" \
        --chm13-fasta "${CHM13_FASTA}" --chm13-chain "${CHM13_CHAIN}"
    CUR="${NEXT}"
fi

cp "${CUR}" "${OUTPUT_DIR}/${PREFIX}.annotated.txt"

echo "[annotate_mut] done: ${SAMPLE}/${TOOL}/${MODE}"
