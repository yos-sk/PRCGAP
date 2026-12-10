#!/bin/bash
# Optional: download gnomAD v4.1 genomes (SNV/INDEL sites) and build a
# population VCF for --population-vcf. PRCGAP runs without it (population
# columns `-`, population filter skipped); any tabixed VCF with INFO AF, split
# to one ALT per record, can be passed instead.
#
# Usage: bash resource/scripts/download_gnomad.sh [OUTDIR] [CHR ... | concat]
#   OUTDIR   destination directory (default: resource/reference)
#   CHR      1..22, X, Y: process only these chromosomes and stop (to run them
#            as parallel jobs); then run once more with `concat` to join them.
#            Without CHR, all 24 are processed in turn and joined.
#
# Per chromosome: download gnomad.genomes.v4.1.sites.chr<CHR>.vcf.bgz, check its
# size against the server's, keep only INFO AF / AF_eas / AC / AN, split
# multi-allelic records and left-align on GRCh38 (bcftools norm -m -any), then
# delete the download. The INFO subset is the one gcat_database_scripts'
# light.py keeps.
#
# Writes OUTDIR/gnomad.genomes.v4.1.sites.light_norm.vcf.gz (+ .tbi):
#
#   python setup_workflow.py ... \
#     --population-vcf OUTDIR/gnomad.genomes.v4.1.sites.light_norm.vcf.gz
#
# Size and time: the downloads total 563 GB (chr1 alone 44 GB), but only one is
# on disk at a time; the result is about 12 GB. Measured on chr21 (7.8 GB):
# download 12 min (~11 MB/s), INFO subset + norm 7 min with 4 threads. Run
# serially that is about a day (download ~15 h, processing ~8 h); one job per
# chromosome in parallel, then `concat`, takes a few hours, as far as the
# network allows.
#
# Needs wget, curl and bcftools (with bgzip support) on PATH, and the GRCh38
# FASTA from download_reference.sh (GRCH38_FASTA, default
# OUTDIR/GRCh38.d1.vd1.fa).

set -o errexit
set -o nounset
set -o pipefail

REPO="$(cd "$(dirname "$(readlink -f "$0")")/../.." && pwd)"
OUTDIR="${1:-${REPO}/resource/reference}"
shift || true
GRCH38_FASTA="${GRCH38_FASTA:-${OUTDIR}/GRCh38.d1.vd1.fa}"
THREADS="${THREADS:-4}"

BASE_URL=https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/vcf/genomes
CHROMS=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y)
WORK="${OUTDIR}/gnomad_v4.1_work"
OUT="${OUTDIR}/gnomad.genomes.v4.1.sites.light_norm.vcf.gz"
mkdir -p "${WORK}"

one_chrom() {
    local chr=$1
    local name=gnomad.genomes.v4.1.sites.chr${chr}
    local done_vcf="${WORK}/${name}.light_norm.vcf.gz"
    if [ -s "${done_vcf}.tbi" ]; then
        echo "[gnomAD $(date "+%F %T")] chr${chr}: already done"
        return
    fi
    [ -s "${GRCH38_FASTA}" ] || { echo "GRCh38 FASTA not found: ${GRCH38_FASTA}" >&2; exit 1; }

    echo "[gnomAD $(date "+%F %T")] chr${chr}: downloading"
    wget -q -c --tries=20 -O "${WORK}/${name}.vcf.bgz" "${BASE_URL}/${name}.vcf.bgz"
    local expected actual
    expected=$(curl -sI "${BASE_URL}/${name}.vcf.bgz" | tr -d '\r' \
               | awk 'tolower($1)=="content-length:"{print $2}')
    actual=$(stat -c %s "${WORK}/${name}.vcf.bgz")
    if [ "${expected}" != "${actual}" ]; then
        echo "chr${chr}: size ${actual}, expected ${expected}; rerun to resume" >&2
        exit 1
    fi

    echo "[gnomAD $(date "+%F %T")] chr${chr}: INFO subset + norm"
    bcftools annotate -x '^INFO/AF,INFO/AF_eas,INFO/AC,INFO/AN' "${WORK}/${name}.vcf.bgz" -Ou \
        | bcftools norm -m -any -f "${GRCH38_FASTA}" --threads "${THREADS}" \
              -Oz -o "${done_vcf}.tmp"
    mv "${done_vcf}.tmp" "${done_vcf}"
    bcftools index -t "${done_vcf}"
    rm -f "${WORK}/${name}.vcf.bgz"
    echo "[gnomAD $(date "+%F %T")] chr${chr}: done"
}

concat_all() {
    local inputs=()
    for chr in "${CHROMS[@]}"; do
        local f="${WORK}/gnomad.genomes.v4.1.sites.chr${chr}.light_norm.vcf.gz"
        [ -s "${f}.tbi" ] || { echo "chr${chr} not built yet: ${f}" >&2; exit 1; }
        inputs+=("${f}")
    done
    echo "[gnomAD $(date "+%F %T")] concat -> ${OUT}"
    bcftools concat --threads "${THREADS}" -Oz -o "${OUT}.tmp" "${inputs[@]}"
    mv "${OUT}.tmp" "${OUT}"
    bcftools index -t -f "${OUT}"
    rm -rf "${WORK}"
    echo "[gnomAD $(date "+%F %T")] concat: done"
}

if [ $# -eq 0 ]; then
    for chr in "${CHROMS[@]}"; do one_chrom "${chr}"; done
    concat_all
elif [ "$1" = concat ]; then
    concat_all
else
    for chr in "$@"; do
        [[ " ${CHROMS[*]} " == *" ${chr#chr} "* ]] || { echo "unknown chromosome: ${chr}" >&2; exit 1; }
        one_chrom "${chr#chr}"
    done
fi

if [ -s "${OUT}.tbi" ]; then
    cat <<EOF

gnomAD v4.1 population VCF written to ${OUT}

Pass it to setup_workflow.py:

  python setup_workflow.py ... \\
    --population-vcf ${OUT}
EOF
fi
