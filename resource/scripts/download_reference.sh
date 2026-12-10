#!/bin/bash
# Download the reference files PRCGAP's in-workflow annotation steps need.
#
# Usage: bash resource/scripts/download_reference.sh [OUTDIR]
#   OUTDIR   destination directory (default: reference)
#
# Fetches:
#   chm13v2.0_maskedY_rCRS.fa                       --chm13-fasta        (always required)
#   GRCh38.d1.vd1.fa                                --grch38-fasta       (--run-liftoff / --run-chain-files)
#   Homo_sapiens.GRCh38.Ensembl.112.chr.format.gtf  --grch38-gtf         (--run-liftoff)
#   chm13v2.0_censat_v2.1.bed                       --chm13-censat       (--run-chain-files)
#   centromeres.txt.gz                              --grch38-centromeres (--run-chain-files)
#   GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed  --grch38-exclusions (--run-chain-files)
#
# Also builds resource/line1/{L1.3,l1_3end,l1_5end}.fa, which
# --run-line1 reads. Those are not references to fetch but they are the same kind
# of one-time prerequisite, and they are not tracked, so a fresh clone has to
# build them before the first run.
#
# Needs samtools (faidx), bgzip and tabix on PATH.
#
# The heavier annotation PRCGAP still expects from assembly_workflow (sedef
# segdups, cenSat, RepeatMasker, misassembly) is not covered here.
#
# Optional, not run here: the gnomAD v4.1 population VCF for --population-vcf
# can be built with download_gnomad.sh after this script (it needs the GRCh38
# FASTA). Its downloads total 563 GB and take about a day serially. Without
# --population-vcf the population columns are `-` and the population filter
# is skipped.

set -o errexit
set -o nounset
set -o pipefail

# Default relative to the repo, not the working directory, so the path holds
# wherever the script is called from.
REPO="$(cd "$(dirname "$(readlink -f "$0")")/../.." && pwd)"
OUTDIR="${1:-${REPO}/resource/reference}"
mkdir -p "${OUTDIR}"

# ---- CHM13v2.0 genome FASTA (copynumber, INDEL liftover, chain files) ----
wget -O "${OUTDIR}/chm13v2.0_maskedY_rCRS.fa.gz" \
  https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0_maskedY_rCRS.fa.gz
gunzip -f "${OUTDIR}/chm13v2.0_maskedY_rCRS.fa.gz"
samtools faidx "${OUTDIR}/chm13v2.0_maskedY_rCRS.fa"

# ---- GRCh38 genome FASTA (liftoff source, chain files, INDEL liftover) ----
wget --content-disposition -O "${OUTDIR}/GRCh38.d1.vd1.fa.tar.gz" \
  'https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834'
tar xvzf "${OUTDIR}/GRCh38.d1.vd1.fa.tar.gz" -C "${OUTDIR}"
rm -f "${OUTDIR}/GRCh38.d1.vd1.fa.tar.gz"
samtools faidx "${OUTDIR}/GRCh38.d1.vd1.fa"

# ---- CHM13 cenSat annotation BED (chain-file masking; copy-number plot) ----
wget -P "${OUTDIR}" \
  https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_censat_v2.1.bed
# bgzipped + tabixed: existing configs point at the .bed.gz.
bgzip -f "${OUTDIR}/chm13v2.0_censat_v2.1.bed"
tabix -f -p bed "${OUTDIR}/chm13v2.0_censat_v2.1.bed.gz"

# ---- GRCh38 centromeres (chain-file masking) ----
wget -P "${OUTDIR}" \
  https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/centromeres.txt.gz

# ---- GRCh38 GRC exclusion regions BED (chain-file masking) ----
wget -P "${OUTDIR}" \
  https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/references/GRCh38/GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed

# ---- GRCh38 Ensembl 112 GTF for liftoff, renamed to chr* contigs ----
# Liftoff matches contig names between the GTF and the reference FASTA, and the
# GDC GRCh38 FASTA uses chr*; Ensembl ships bare 1/2/.../X/Y/MT.
wget -P "${OUTDIR}" \
  https://ftp.ensembl.org/pub/release-112/gtf/homo_sapiens/Homo_sapiens.GRCh38.112.chr.gtf.gz
zgrep -v "#" "${OUTDIR}/Homo_sapiens.GRCh38.112.chr.gtf.gz" \
  | sed 's/^\([0-9]\|X\|Y\|MT\)/chr\1/' \
  | sed 's/^chrMT/chrM/' \
  > "${OUTDIR}/Homo_sapiens.GRCh38.Ensembl.112.chr.format.gtf"

# ---- MANE summary (SNV/INDEL gene annotation) ----
# Picks the representative transcript per gene for the gene annotation. Its
# Ensembl IDs are matched with their version, so the release has to move together
# with the Ensembl GTF above: v1.3 pairs with Ensembl 112.
wget -P "${OUTDIR}" \
  https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.3/MANE.GRCh38.v1.3.summary.txt.gz

# ---- LINE-1 subunit models for --run-line1 ----
# Written into resource/line1/, not OUTDIR: line1_hap.sh reads them
# from the repo, so there is nothing to pass to setup_workflow.py. Needs
# images/nanomonsv.sif for the RepeatMasker library.
LINE1_BUILD="$(dirname "$(readlink -f "$0")")/build_line1_resources.sh"
if [ -x "${LINE1_BUILD}" ] || [ -f "${LINE1_BUILD}" ]; then
    bash "${LINE1_BUILD}"
else
    echo "warning: ${LINE1_BUILD} not found; --run-line1 will fail" >&2
fi

cat <<EOF

References written to ${OUTDIR}

Pass them to setup_workflow.py, e.g.:

  python setup_workflow.py \\
    --samplesheet samples.tsv \\
    --chm13-fasta ${OUTDIR}/chm13v2.0_maskedY_rCRS.fa \\
    --grch38-fasta ${OUTDIR}/GRCh38.d1.vd1.fa \\
    --grch38-gtf ${OUTDIR}/Homo_sapiens.GRCh38.Ensembl.112.chr.format.gtf \\
    --chm13-censat ${OUTDIR}/chm13v2.0_censat_v2.1.bed.gz \\
    --grch38-centromeres ${OUTDIR}/centromeres.txt.gz \\
    --grch38-exclusions ${OUTDIR}/GCA_000001405.15_GRCh38_GRC_exclusions_T2Tv2.bed \\
    --mane-summary ${OUTDIR}/MANE.GRCh38.v1.3.summary.txt.gz \\
    --run-dna-brnn --run-chain-files --run-line1 --run-simple-repeat

The LINE-1 models are in resource/line1/ and need no flag.

Optional: to annotate SNV/INDEL with population allele frequencies, build a
gnomAD v4.1 VCF (563 GB of downloads, about a day serially; see the script's
header for running it per chromosome):

  bash resource/scripts/download_gnomad.sh ${OUTDIR}

and add --population-vcf ${OUTDIR}/gnomad.genomes.v4.1.sites.light_norm.vcf.gz
EOF
