FROM ubuntu:20.04

LABEL maintainer="Yoshitaka Sakamoto"
LABEL description="SNV cluster triage for PRCGAP (local assembly per SNV cluster: hifiasm + mm2-ivh + samtools + pysam)"

ENV TZ=Asia/Tokyo
RUN ln -snf /usr/share/zoneinfo/$TZ /etc/localtime && echo $TZ > /etc/timezone

RUN apt-get update && apt-get install -y \
    build-essential \
    wget \
    git \
    ca-certificates \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    python3 \
    python3-pip \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt

# samtools (faidx of the assemblies into the workspace)
RUN wget https://github.com/samtools/samtools/releases/download/1.17/samtools-1.17.tar.bz2 && \
    tar jxf samtools-1.17.tar.bz2 && \
    cd samtools-1.17/htslib-1.17 && ./configure && make && make install && \
    cd .. && ./configure --without-curses && make && make install && \
    cd .. && rm -rf samtools-1.17*

# pysam (local_assembly_paths.py: read extraction, contig FASTA)
RUN pip3 install --no-cache-dir pysam

# hifiasm. The triage was validated with 0.19.6 (-l0 -f0); build another tag with
#   docker build --build-arg HIFIASM_VERSION=0.25.0 ...
ARG HIFIASM_VERSION=0.19.6
RUN wget https://github.com/chhylp123/hifiasm/archive/refs/tags/${HIFIASM_VERSION}.tar.gz && \
    tar xzf ${HIFIASM_VERSION}.tar.gz && \
    cd hifiasm-${HIFIASM_VERSION} && make && \
    cp hifiasm /usr/local/bin/ && \
    cd .. && rm -rf hifiasm-${HIFIASM_VERSION} ${HIFIASM_VERSION}.tar.gz

# mm2-ivh: minimap2 with interval hashing, which places paths through inverted
# duplications that plain minimap2 splits. Pinned to the commit the triage used.
ARG MM2_IVH_COMMIT=aca01729edc2afc2a8c0ff068c0497f42ad2db1b
RUN git clone https://github.com/ocxtal/mm2-ivh.git && \
    cd mm2-ivh && git checkout ${MM2_IVH_COMMIT} && make && \
    cp mm2-ivh /usr/local/bin/ && \
    cd .. && rm -rf mm2-ivh

CMD ["/bin/bash"]
