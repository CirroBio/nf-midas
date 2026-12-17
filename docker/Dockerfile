FROM mambaorg/micromamba:2.3.2-debian12-slim

# hs-blastn and bowtie2 crash or fail when their binaries are copied out of the conda
# environment they were linked against, so everything is installed as one environment.
# /opt/conda rather than /root: Apptainer runs as a non-root user that cannot read /root.
USER root
RUN micromamba install -y -n base \
        --override-channels --channel-priority flexible \
        -c conda-forge -c bioconda -c zhaoc1 \
        midasv3=1.0.1 \
        hs-blastn=0.0.5 \
        bowtie2=2.5.4 \
        samtools=1.20 \
        pysam=0.22.1 \
        numpy=1.26.4 \
        pandas=2.2.2 \
        biopython=1.83 \
        wget \
        procps-ng && \
    micromamba clean -afy

# The CD-HIT scripts and the marker gene HMMs needed to build a database are in the MIDAS
# repository but not in its conda package.
ARG MIDAS_COMMIT=8e321ed
RUN mkdir -p /opt/midas /tmp/midas && \
    /opt/conda/bin/wget -q -O /tmp/midas.tar.gz https://github.com/pollardlab/MIDAS/archive/${MIDAS_COMMIT}.tar.gz && \
    tar -xzf /tmp/midas.tar.gz -C /tmp/midas --strip-components=1 && \
    cp -r /tmp/midas/bin /tmp/midas/tests/mags/markers_models /tmp/midas/LICENSE /opt/midas/ && \
    chmod -R a+rX /opt/midas && \
    rm -rf /tmp/midas /tmp/midas.tar.gz

# MIDAS never closes its worker pools, so now and then Python deadlocks on exit: the step has
# written its results but never ends.
RUN utils=$(echo /opt/conda/lib/python3*/site-packages/midas/common/utils.py) && \
    sed -i \
        -e 's/^    p = PoolClass(num_procs)$/    with PoolClass(num_procs) as p:/' \
        -e 's/^    return p.map(func, items, chunksize=1)$/        results = p.map(func, items, chunksize=1)\n        p.close()\n        p.join()\n    return results/' \
        "$utils" && \
    grep -A4 'with PoolClass(num_procs) as p:' "$utils" | grep -q 'p.join()'

ENV PATH=/opt/conda/bin:$PATH
ENTRYPOINT []
CMD ["/bin/bash"]
