FROM ubuntu:24.04

# Install system dependencies including all scientific libraries
# (Ubuntu 24.04: Python 3.12; with the Python 3.10 of Ubuntu 22.04, pip
# silently installed meteor 2.0.21, the last release supporting it)
RUN apt-get update && apt-get install -y \
    python3 \
    python3-pip \
    python3-dev \
    bowtie2 \
    samtools \
    build-essential \
    libhdf5-dev \
    llvm \
    pkg-config \
    wget \
    curl \
    git \
    default-jre-headless \
    && rm -rf /var/lib/apt/lists/* \
    && apt-get clean

# freebayes: static binary of its latest release (no Ubuntu 24.04 package)
ARG FREEBAYES_VERSION=1.3.10
RUN curl -fsSL https://github.com/freebayes/freebayes/releases/download/v${FREEBAYES_VERSION}/freebayes-${FREEBAYES_VERSION}-linux-amd64-static.gz \
    | gunzip > /usr/local/bin/freebayes \
    && chmod +x /usr/local/bin/freebayes \
    && freebayes --version

# nextflow: single launcher script on a JVM (needed by `meteor workflow`)
ARG NEXTFLOW_VERSION=26.10.8
RUN wget -qO /usr/local/bin/nextflow "https://github.com/nextflow-io/nextflow/releases/download/v${NEXTFLOW_VERSION}/nextflow" \
    && chmod +x /usr/local/bin/nextflow \
    && nextflow -version >/dev/null 2>&1

# The release given by publish_meteor.yml, the latest one otherwise
# (the system Python is the only one of the image)
ARG METEOR_VERSION=
RUN pip3 install --no-cache-dir --break-system-packages "meteor${METEOR_VERSION:+==$METEOR_VERSION}" \
    && meteor --version

CMD ["/bin/bash"]
