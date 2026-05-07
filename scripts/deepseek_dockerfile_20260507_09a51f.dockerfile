# Dockerfile for Perturb-seq Pipeline
FROM continuumio/miniconda3:latest

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential \
    wget \
    git \
    && rm -rf /var/lib/apt/lists/*

# Create conda environment
RUN conda create -n perturbseq python=3.10 -y

# Install Python packages
RUN /bin/bash -c "source activate perturbseq && \
    pip install scanpy anndata pandas numpy scipy matplotlib seaborn"

# Install Nextflow
RUN wget -qO- https://get.nextflow.io | bash
RUN mv nextflow /usr/local/bin/

# Install STAR
RUN conda install -c bioconda star -y

# Install FastQC
RUN apt-get install -y fastqc

# Set working directory
WORKDIR /workspace

# Copy pipeline files
COPY scripts/ /workspace/scripts/
COPY main.nf /workspace/

# Default command
CMD ["nextflow", "run", "main.nf", "-profile", "docker"]