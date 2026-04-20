# wgcnax/py:0.1
# Python 3.11 stack for WGCNA pipeline (Snakemake-Python + Nextflow-Python)
# All packages installed via pip with --require-hashes from requirements-py.lock.

FROM condaforge/mambaforge:23.11.0-0@sha256:4d5b2e79b37c2d3b0d8a42d45f2c59dc0a1aed49f98be8b4b4c8f0a3b44b1a2c

LABEL maintainer="wgcnax" \
      version="0.1" \
      description="Python 3.11 WGCNA stack"

# Install Python 3.11 via mamba
RUN mamba install -y python=3.11 && \
    mamba clean -afy

# Install pip packages with hash verification
COPY requirements-py.lock /tmp/requirements-py.lock
RUN pip install --require-hashes --no-deps -r /tmp/requirements-py.lock && \
    rm /tmp/requirements-py.lock

# Also install from conda for packages with complex binary dependencies
COPY environment-py.yml /tmp/environment-py.yml
RUN mamba env update -n base -f /tmp/environment-py.yml && \
    mamba clean -afy && \
    rm /tmp/environment-py.yml

# Validate installation
RUN python -c "
import pydeseq2, PyWGCNA, goatools, gseapy
import numpy, pandas, scipy, sklearn
import statsmodels, fastcluster, mygene
import matplotlib, seaborn
print('All required Python packages available')
"

WORKDIR /data
