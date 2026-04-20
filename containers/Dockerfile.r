# wgcnax/r:0.1
# R 4.3.x + Bioconductor 3.18 stack for WGCNA pipeline
# Pinned by digest; rebuilt only when environment-r.R changes.

FROM bioconductor/bioconductor_docker:RELEASE_3_18@sha256:bf9e3c5c87f4a58af1b39cb6c36f5b1fe8c6cdbf0c0c3d5e1df6db2ef88e9dbc

LABEL maintainer="wgcnax" \
      version="0.1" \
      description="R 4.3 + Bioconductor 3.18 WGCNA stack"

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    libxml2-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libpng-dev \
    libjpeg-dev \
    zlib1g-dev \
    gfortran \
    liblapack-dev \
    libblas-dev \
    && rm -rf /var/lib/apt/lists/*

# Install R packages from pinned versions
COPY environment-r.R /tmp/environment-r.R
RUN Rscript /tmp/environment-r.R && rm /tmp/environment-r.R

# Set working directory
WORKDIR /data

# Validate installation
RUN Rscript -e " \
  pkgs <- c('WGCNA', 'DESeq2', 'tximport', 'clusterProfiler', 'org.Hs.eg.db'); \
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]; \
  if (length(missing)) stop(paste('Missing packages:', paste(missing, collapse=', '))); \
  cat('All required packages available\n') \
"
