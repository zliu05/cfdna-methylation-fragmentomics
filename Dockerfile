# Not built or tested in the authoring environment (no Docker daemon); CI builds it.
FROM rocker/r-ver:4.4.2
RUN apt-get update && apt-get install -y --no-install-recommends python3 python3-pip python3-venv libcurl4-openssl-dev \
    libssl-dev libxml2-dev libbz2-dev liblzma-dev zlib1g-dev && rm -rf /var/lib/apt/lists/*
RUN R -q -e 'install.packages(c("BiocManager","testthat")); BiocManager::install(c("DSS","bsseq"), ask=FALSE)'
WORKDIR /app
COPY . .
RUN python3 -m venv /venv && /venv/bin/pip install -e ".[dev]"
ENV PATH=/venv/bin:$PATH
CMD ["make", "all"]
