FROM python:3.14-slim

LABEL org.opencontainers.image.title="protein-vus-phylo-3d-mapper"
LABEL org.opencontainers.image.description="Research-use-only phylogenetic, mmCIF 3D, and calibrated variant prioritization pipeline."

WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    mafft \
    iqtree \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt /app/requirements.txt
RUN pip install --no-cache-dir --upgrade pip && \
    pip install --no-cache-dir -r /app/requirements.txt

COPY config /app/config
COPY src /app/src
COPY tests /app/tests

ENTRYPOINT ["python", "-m", "src.cli"]
CMD ["--help"]
