FROM mambaorg/micromamba:2.10.0-debian13-slim

USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends g++ make \
    && rm -rf /var/lib/apt/lists/*
USER $MAMBA_USER

COPY --chown=$MAMBA_USER:$MAMBA_USER conda-lock.yml /tmp/conda-lock.yml
RUN micromamba install -y -n base -f /tmp/conda-lock.yml \
    && micromamba clean -a -y

COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/ARTEMIS
WORKDIR /opt/ARTEMIS
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN pip install --no-deps -e .

ENV MPLCONFIGDIR=/tmp/matplotlib
WORKDIR /data
