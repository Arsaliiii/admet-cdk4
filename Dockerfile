FROM mambaorg/micromamba:1.5.10

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean --all --yes

ENV PYTHONDONTWRITEBYTECODE=1
WORKDIR /app
COPY --chown=$MAMBA_USER:$MAMBA_USER . /app

CMD ["python", "-m", "pytest", "-q", "-p", "no:cacheprovider"]