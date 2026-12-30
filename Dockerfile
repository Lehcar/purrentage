# Every tool Purrentage needs, for Intel and ARM computers. Your DNA files are shared with it at run time, never built in.
#   docker compose build
#   docker compose run --rm purrentage scripts/run_all.sh
FROM mambaorg/micromamba:2.3.3-debian12-slim
USER root
RUN apt-get update && apt-get install -y --no-install-recommends gcc libc6-dev curl ca-certificates procps && rm -rf /var/lib/apt/lists/*
COPY environment.yml /tmp/environment.yml
# Debian's compiler is used instead of conda's
RUN sed '/c-compiler/d' /tmp/environment.yml > /tmp/env.yml && micromamba create -y -n cats -f /tmp/env.yml && micromamba clean -ay
ENV PATH=/opt/conda/envs/cats/bin:$PATH CC=/usr/bin/gcc PYTHONDONTWRITEBYTECODE=1
WORKDIR /app
COPY scripts scripts
COPY tests tests
COPY cats.example.json LICENSE README.md ./
ENTRYPOINT []
CMD ["scripts/run_all.sh"]
