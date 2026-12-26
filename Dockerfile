# Build environment for Puma-EM, used by `make docker_run`.
FROM ubuntu:24.04

COPY installScripts/apt-packages.txt /tmp/apt-packages.txt
RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive xargs -a /tmp/apt-packages.txt \
    apt-get install --yes --no-install-recommends \
 && rm -rf /var/lib/apt/lists/*
