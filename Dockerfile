# syntax=docker/dockerfile:1.7
#
# Computing environment for "Unbiased Molecular Clock Dating with Fossil Calibrations".
#
# The image holds the tools, not the data: CalibratedCPP built at a fixed commit (BEAST, LPhy
# and LPhyBEAST, the benchmark and validation test classes), BEAST 2.7.7 with TreeStat2, Python
# with the packages in scripts/requirements.txt, and fonts. Mount this repository at /work when
# running it; see README.md.
#
#   docker build -t calibratedcpp-repro .
#   docker run --rm -v "$PWD":/work calibratedcpp-repro ./reproduce.sh figures
#
# CalibratedCPP is fetched from GitHub at CALIBRATEDCPP_REF. To build from a local copy instead
# (a checkout, or the source archive from Zenodo, unpacked), override the `calibratedcpp` stage:
#
#   docker build --build-context calibratedcpp=/path/to/CalibratedCPP -t calibratedcpp-repro .
#
# For a Linux x86_64 cluster, build for that platform (the JavaFX and BEAST jars are
# platform-specific) and convert to Apptainer; see README.md:
#
#   docker buildx build --platform linux/amd64 -t calibratedcpp-repro:amd64 --load .

ARG CALIBRATEDCPP_REPO=https://github.com/BEAST2-Dev/CalibratedCPP.git
# release v0.0.1, https://doi.org/10.5281/zenodo.25385347
ARG CALIBRATEDCPP_REF=93ca540ad875d778d6e20b495957fcc8b3ead116

# ---------------------------------------------------------------- CalibratedCPP source
FROM scratch AS calibratedcpp
ARG CALIBRATEDCPP_REPO
ARG CALIBRATEDCPP_REF
ADD --keep-git-dir=true ${CALIBRATEDCPP_REPO}#${CALIBRATEDCPP_REF} /

# ---------------------------------------------------------------- build CalibratedCPP
FROM maven:3.9.16-eclipse-temurin-25 AS build
RUN apt-get update && apt-get install -y --no-install-recommends git && rm -rf /var/lib/apt/lists/*
COPY --from=calibratedcpp / /opt/CalibratedCPP
COPY scripts/cats/build_moddir_linux.sh /tmp/build_moddir_linux.sh
COPY docker/build_calibratedcpp.sh /tmp/build_calibratedcpp.sh
RUN --mount=type=cache,target=/root/.m2 bash /tmp/build_calibratedcpp.sh /opt/CalibratedCPP /opt/calibratedcpp

# ---------------------------------------------------------------- runtime
FROM eclipse-temurin:25-jdk-noble AS jdk
FROM python:3.14-slim-trixie

ARG BEAST27_VERSION=2.7.7
ARG TREESTAT2_VERSION=0.2.0

ENV LANG=C.UTF-8 \
    JAVA_HOME=/opt/java/openjdk \
    PATH=/opt/java/openjdk/bin:/opt/calibratedcpp/bin:$PATH \
    CALIBRATEDCPP_HOME=/opt/calibratedcpp \
    CALIBRATEDCPP_REPO=/opt/calibratedcpp/src \
    MODDIR=/opt/calibratedcpp/moddir \
    FEAST_JAR=/opt/calibratedcpp/beast-extra/feast-11.0.1.jar \
    BEAST27_HOME=/opt/beast2.7 \
    MPLCONFIGDIR=/tmp/matplotlib \
    XDG_CACHE_HOME=/tmp/.cache \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1

# System tools, fonts (TeX Gyre Heros stands in for Helvetica, see scripts/paper.mplstyle)
RUN apt-get update && apt-get install -y --no-install-recommends \
        bash ca-certificates curl procps bc git xz-utils gzip \
        fonts-texgyre fontconfig \
    && rm -rf /var/lib/apt/lists/* \
    && fc-cache -f

# Python packages, at the versions in scripts/requirements.txt
COPY scripts/requirements.txt /tmp/requirements.txt
RUN pip install -r /tmp/requirements.txt && rm /tmp/requirements.txt

# JDK 25 and the CalibratedCPP build
COPY --from=jdk /opt/java/openjdk /opt/java/openjdk
COPY --from=build /opt/calibratedcpp /opt/calibratedcpp
COPY docker/bin/ /opt/calibratedcpp/bin/

# BEAST 2.7.7 with TreeStat2 (and its CCD dependency): the tree statistics of the LPhy-vs-MCMC
# validation were computed with these (scripts/validation/lphy_vs_mcmc_validation/compute_tree_stats.sh).
# Packages go to /opt/beast2.7-packages; the applauncher wrapper points BEAST at that folder.
RUN set -eux; \
    case "$(uname -m)" in x86_64) a=x86 ;; aarch64) a=aarch64 ;; *) echo "unsupported arch"; exit 1 ;; esac; \
    curl -fsSL "https://github.com/CompEvol/beast2/releases/download/v${BEAST27_VERSION}/BEAST.v${BEAST27_VERSION}.Linux.${a}.tgz" \
        | tar -xz -C /opt; \
    mv /opt/beast "$BEAST27_HOME"; \
    mkdir -p /opt/beast2.7-packages; \
    "$BEAST27_HOME/bin/packagemanager" -dir /opt/beast2.7-packages -add TreeStat2 -version "${TREESTAT2_VERSION}"; \
    ls /opt/beast2.7-packages; \
    chmod -R a+rX /opt/beast2.7-packages

# Everything an unprivileged user (Apptainer, or docker run --user) needs to write goes to /tmp
# or the mounted repository; the image itself is read-only at run time.
RUN mkdir -p /work && chmod 1777 /work /tmp \
    && python -c "import matplotlib.font_manager as f; print(f.findfont('TeX Gyre Heros'))" \
    && /opt/calibratedcpp/bin/calibratedcpp-info \
    && rm -rf /tmp/matplotlib /tmp/.cache /tmp/hsperfdata_root

WORKDIR /work
CMD ["./reproduce.sh", "help"]
