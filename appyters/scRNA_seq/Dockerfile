# syntax=docker/dockerfile:1
ARG UBUNTU_VERSION=26.04
ARG UV_PYTHON_VERSION=3.13
ARG R_VERSION=4.6

FROM ghcr.io/astral-sh/uv:latest AS uv

# R from rocker; record the system packages its binaries link against
FROM rocker/r-ver:${R_VERSION} AS r
RUN find /usr/local/lib/R -type f \( -name '*.so*' -o -perm -u+x \) -print0 \
      | xargs -0 ldd 2>/dev/null | awk '$2 == "=>" && $3 ~ /^\// { print $3 }' | sort -u \
      | xargs -r readlink -f | xargs -r -n1 sh -c 'dpkg -S "$1" || dpkg -S "${1#/usr}"' _ 2>/dev/null | cut -d: -f1 | sort -u \
      > /runtime-deps.txt

# requirements.txt without the appyter library, which is installed last (see below): this stays identical
#  across appyter library updates so they don't reinstall every other dependency
FROM ubuntu:${UBUNTU_VERSION} AS requirements
COPY requirements.txt /
RUN { grep -v '^appyter' /requirements.txt || true; } > /base-requirements.txt

FROM ubuntu:${UBUNTU_VERSION} AS base
ARG DEBIAN_FRONTEND=noninteractive
ENV LANG=C.UTF-8 \
    LC_ALL=C.UTF-8 \
    TZ=Etc/UTC

# Minimal system dependencies; add your own here
RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
      ca-certificates \
      tini \
      curl \
      git \
      nginx \
      fuse3 \
      libfuse2t64 \
      # runtime libraries for the headless chrome kaleido uses to export plotly figures
      libnss3 \
      libnspr4 \
      libatk1.0-0t64 \
      libatk-bridge2.0-0t64 \
      libatspi2.0-0t64 \
      libcups2t64 \
      libxcomposite1 \
      libxdamage1 \
      libxext6 \
      libxfixes3 \
      libxrandr2 \
      libx11-6 \
      libxcb1 \
      libxkbcommon0 \
      libgbm1 \
      libpango-1.0-0 \
      libcairo2 \
      libasound2t64 \
      libglib2.0-0t64 \
      fonts-liberation \
      cmake \
      libcurl4-gnutls-dev \
      libfontconfig1-dev \
      libfreetype6-dev \
      libfribidi-dev \
      libgit2-dev \
      libharfbuzz-dev \
      libhdf5-dev \
      libjpeg-dev \
      libpng-dev \
      libssl-dev \
      libtiff-dev \
      libxml2-dev \
    ; \
    rm -rf /var/lib/apt/lists/*; \
    # ubuntu images ship an unprivileged `ubuntu` user since 23.04; create it on older releases
    id ubuntu >/dev/null 2>&1 || useradd --create-home --uid 1000 --shell /bin/bash ubuntu; \
    groupadd -f fuse; usermod -aG fuse ubuntu; \
    mkdir -p /var/lib/nginx /var/log/nginx; chmod -R og+rwx /var/lib/nginx /var/log/nginx

# R (copied from rocker/r-ver, which must be built on the same Ubuntu release)
#  compilers are included so packages without prebuilt binaries can be installed from source
ARG R_VERSION
COPY --from=r /etc/os-release /tmp/r-os-release
COPY --from=r /runtime-deps.txt /tmp/r-runtime-deps.txt
COPY --from=r /usr/local/lib/R/ /usr/local/lib/R/
COPY --from=r /usr/local/bin/R /usr/local/bin/Rscript /usr/local/bin/
RUN set -eux; \
    r_ubuntu="$(. /tmp/r-os-release && echo "${VERSION_ID}")"; \
    base_ubuntu="$(. /etc/os-release && echo "${VERSION_ID}")"; \
    if [ "${r_ubuntu}" != "${base_ubuntu}" ]; then \
      echo "rocker/r-ver:${R_VERSION} is built on Ubuntu ${r_ubuntu}, use UBUNTU_VERSION=${r_ubuntu}" >&2; \
      exit 1; \
    fi; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
      $(cat /tmp/r-runtime-deps.txt) \
      g++ gfortran make \
      libblas-dev liblapack-dev \
      zlib1g-dev libbz2-dev liblzma-dev libdeflate-dev libcurl4-openssl-dev libssl-dev libxml2-dev \
      libpng-dev libjpeg-dev libtiff-dev libfontconfig1-dev libfreetype-dev libharfbuzz-dev libfribidi-dev libglpk-dev \
      libuv1-dev libmagick++-dev \
    ; \
    rm -rf /var/lib/apt/lists/* /tmp/r-os-release /tmp/r-runtime-deps.txt; \
    chown -R ubuntu:ubuntu /usr/local/lib/R/site-library; \
    Rscript -e 'stopifnot(capabilities("libcurl"))'

# Python (managed by uv, in a venv owned by the unprivileged user)
ARG UV_PYTHON_VERSION
COPY --from=uv /uv /uvx /usr/local/bin/
ENV UV_PYTHON_INSTALL_DIR=/opt/uv/python \
    UV_PYTHON_PREFERENCE=only-managed \
    UV_LINK_MODE=copy \
    UV_COMPILE_BYTECODE=1 \
    VIRTUAL_ENV=/home/ubuntu/.venv \
    PATH=/home/ubuntu/.venv/bin:$PATH
RUN set -eux; \
    uv venv --no-cache --python "${UV_PYTHON_VERSION}" "${VIRTUAL_ENV}"; \
    chown -R ubuntu:ubuntu "${VIRTUAL_ENV}"

# Run everything from here on as the unprivileged `ubuntu` user (uid 1000)
USER ubuntu
WORKDIR /home/ubuntu/app

# Python dependencies
COPY --from=requirements --chown=ubuntu:ubuntu /base-requirements.txt ./
# Multicore-TSNE declares a cmake_minimum_required that cmake 4 no longer supports
RUN CMAKE_POLICY_VERSION_MINIMUM=3.5 uv pip install --no-cache -r base-requirements.txt && rm base-requirements.txt
# kaleido>=1 drives a headless chrome to export plotly figures, the distro chromium is a snap
RUN kaleido_get_chrome

# R dependencies
COPY --chown=ubuntu:ubuntu setup.R ./
RUN Rscript setup.R && rm setup.R

# The appyter library, installed last so that updating it only rebuilds from here
COPY --chown=ubuntu:ubuntu requirements.txt ./
RUN CMAKE_POLICY_VERSION_MINIMUM=3.5 uv pip install --no-cache -r requirements.txt && rm requirements.txt

COPY --chown=ubuntu:ubuntu . .

# Appyter runtime
ENV APPYTER_PREFIX="/" \
    APPYTER_HOST="0.0.0.0" \
    APPYTER_PORT="5000" \
    APPYTER_DEBUG="false" \
    APPYTER_IPYNB="Single_cell_RNA_seq_Analysis_Pipeline.ipynb" \
    APPYTER_PROFILE="biojupies" \
    PYTHONPATH="/home/ubuntu/app"
RUN mkdir -p data
EXPOSE 5000
VOLUME /home/ubuntu/app/data

ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["appyter", "flask-app"]
