# syntax=docker/dockerfile:1
ARG UBUNTU_VERSION=26.04
ARG UV_PYTHON_VERSION=3.13

FROM ghcr.io/astral-sh/uv:latest AS uv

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
    ; \
    rm -rf /var/lib/apt/lists/*; \
    # ubuntu images ship an unprivileged `ubuntu` user since 23.04; create it on older releases
    id ubuntu >/dev/null 2>&1 || useradd --create-home --uid 1000 --shell /bin/bash ubuntu; \
    groupadd -f fuse; usermod -aG fuse ubuntu; \
    mkdir -p /var/lib/nginx /var/log/nginx; chmod -R og+rwx /var/lib/nginx /var/log/nginx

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
RUN uv pip install --no-cache -r base-requirements.txt && rm base-requirements.txt
# upsetplot 0.9.0 (its latest release, unmaintained since 2023) is incompatible with pandas 3 and numpy>=2.5:
#  - it fills in missing matrix styles with chained inplace fillna calls, which pandas 3 (copy-on-write)
#    silently ignores, leaving NaN colors; rewrite them as assignments
#  - it positions count labels with 1-element arrays, which numpy no longer converts to scalars
RUN python - <<'PY'
import re, upsetplot.plotting as m
src = open(m.__file__).read()
fixed, n = re.subn(r'styles\["(\w+)"\]\.fillna\((.+?), inplace=True\)', r'styles["\1"] = styles["\1"].fillna(\2)', src)
assert n == 4 or 'inplace=True' not in src, f"unexpected upsetplot source ({n} replacements)"
fixed, n = re.subn(r'abs\(np\.diff\(ax\.get_([xy])lim\(\)\)\)(?!\[)', r'abs(np.diff(ax.get_\1lim()))[0]', fixed)
assert n in (0, 3), f"unexpected upsetplot source ({n} replacements)"
open(m.__file__, 'w').write(fixed)
PY

# The appyter library, installed last so that updating it only rebuilds from here
COPY --chown=ubuntu:ubuntu requirements.txt ./
RUN uv pip install --no-cache -r requirements.txt && rm requirements.txt

COPY --chown=ubuntu:ubuntu . .

# Appyter runtime
ENV APPYTER_PREFIX="/" \
    APPYTER_HOST="0.0.0.0" \
    APPYTER_PORT="5000" \
    APPYTER_DEBUG="false" \
    APPYTER_IPYNB="STEAP_post_processing_analysis.ipynb" \
    APPYTER_PROFILE="biojupies" \
    APPYTER_EXTRAS="[\"toc\", \"hide-code\", \"toggle-code\"]" \
    PYTHONPATH="/home/ubuntu/app"
RUN mkdir -p data
EXPOSE 5000
VOLUME /home/ubuntu/app/data

ENTRYPOINT ["/usr/bin/tini", "--"]
CMD ["appyter", "flask-app"]
