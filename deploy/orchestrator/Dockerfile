# The appyters orchestrator for kubernetes: queues executions submitted by the appyters
#  and runs them as kubernetes jobs (kube:: executor), see charts/appyters-platform
FROM python:3.13-slim
RUN apt-get update \
  && apt-get install -y --no-install-recommends git \
  && rm -rf /var/lib/apt/lists/*
ARG APPYTER_VERSION="appyter[production] @ git+https://github.com/MaayanLab/appyter@17d944b9682042d97399f922fe5c82ede108e588"
RUN pip install --no-cache-dir "${APPYTER_VERSION}"
USER 65534:65534
ENV HOME=/tmp \
    APPYTER_HOST=0.0.0.0 \
    APPYTER_PORT=5000 \
    APPYTER_DEBUG=false
EXPOSE 5000
CMD ["appyter", "orchestration", "dispatcher"]
