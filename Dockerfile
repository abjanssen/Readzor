FROM python:3.14.7-slim
ARG VERSION=latest
LABEL maintainer="Axel B. Janssen" \
      version="${VERSION}" \
      org.opencontainers.image.description="Readzor: fast, modular FASTQ trimming and filtering"
ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*
RUN pip install --no-cache-dir --upgrade pip \
    && VERSION_CLEAN=$(echo "${VERSION}" | sed 's/^v//') \
    && if [ "${VERSION}" = "latest" ] || [ "${VERSION}" = "main" ]; then \
         pip install --no-cache-dir readzor; \
       else \
         for i in 1 2 3 4 5; do \
           pip install --no-cache-dir readzor=="${VERSION_CLEAN}" && break || sleep 30; \
         done; \
       fi \
    && readzor --version
WORKDIR /data
ENTRYPOINT ["readzor"]
CMD ["--help"]
STOPSIGNAL SIGINT
