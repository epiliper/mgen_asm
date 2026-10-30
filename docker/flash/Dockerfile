FROM debian:bookworm-slim AS build

ARG FLASH_VERSION=1.2.11
ARG FLASH_COMMIT=304e456baea2696e85b866752dd10984668f603d

RUN apt-get update \
    && apt-get install --no-install-recommends --yes \
        ca-certificates \
        gcc \
        git \
        make \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

RUN git init /src \
    && git -C /src remote add origin https://github.com/ebiggers/flash.git \
    && git -C /src fetch --depth 1 origin "${FLASH_COMMIT}" \
    && git -C /src checkout --detach FETCH_HEAD \
    && test "$(git -C /src rev-parse HEAD)" = "${FLASH_COMMIT}" \
    && make -C /src \
    && /src/flash --version 2>&1 | grep -F "FLASH v${FLASH_VERSION}"


FROM python:3.13-slim-bookworm

ARG FLASH_VERSION=1.2.11
ARG FLASH_COMMIT=304e456baea2696e85b866752dd10984668f603d
ARG PSUTIL_VERSION=7.1.3

LABEL org.opencontainers.image.title="FLASH" \
      org.opencontainers.image.description="Nextflow-compatible FLASH read-merging runtime with Python psutil" \
      org.opencontainers.image.source="https://github.com/ebiggers/flash" \
      org.opencontainers.image.version="${FLASH_VERSION}" \
      org.opencontainers.image.revision="${FLASH_COMMIT}" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

RUN apt-get update \
    && apt-get install --no-install-recommends --yes \
        bash \
        ca-certificates \
        procps \
        zlib1g \
    && rm -rf /var/lib/apt/lists/* \
    && python -m pip install --no-cache-dir "psutil==${PSUTIL_VERSION}" \
    && python -c 'import psutil; assert psutil.__version__'

COPY --from=build /src/flash /usr/local/bin/flash

# No ENTRYPOINT: Nextflow invokes its generated .command.sh directly.
CMD ["bash"]
