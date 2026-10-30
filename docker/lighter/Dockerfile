FROM debian:bookworm-slim AS build

ARG LIGHTER_VERSION=1.1.3
ARG LIGHTER_COMMIT=d8621db12352895662404b38a4b61862eaf60f6a

RUN apt-get update \
    && apt-get install --no-install-recommends --yes \
        ca-certificates \
        g++ \
        git \
        make \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

RUN git init /src \
    && git -C /src remote add origin https://github.com/mourisl/Lighter.git \
    && git -C /src fetch --depth 1 origin "${LIGHTER_COMMIT}" \
    && git -C /src checkout --detach FETCH_HEAD \
    && test "$(git -C /src rev-parse HEAD)" = "${LIGHTER_COMMIT}" \
    && make -C /src \
    && test "$(/src/lighter -v)" = "Lighter v${LIGHTER_VERSION}"


FROM debian:bookworm-slim

ARG LIGHTER_VERSION=1.1.3
ARG LIGHTER_COMMIT=d8621db12352895662404b38a4b61862eaf60f6a

LABEL org.opencontainers.image.title="Lighter" \
      org.opencontainers.image.description="Nextflow-compatible Lighter sequencing error-correction runtime" \
      org.opencontainers.image.source="https://github.com/mourisl/Lighter" \
      org.opencontainers.image.version="${LIGHTER_VERSION}" \
      org.opencontainers.image.revision="${LIGHTER_COMMIT}" \
      org.opencontainers.image.licenses="GPL-2.0-or-later"

RUN apt-get update \
    && apt-get install --no-install-recommends --yes \
        bash \
        ca-certificates \
        procps \
        zlib1g \
    && rm -rf /var/lib/apt/lists/*

COPY --from=build /src/lighter /usr/local/bin/lighter

# No ENTRYPOINT: Nextflow invokes its generated .command.sh directly.
CMD ["bash"]
