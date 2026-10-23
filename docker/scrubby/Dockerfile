FROM ubuntu:24.04 AS build

ARG SCRUBBY_VERSION=1.0.2
ARG SCRUBBY_SHA256=ca2e575be3086fc79eb799d56caedf618f1757947f19b4f0acba03f96eae1340

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update \
    && apt-get install --yes --no-install-recommends bzip2 ca-certificates curl \
    && curl --fail --location --retry 3 \
        "https://api.anaconda.org/download/esteinig/scrubby/${SCRUBBY_VERSION}/linux-64/scrubby-${SCRUBBY_VERSION}-0.tar.bz2" \
        --output /tmp/scrubby.tar.bz2 \
    && echo "${SCRUBBY_SHA256}  /tmp/scrubby.tar.bz2" | sha256sum --check --strict \
    && mkdir /out \
    && tar --extract --bzip2 --file /tmp/scrubby.tar.bz2 --directory /out bin/scrubby


FROM ubuntu:24.04

LABEL org.opencontainers.image.title="Scrubby" \
      org.opencontainers.image.description="Nextflow-compatible x86-64 Scrubby runtime" \
      org.opencontainers.image.source="https://github.com/vidrl/scrubby" \
      org.opencontainers.image.version="1.0.2"

COPY --from=build /out/bin/scrubby /usr/local/bin/scrubby

CMD ["bash"]
