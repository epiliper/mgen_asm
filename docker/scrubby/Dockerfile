FROM rust:1.91-bookworm AS build

ARG SCRUBBY_VERSION=1.0.2
ARG SCRUBBY_COMMIT=308fd2ea48a6e4aa77f47b5d995fd75b33b04688

RUN git init /src \
    && git -C /src remote add origin https://github.com/vidrl/scrubby.git \
    && git -C /src fetch --depth 1 origin "${SCRUBBY_COMMIT}" \
    && git -C /src checkout --detach FETCH_HEAD \
    && test "$(git -C /src rev-parse HEAD)" = "${SCRUBBY_COMMIT}" \
    && cargo build --manifest-path /src/Cargo.toml --release


FROM quay.io/biocontainers/kraken2:2.17.2--pl5321h3be2455_0@sha256:db5d772d9df323cf0ddc644fb9793c0fca25b61f86469be42f1a9f5b903b9fdf AS kraken2


FROM ubuntu:24.04

LABEL org.opencontainers.image.title="Scrubby with Kraken2" \
      org.opencontainers.image.description="Nextflow-compatible x86-64 Scrubby classifier-output runtime" \
      org.opencontainers.image.source="https://github.com/vidrl/scrubby" \
      org.opencontainers.image.version="1.0.2" \
      org.opencontainers.image.revision="308fd2ea48a6e4aa77f47b5d995fd75b33b04688"

COPY --from=build /src/target/release/scrubby /usr/local/bin/scrubby
COPY --from=kraken2 /usr/local/bin/kraken2 /usr/local/bin/kraken2
COPY --from=kraken2 /usr/local/share/kraken2-2.17.2 /usr/local/share/kraken2-2.17.2
COPY --from=kraken2 /usr/local/lib/libstdc++.so.6* /usr/local/lib/
COPY --from=kraken2 /usr/local/lib/libgomp.so.1* /usr/local/lib/
COPY --from=kraken2 /usr/local/lib/libgcc_s.so.1* /usr/local/lib/

RUN ldconfig

CMD ["bash"]
