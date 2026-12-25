# Multi-stage Linux x86-64 build for bam2tx (Rust + libdeflate)
# Build:   docker build --platform linux/amd64 -t bam2tx:linux-x86_64 .
# Extract: docker create --name tmp bam2tx:linux-x86_64 && docker cp tmp:/usr/local/bin/bam2tx ./bam2tx-linux-x86_64 && docker rm tmp

FROM --platform=linux/amd64 rust:1.83-slim-bookworm AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    pkg-config \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY src ./src

RUN RUSTFLAGS="-C target-cpu=x86-64-v2" cargo build --release --bin bam2tx

FROM --platform=linux/amd64 debian:bookworm-slim

RUN apt-get update && apt-get install -y --no-install-recommends \
    zlib1g \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/target/release/bam2tx /usr/local/bin/bam2tx

ENTRYPOINT ["bam2tx"]
