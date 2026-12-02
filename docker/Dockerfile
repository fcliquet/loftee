# fastVEP (official release binary) + loftee + htslib, for ghfc-ngs's FASTVEP_LOFTEE step.
# linux/amd64; loftee is cross-compiled on the build machine's own platform (fast on an
# arm64 Mac), the final image is amd64. Published on Docker Hub as fcliquet/fastvep-loftee,
# tagged with loftee's version (Apptainer: docker://fcliquet/fastvep-loftee:<version>).
# Build and publish from a clean checkout at the repository root:
#
#   v=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml)
#   docker buildx build --platform linux/amd64 -f docker/Dockerfile -t fcliquet/fastvep-loftee:$v \
#     --label org.opencontainers.image.source=https://github.com/fcliquet/loftee \
#     --label org.opencontainers.image.revision=$(git rev-parse HEAD) --load .
#   docker push fcliquet/fastvep-loftee:$v

FROM --platform=$BUILDPLATFORM rust:1-bookworm AS build
RUN dpkg --add-architecture amd64 \
 && apt-get update \
 && apt-get install -y --no-install-recommends gcc-x86-64-linux-gnu libc6-dev-amd64-cross \
 && rm -rf /var/lib/apt/lists/* \
 && rustup target add x86_64-unknown-linux-gnu
ENV CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER=x86_64-linux-gnu-gcc \
    CC_x86_64_unknown_linux_gnu=x86_64-linux-gnu-gcc \
    AR_x86_64_unknown_linux_gnu=x86_64-linux-gnu-ar
WORKDIR /src
COPY . .
RUN cargo build --release --locked --target x86_64-unknown-linux-gnu -p loftee-cli \
 && cp target/x86_64-unknown-linux-gnu/release/loftee /loftee

FROM debian:bookworm-slim
ARG FASTVEP_VERSION=0.6.2
ARG FASTVEP_SHA256=e855f88d68653426f8ec528edbb98d389ef94ec68c011522e489c024a4cd7b4c
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl tabix bcftools procps \
 && rm -rf /var/lib/apt/lists/*
RUN curl -fsSL -o /tmp/fastvep.tar.gz \
      "https://github.com/Huang-lab/fastVEP/releases/download/v${FASTVEP_VERSION}/fastVEP-v${FASTVEP_VERSION}-x86_64-unknown-linux-gnu.tar.gz" \
 && echo "${FASTVEP_SHA256}  /tmp/fastvep.tar.gz" | sha256sum -c - \
 && tar -xzf /tmp/fastvep.tar.gz -C /tmp \
 && install -m 0755 /tmp/fastVEP-v${FASTVEP_VERSION}-x86_64-unknown-linux-gnu/fastvep /usr/local/bin/fastvep \
 && install -D -m 0644 /tmp/fastVEP-v${FASTVEP_VERSION}-x86_64-unknown-linux-gnu/LICENSE.md /usr/local/share/doc/fastvep/LICENSE.md \
 && rm -rf /tmp/fastvep.tar.gz /tmp/fastVEP-*
COPY --from=build /loftee /usr/local/bin/loftee
COPY LICENSE NOTICE /usr/local/share/doc/loftee/
RUN fastvep --version && loftee --version
