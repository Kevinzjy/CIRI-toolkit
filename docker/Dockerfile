FROM rust:1.85-bookworm

# SYMBOLS=1 keeps function symbols and DWARF line tables (-C debuginfo=1) and
# skips stripping, so cluster `perf report` / `perf annotate` can resolve
# function names and file:line when the deployment only has stripped binaries.
# The default (SYMBOLS=0 or any other value) keeps the current release
# behavior: stripped binaries only. Build with `--build-arg SYMBOLS=1`
# (see `make -C docker export-symbols`).
ARG SYMBOLS=0

ENV CARGO_TERM_COLOR=never \
    CARGO_NET_RETRY=10

# musl-tools supplies musl-gcc for mimalloc's C sources; binutils/file/tar
# support stripping, static-link auditing, and the Makefile tar-stream export.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        musl-tools \
        binutils \
        file \
        tar \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/* \
    && rustup target add x86_64-unknown-linux-musl

# Pin the generic x86-64 baseline so artifacts do not accidentally require a
# newer CPU, and use musl's static CRT for CentOS 7 compatibility.
ENV TARGET=x86_64-unknown-linux-musl \
    RUSTFLAGS="-C target-feature=+crt-static -C target-cpu=x86-64" \
    CC_x86_64_unknown_linux_musl=musl-gcc \
    AR_x86_64_unknown_linux_musl=ar

WORKDIR /work

# Fetch dependencies separately so Docker layer caching avoids re-downloading
# the registry when only source files change.
COPY Cargo.toml Cargo.lock README.md ./
RUN cargo fetch --locked --target "$TARGET"

COPY src ./src

# SYMBOLS=1 appends -C debuginfo=1 to RUSTFLAGS (keeping the pinned
# target-cpu/static-CRT flags from the ENV above) and leaves the /export
# binaries unstripped (.symtab + DWARF line tables survive, so perf can
# resolve function names + file:line). Any other value reproduces the plain
# stripped build.
RUN SYMBOL_FLAGS=""; \
    if [ "$SYMBOLS" = "1" ]; then SYMBOL_FLAGS="-C debuginfo=1"; fi; \
    RUSTFLAGS="$RUSTFLAGS $SYMBOL_FLAGS" cargo build --release --locked --target "$TARGET" \
    && mkdir -p /export \
    && for bin in ciri ciri-simulator ciri-merge ciri-assemble; do \
        cp "target/${TARGET}/release/${bin}" "/export/${bin}" \
        && { if [ "$SYMBOLS" = "1" ]; then :; else strip "/export/${bin}"; fi; } \
        && chmod 0755 "/export/${bin}"; \
    done \
    && rm -rf /work/target
