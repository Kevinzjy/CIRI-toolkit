# Docker static build

This directory builds static Linux x86-64 release binaries inside Docker. The
result is intended for release distribution, not as a runtime Docker image. It
uses the `x86_64-unknown-linux-musl` target and the generic x86-64 CPU baseline
to avoid depending on the host glibc or newer CPU instructions.

## Build and export

From this `docker/` directory:

```bash
make
```

This builds the builder image and writes these files to `docker/dist/`:

```text
ciri
ciri-simulator
ciri-merge
ciri-assemble
```

The binaries are stripped and owned by the invoking user. The build context is
the repository root, and the root `.dockerignore` limits it to Cargo metadata
and `src/`, so local test datasets and build caches are not sent to Docker.

## Cluster profiling build

The release binaries are stripped, so `perf report` on a cluster node only
shows raw addresses (`0xa5be0` style) instead of function names. For
profiling an already-running `ciri-assemble` process, build a second image
that keeps function symbols and DWARF line tables (`-C debuginfo=1`, no
strip):

```bash
make -C docker export-symbols
```

This writes the same four binaries to `docker/dist/symbols/` (built from a
separate `ciri-toolkit-builder:musl-symbols` image tag). Verify the symbols
survived with `nm docker/dist/symbols/ciri-assemble | wc -l` (non-zero). Copy
the symbolized `ciri-assemble` to the cluster and replace the binary of the
process being profiled (restart the job from the symbolized binary, or capture
`/proc/<pid>/exe` plus the mapping base with `scripts/ciri_cluster_probe.sh`),
then attach perf to it:

```bash
perf record -g -p <pid> -- sleep 10
perf report --stdio --no-children
perf annotate -i perf.data
```

With symbols present, `perf report` resolves function names and
`perf annotate` shows interleaved source lines; stripped binaries leave only
bare addresses (offline address recovery without symbols is covered by
`scripts/ciri_symbolize_stripped.py`, see `docs/02` §4.8).

The symbolized binaries are noticeably larger (`.symtab` plus the DWARF line
table) and exist for diagnostics only: release distribution keeps using the
stripped binaries from the plain build. Both builds produce functionally
identical release code; only debuginfo and stripping differ.

## Toolchain note

The image pins `rust:1.85-bookworm`, matching `rust-version = "1.85"` in
`Cargo.toml`. Development machines often carry a newer toolchain (the local
rustc may be 1.93): a `cargo build` that passes locally does not prove the
image can compile the same code, because APIs stabilized after 1.85 do not
exist there.

When touching std APIs, check their stabilization version against 1.85
before relying on them: code that compiles with a newer local toolchain
but uses an API stabilized after 1.85 fails only inside the image.
Hot paths such as `CohortDispatchBudget::settle` stay on long-stable
atomic primitives (`checked_sub`, `compare_exchange_weak`) so they need
no such audit.

Before a release, run a `cargo check` inside the pinned image to catch
toolchain-version drift early:

```bash
docker build -f docker/Dockerfile -t ciri-toolkit-builder:musl ..
docker run --rm -v "$PWD":/src -w /src ciri-toolkit-builder:musl \
    cargo check --release --locked --target x86_64-unknown-linux-musl
```

The intent is to compile the working tree with exactly the same rustc and
flags the release build uses (`+crt-static`, generic x86-64 baseline, musl
target) without shipping anything.

## Verify

```bash
make check
```

This checks that each exported binary has no dynamic interpreter and that the
main CLI starts. Manual checks are:

```bash
file dist/ciri
ldd dist/ciri || true
readelf -l dist/ciri | grep -i interp || true
```

Expected results are `statically linked`, `not a dynamic executable`, and no
`INTERP` segment.

## Package

To create a release tarball:

```bash
make package
```

The archive name uses the current Cargo package version, for example:

```text
dist/ciri-toolkit-0.2.4-linux-x86_64-musl.tar.gz
```

## Release process

`.github/workflows/release-linux-x86_64.yml` turns a pushed tag into a
published release. Pushing a `v*` tag to GitHub triggers the workflow, which
checks out the tag, confirms it matches the version in `Cargo.toml`, builds the
musl binaries, then creates the release with GitHub-generated notes and
attaches the tarball and its checksum. Never create the release by hand:
the workflow owns release creation, and a hand-made release would not have
assets until a tag push happens anyway.

1. Confirm `Cargo.toml` carries the release version.

2. Tag the release commit on `main`, then push `main` and the tag to GitHub
   (`main` is the only branch synced to GitHub):

   ```bash
   git tag vX.Y.Z
   git push <github-remote> main vX.Y.Z
   ```

That is the whole release action. The workflow publishes the release with
automatically generated notes (commits since the previous tag) and uploads
`ciri-toolkit-<version>-linux-x86_64-musl.tar.gz` plus a `.sha256` checksum.
The workflow fails early if the tag does not match the `Cargo.toml` version.
If a job fails, re-run it from the GitHub Actions page: release creation and
asset upload are both idempotent.

## Verify a release download

Each release asset has a matching `.sha256` checksum. From the directory with
the downloaded files:

```bash
sha256sum -c ciri-toolkit-*-linux-x86_64-musl.tar.gz.sha256
```

Expected result is `ciri-toolkit-<version>-linux-x86_64-musl.tar.gz: OK`.

## Dry run

To exercise the build on a real GitHub runner without publishing, trigger the
workflow manually (`Actions` -> `Release Linux x86-64 binaries` -> `Run
workflow`, or `gh workflow run release-linux-x86_64.yml --ref <branch-or-tag>`).
Manual runs build, verify, and select the assets, then stop: release creation
and asset upload only execute for a `v*` tag push.

## Runtime notes

Static linking removes the toolkit's direct glibc and dynamic-loader
dependency, but external programs invoked by the toolkit still must exist:

- `ciri` requires `samtools`, either in `PATH` or configured through
  `SAMTOOLS=/path/to/samtools`.
- `ciri-simulator` uses `pigz` when available and falls back to `gzip`.

On a CentOS 7 x86-64 host, no Docker installation is needed to run the exported
binaries. For example:

```bash
./ciri --help
install -m 0755 ciri /usr/local/bin/ciri
```
