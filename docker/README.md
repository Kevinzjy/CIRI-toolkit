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
