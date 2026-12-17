SHELL := /bin/sh

IMAGE ?= ciri-toolkit-builder:musl
DIST ?= dist
CONTEXT ?= ..
BINARIES ?= ciri ciri-simulator ciri-merge ciri-assemble
VERSION := $(shell awk -F '"' '/^version[[:space:]]*=/ {print $$2; exit}' ../Cargo.toml)
PACKAGE ?= ciri-toolkit-$(VERSION)-linux-x86_64-musl.tar.gz

# Profiling build with .symtab + DWARF line tables kept (Dockerfile
# `--build-arg SYMBOLS=1`); used for cluster perf analysis, never for release.
# Appended to the tag (`name:tag-symbols`): a Docker reference allows exactly
# one ':', so `$(IMAGE):symbols` was rejected as an invalid tag.
SYMBOLS_IMAGE ?= $(IMAGE)-symbols

.PHONY: all image export export-symbols check package clean

all: export

image:
	docker build -f Dockerfile -t $(IMAGE) $(CONTEXT)

export: image
	mkdir -p $(DIST)
	set -eu; \
	tarfile=$(DIST)/.bins.tar; \
	docker run --rm --entrypoint /bin/sh $(IMAGE) -c \
		'cd /export && tar -cf - $(BINARIES)' > "$$tarfile"; \
	tar -xf "$$tarfile" -C $(DIST); \
	rm -f "$$tarfile"; \
	for bin in $(BINARIES); do chmod 0755 "$(DIST)/$$bin"; done

export-symbols:
	mkdir -p $(DIST)/symbols
	set -eu; \
	tarfile=$(DIST)/symbols/.bins.tar; \
	docker build --build-arg SYMBOLS=1 -f Dockerfile -t $(SYMBOLS_IMAGE) $(CONTEXT); \
	docker run --rm --entrypoint /bin/sh $(SYMBOLS_IMAGE) -c \
		'cd /export && tar -cf - $(BINARIES)' > "$$tarfile"; \
	tar -xf "$$tarfile" -C $(DIST)/symbols; \
	rm -f "$$tarfile"; \
	for bin in $(BINARIES); do chmod 0755 "$(DIST)/symbols/$$bin"; done

check: export
	docker run --rm --entrypoint /bin/sh $(IMAGE) -c '\
		set -eu; \
		for bin in $(BINARIES); do \
			echo "==> $${bin}"; \
			test -x "/export/$${bin}"; \
			file "/export/$${bin}"; \
			if readelf -l "/export/$${bin}" | grep -Eq "(^|[[:space:]])INTERP([[:space:]]|$$)"; then \
				echo "ERROR: $${bin} has a dynamic interpreter" >&2; \
				exit 1; \
			fi; \
		done'
	./$(DIST)/ciri --help > /dev/null

package: export
	tar -czf $(DIST)/$(PACKAGE) -C $(DIST) $(BINARIES)

clean:
	rm -rf $(DIST)
