.DEFAULT_GOAL := all
MTCFD_VERSION := 1.0.0-rc1

.PHONY: version
version:
	@echo "$(MTCFD_VERSION)"

JOBS ?= $(or $(patsubst -j%,%,$(filter -j%,$(MAKEFLAGS))),6)
NP ?= 10
STEPS ?= 3
.PHONY: all check base solver audit test run
all: base
	./scripts/isolated scripts/app.sh $(JOBS)
	./scripts/isolated scripts/audit.sh
check:
	./scripts/isolated scripts/check.sh
base: check
	./scripts/isolated scripts/base.sh $(JOBS)
solver:
	./scripts/isolated scripts/app.sh $(JOBS)
	./scripts/isolated scripts/audit.sh
audit:
	./scripts/isolated scripts/audit.sh
test:
	./scripts/isolated scripts/run.sh test $(NP) $(STEPS)
run:
	./scripts/isolated scripts/run.sh production $(NP)

PREFIX ?= /opt/MTCFD
export PREFIX
.PHONY: install
install:
	@bash scripts/install.sh

.PHONY: test-tdb
test-tdb:
	@set -e; d=$$(mktemp -d); trap 'rm -rf "$$d"' EXIT; \
	$(CXX) -std=c++14 -Wall -Wextra -Isrc/thermodynamics scripts/tests/tdb.C src/thermodynamics/Tdb.C -o "$$d/test"; \
	"$$d/test" "$$d/check.tdb"
