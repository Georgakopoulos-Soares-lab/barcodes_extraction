# Makefile for the barcodes replication pipeline
#
# Usage:
#   make            # builds all binaries into ./bin (auto-downloads dependencies)
#   make deps       # download dependencies only
#   make clean      # remove build artifacts
#   make clean-deps # remove downloaded dependencies
#   make distclean  # clean everything (artifacts + deps)
#
# Options:
#   ZLIB=0          # disable zlib (no .gz support)
#   JSON_VERSION=x  # nlohmann/json release tag (default: v3.11.3)

CXX ?= g++
CXXFLAGS ?= -O3 -march=native -DNDEBUG -std=c++17 -pthread
CPPFLAGS ?= -I../include

# ── Directories ────────────────────────────────────────────────────────────
BIN_DIR := bin

# ── Binary paths ──────────────────────────────────────────────────────────
BARCODES_BIN  := $(BIN_DIR)/barcodes
MERGE_BIN     := $(BIN_DIR)/merge_bitarrays
EXTRACT_BIN   := $(BIN_DIR)/extract_barcodes

# ── nlohmann/json dependency ──────────────────────────────────────────────
JSON_VERSION ?= v3.11.3
JSON_DIR    := ../include/nlohmann
JSON_HPP    := $(JSON_DIR)/json.hpp
JSON_URL    := https://github.com/nlohmann/json/releases/download/$(JSON_VERSION)/json.hpp

# ── Phony targets ──────────────────────────────────────────────────────────
.PHONY: all optional deps clean clean-deps distclean

# ── Default target (must be first!) ────────────────────────────────────────
all: deps $(BARCODES_BIN) $(MERGE_BIN)

# Optional utility (not required by the pipeline)
optional: deps $(EXTRACT_BIN)

# Download dependencies (no build)
deps: $(JSON_HPP)

# Download the single-header json.hpp if missing (via curl or wget)
$(JSON_HPP):
	@echo ">>> Downloading nlohmann/json.hpp $(JSON_VERSION) ..."
	@mkdir -p $(JSON_DIR)
	curl -fsSL $(JSON_URL) -o $(JSON_HPP) 2>/dev/null \
	  || wget -q $(JSON_URL) -O $(JSON_HPP) 2>/dev/null \
	  || { echo "ERROR: Could not download nlohmann/json.hpp."; \
	       echo "       Install curl or wget, or manually place json.hpp at:"; \
	       echo "       $(abspath $(JSON_HPP))"; \
	       exit 1; }
	@echo ">>> Downloaded $(JSON_HPP)"

# ── zlib support ──────────────────────────────────────────────────────────
ZLIB ?= 1
ifeq ($(ZLIB),1)
  LDLIBS_Z ?= -lz
else
  LDLIBS_Z ?=
endif

# Optional utility (not required by the pipeline)
optional: deps $(EXTRACT_BIN)

# Download dependencies (no build)
deps: $(JSON_HPP)

# ── Build rules ────────────────────────────────────────────────────────────
$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BARCODES_BIN): barcodes.cpp $(JSON_HPP) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $< $(LDLIBS_Z)

$(MERGE_BIN): merge_bitarrays.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $<

$(EXTRACT_BIN): extract_barcodes.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $<

# ── Cleanup ────────────────────────────────────────────────────────────────
clean:
	rm -rf $(BIN_DIR)

clean-deps:
	rm -rf $(JSON_DIR)

distclean: clean clean-deps
