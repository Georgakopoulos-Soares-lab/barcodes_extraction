# Simple Makefile for the barcodes replication pipeline
#
# Usage:
#   make            # builds all binaries into ./bin
#   make clean
#
# Notes:
# - Set ZLIB=0 if your environment lacks libz:
#     make ZLIB=0

CXX ?= g++
CXXFLAGS ?= -O3 -march=native -DNDEBUG -std=c++17 -pthread
CPPFLAGS ?= -I../include

ZLIB ?= 1
ifeq ($(ZLIB),1)
  LDLIBS_Z ?= -lz
else
  LDLIBS_Z ?=
endif

BIN_DIR := bin

BARCODES_BIN := $(BIN_DIR)/barcodes
MERGE_BIN := $(BIN_DIR)/merge_bitarrays
EXTRACT_BIN := $(BIN_DIR)/extract_barcodes

.PHONY: all optional clean

# Core pipeline binaries
all: $(BARCODES_BIN) $(MERGE_BIN)

# Optional utility (not required by the pipeline)
optional: $(EXTRACT_BIN)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BARCODES_BIN): barcodes.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ $< $(LDLIBS_Z)

$(MERGE_BIN): merge_bitarrays.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $<

$(EXTRACT_BIN): extract_barcodes.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -o $@ $<

clean:
	rm -rf $(BIN_DIR)
