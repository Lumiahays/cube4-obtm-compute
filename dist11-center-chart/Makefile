CXX ?= g++
CXXFLAGS ?= -O3 -std=c++20 -march=native

center_dispatch: center_dispatch.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

masks/.ready: suffix_masks.zip
	unzip -oq suffix_masks.zip
	touch $@

prepare: center_dispatch masks/.ready
	sha256sum -c SHA256SUMS
	sha256sum -c SUFFIX_SHA256SUMS

.PHONY: prepare
