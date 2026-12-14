CXX ?= g++
CXXFLAGS ?= -O3 -std=c++17

.PHONY: all
all: stems build replay cover cover2

stems: shortstem.cpp anchor.hpp six.cpp
	$(CXX) $(CXXFLAGS) $< -o $@
build: shortbuild.cpp anchor.hpp six.cpp
	$(CXX) $(CXXFLAGS) $< -o $@
replay: check.cpp anchor.hpp
	$(CXX) $(CXXFLAGS) $< -o $@
cover: dyck.cpp
	$(CXX) $(CXXFLAGS) $< -o $@
cover2: reverse_check.cpp
	$(CXX) $(CXXFLAGS) $< -o $@
