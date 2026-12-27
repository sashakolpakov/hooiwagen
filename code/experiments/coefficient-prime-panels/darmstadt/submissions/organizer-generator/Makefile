CXX ?= c++
CXXFLAGS ?= -O2 -std=c++17 -Wall

all: generate_ideal_compat

generate_ideal_compat: generate_ideal_compat.cpp
	$(CXX) $(CXXFLAGS) -o $@ $< -lgmp

clean:
	rm -f generate_ideal_compat

.PHONY: all clean
