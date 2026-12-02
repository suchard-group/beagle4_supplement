# Build the BEAGLE vs libpll-2 likelihood benchmark against installed libraries.
# Override paths if needed, e.g.
#   make BEAGLE_CFLAGS=-I/opt/beagle/include/libhmsbeagle-1 \
#        BEAGLE_LIBS='-L/opt/beagle/lib -lhmsbeagle' PLL_LIBS='-L/opt/pll/lib -lpll -lm'
# The model headers are generated with R (not in the container) and committed:
#   Rscript jc69_model.R   and   Rscript gy94_model.R [kappa] [omega]

CXX           ?= g++
CXXFLAGS      ?= -O3 -std=c++11 -Wall
LDFLAGS       ?=
BEAGLE_CFLAGS ?= -I/usr/local/include/libhmsbeagle-1
BEAGLE_LIBS   ?= -lhmsbeagle
PLL_LIBS      ?= -lpll -lm

likelihood_benchmark: likelihood_benchmark.cpp jc69_model.h gy94_model.h
	$(CXX) $(CXXFLAGS) $(BEAGLE_CFLAGS) $< -o $@ $(LDFLAGS) $(BEAGLE_LIBS) $(PLL_LIBS)

clean:
	rm -f likelihood_benchmark codon_likelihood_benchmark

.PHONY: clean
