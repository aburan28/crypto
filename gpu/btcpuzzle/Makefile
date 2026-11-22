# gpu/btcpuzzle -- Pollard kangaroo for interval ECDLP on secp256k1.
#
#   make test      CPU verification (no GPU needed)
#   make bench     CUDA solver + benchmark (needs nvcc)
#   make clean
#
# Reuses the verified secp256k1 field and point arithmetic from ../ecc.

PY       ?= python3
CXX      ?= g++
NVCC     ?= nvcc
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wno-unused-parameter -Wno-unknown-pragmas -I../ecc
ARCH     ?= sm_90
NVCCFLAGS ?= -O3 -std=c++17 -arch=$(ARCH) -lineinfo -I../ecc

HDRS := kangaroo.cuh kangaroo_host.hpp ../ecc/fp256.cuh ../ecc/point.cuh

.PHONY: all test bench clean
all: test

../ecc/curve_secp256k1.h:
	$(MAKE) -C ../ecc curve_secp256k1.h

test_kangaroo: test_kangaroo.cpp $(HDRS) ../ecc/curve_secp256k1.h
	$(CXX) $(CXXFLAGS) -o $@ $<

test: test_kangaroo
	./test_kangaroo

# Slow: 120 solves per configuration.  Not part of `make test`.
tune_kangaroo: tune_kangaroo.cpp $(HDRS) ../ecc/curve_secp256k1.h
	$(CXX) $(CXXFLAGS) -o $@ $<

bench: kangaroo.cu kernels_kangaroo.cuh $(HDRS) ../ecc/curve_secp256k1.h
	$(NVCC) $(NVCCFLAGS) -o $@ $<

clean:
	rm -f test_kangaroo tune_kangaroo bench

# RetiredCoder's pinned full-width solver, built independently with its GPLv3 license.
RCKANGAROO_BUILD_DIR ?= /tmp/crypto-rckangaroo-build
RCKANGAROO_CHECK_DIR ?= /tmp/crypto-rckangaroo-host-check
CUDA_ROOT ?= /usr/local/cuda-12.8
.PHONY: rckangaroo rckangaroo-host-check rckangaroo-solve
rckangaroo:
	$(PY) rckangaroo/build.py --destination "$(RCKANGAROO_BUILD_DIR)" --cuda-root "$(CUDA_ROOT)"

rckangaroo-host-check:
	$(PY) rckangaroo/validate_host.py --output "$(RCKANGAROO_CHECK_DIR)" --benchmark

# PUBKEY is SEC1 hex; START is hex; RANGE_BITS is log2(interval width).
# Require explicit target and artifact settings before launching GPU work.
rckangaroo-solve:
	@test -n "$(PUBKEY)" -a -n "$(START)" -a -n "$(RANGE_BITS)" -a -n "$(ARTIFACTS)"
	$(PY) rckangaroo/runner.py --executable "$(RCKANGAROO_BUILD_DIR)/build/bin/rckangaroo" \
	  --pubkey "$(PUBKEY)" --start "$(START)" --range-bits "$(RANGE_BITS)" \
	  --gpu "$(or $(GPU),0)" --timeout "$(or $(TIMEOUT),300)" --artifacts "$(ARTIFACTS)"
