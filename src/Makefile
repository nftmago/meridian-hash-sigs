CC ?= clang
UNAME_M := $(shell uname -m)

# Auto-enable ARMv8 SHA-2 hardware acceleration on Apple Silicon / arm64
ifeq ($(UNAME_M),arm64)
  HW_FLAGS ?= -march=armv8-a+crypto
else
  HW_FLAGS ?=
endif

CFLAGS ?= -std=c99 -D_POSIX_C_SOURCE=200809L -O3 $(HW_FLAGS) -DBGS_ENABLE_PTHREADS -pthread -Wall -Wextra -Werror
SCALAR_CFLAGS = -std=c99 -D_POSIX_C_SOURCE=200809L -O3 -DBGS_FORCE_SCALAR -Wall -Wextra -Werror

CORE_SRCS = sha256.c keccak256.c code_dp.c bgs2p.c
HDRS = hash_backend.h code_dp.h bgs2p.h test_check.h

all: bgs2p_test_bench bgs2p_bench_hw

scalar: bgs2p_test_scalar bgs2p_bench_scalar

bgs2p_test_bench: $(CORE_SRCS) test_and_bench.c framing_kats.h $(HDRS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(CORE_SRCS) test_and_bench.c -o $@

bgs2p_test_scalar: $(CORE_SRCS) test_and_bench.c framing_kats.h $(HDRS)
	$(CC) $(CPPFLAGS) $(SCALAR_CFLAGS) $(CORE_SRCS) test_and_bench.c -o $@

bgs2p_bench_hw: $(CORE_SRCS) bench_hw_mt.c $(HDRS)
	$(CC) $(CPPFLAGS) $(CFLAGS) $(CORE_SRCS) bench_hw_mt.c -o $@

bgs2p_bench_scalar: $(CORE_SRCS) bench_hw_mt.c $(HDRS)
	$(CC) $(CPPFLAGS) $(SCALAR_CFLAGS) $(CORE_SRCS) bench_hw_mt.c -o $@

test: bgs2p_test_bench bgs2p_bench_hw
	./bgs2p_test_bench 12
	./bgs2p_bench_hw 1
	./bgs2p_bench_hw 12

test-scalar: bgs2p_test_scalar bgs2p_bench_scalar
	./bgs2p_test_scalar 1
	./bgs2p_bench_scalar 1

clean:
	rm -f bgs2p_test_bench bgs2p_test_scalar bgs2p_bench_hw bgs2p_bench_scalar

.PHONY: all scalar test test-scalar clean
