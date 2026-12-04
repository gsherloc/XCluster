CC ?= cc
CFLAGS ?= -O3
BUILD_CFLAGS = $(CPPFLAGS) -D_POSIX_C_SOURCE=200809L $(CFLAGS) -std=c11 -Wall -Wextra -Wpedantic -Wformat=2 -Wimplicit-fallthrough -pthread
LDLIBS += -lm -pthread
OBJECTS = latest_cluster.o cli.o io.o hierarchy.o correlation.o partition.o pairs.o
PYTHON ?= python3

all: xcluster cluster

xcluster: $(OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

cluster: xcluster
	ln -sf xcluster $@

%.o: %.c
	$(CC) $(BUILD_CFLAGS) -c -o $@ $<

$(OBJECTS): cluster.h
latest_cluster.o cli.o: cli.h

.PHONY: all clean test test-sanitize test-unit test-profile
clean:
	rm -f xcluster cluster cluster-profile $(OBJECTS)

cluster-profile: $(OBJECTS:.o=.c) cluster.h cli.h
	$(CC) $(BUILD_CFLAGS) -DXCLUSTER_PROFILE_MERGES $(LDFLAGS) -o $@ $(OBJECTS:.o=.c) $(LDLIBS)

test: all test-unit test-profile
	sh tests/regression.sh ./xcluster
	$(PYTHON) tests/integration.py ./xcluster

test-profile: cluster-profile
	sh tests/thread_defaults.sh ./cluster-profile

test-unit:
	@set -eu; scratch=$$(mktemp -d); trap 'rm -rf "$$scratch"' EXIT; \
	for source in tests/som_rate.c tests/core_types.c; do \
		$(CC) $(BUILD_CFLAGS) $(LDFLAGS) -o "$$scratch/test" "$$source" $(LDLIBS); \
		"$$scratch/test"; \
	done

test-sanitize: test-unit
	@set -eu; scratch=$$(mktemp -d); trap 'rm -rf "$$scratch"' EXIT; \
	$(CC) $(BUILD_CFLAGS) -O1 -g -fsanitize=address,undefined \
		$(LDFLAGS) -o "$$scratch/xcluster" $(OBJECTS:.o=.c) $(LDLIBS); \
	export UBSAN_OPTIONS=halt_on_error=1; \
	sh tests/regression.sh "$$scratch/xcluster"; \
	$(PYTHON) tests/integration.py "$$scratch/xcluster"
