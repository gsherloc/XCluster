CC ?= cc
CFLAGS ?= -O3 -Wall
LDLIBS += -lm -pthread
OBJECTS = latest_cluster.o cli.o io.o hierarchy.o correlation.o partition.o pairs.o
PYTHON ?= python3

cluster: $(OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

$(OBJECTS): cluster.h
latest_cluster.o cli.o: cli.h

.PHONY: clean test test-sanitize test-som-rate
clean:
	rm -f cluster cluster-profile $(OBJECTS)

cluster-profile: $(OBJECTS:.o=.c) cluster.h cli.h
	$(CC) $(CPPFLAGS) $(CFLAGS) -DXCLUSTER_PROFILE_MERGES $(LDFLAGS) -o $@ $(OBJECTS:.o=.c) $(LDLIBS)

test: cluster test-som-rate
	sh tests/regression.sh ./cluster
	$(PYTHON) tests/integration.py ./cluster

test-som-rate:
	@set -eu; scratch=$$(mktemp -d); trap 'rm -rf "$$scratch"' EXIT; \
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o "$$scratch/som-rate" tests/som_rate.c $(LDLIBS); \
	"$$scratch/som-rate"

test-sanitize: test-som-rate
	@set -eu; scratch=$$(mktemp -d); trap 'rm -rf "$$scratch"' EXIT; \
	$(CC) $(CPPFLAGS) $(CFLAGS) -O1 -g -fsanitize=address,undefined \
		$(LDFLAGS) -o "$$scratch/cluster" $(OBJECTS:.o=.c) $(LDLIBS); \
	export UBSAN_OPTIONS=halt_on_error=1; \
	sh tests/regression.sh "$$scratch/cluster"; \
	$(PYTHON) tests/integration.py "$$scratch/cluster"
