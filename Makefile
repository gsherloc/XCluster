CC ?= cc
CFLAGS ?= -O3 -Wall
LDLIBS += -lm -pthread
OBJECTS = latest_cluster.o io.o hierarchy.o correlation.o partition.o pairs.o

cluster: $(OBJECTS)
	$(CC) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

$(OBJECTS): cluster.h

.PHONY: clean test
clean:
	rm -f cluster $(OBJECTS)

test: cluster
	sh tests/regression.sh ./cluster
