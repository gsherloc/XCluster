CC = gcc
CC_FLAGS = -O3 -Wall -ansi

default:
	$(CC) $(CC_FLAGS) latest_cluster.c -o cluster -lm

