#ifndef XCLUSTER_CLI_H
#define XCLUSTER_CLI_H

typedef struct {
  double cutoff;
  double exponent;
} DensityOptions;

typedef struct {
  int width;
  int height;
  DensityOptions genes;
  DensityOptions experiments;
} RunOptions;

char *ParseOptions(int argc, char **argv, RunOptions *options);

#endif
