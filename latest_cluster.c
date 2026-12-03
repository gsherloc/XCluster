/*
 * File : latest_cluster.c
 * SPDX-License-Identifier: MIT
 * See LICENSE for the full license text.
 *
 * Authored by Gavin Sherlock 1999 (sherlock@genome.stanford.edu)
 *
 * Please notify me of any changes made to the code
 *
 * When publishing data that has been clustered using this software please cite:
 * G. Sherlock, unpublished.  http://genome-www.stanford.edu/~sherlock/cluster.html
 *
 * Version 2.51
 *
 */


#include "cluster.h"
#include <errno.h>
#include <limits.h>
#include <float.h>

static void PrintHelp(FILE *stream);
typedef struct {
  double cutoff;
  double exponent;
} DensityOptions;

static char *ParseOptions(int argc, char **argv, int *x, int *y,
    DensityOptions *geneDensity, DensityOptions *experimentDensity);

int gLogData=0; /* whether to log transform the data */
int kgCentered=0; /* keeps track of whether to use a centered metric for the genes */
int keCentered=0; /* keeps track of whether to use a centered metric for the experiment */
int gShouldClusterGenes=1; /* keeps track of whether to cluster genes */
int gShouldClusterExperiments=0; /* Keeps track of whether to cluster experiments */
int gUsePearson=1; /* if they want to use Pearson correlation or Euclidean distance */
int gRandomize=1; /* if they want to seed the random number generator */
int gPartition=0; /* the method by which they want to partition the data */
const char* gPrefix; /* if they want to pass in a unique identifier, as oppposed to using the filename */
int  gUID=0; /* whether they passed in a unique identifier */
int gThreads=1;
int gSimd=0;

int main(int argc, char *argv[]){
  
  char *ifile;
  int	numExperiments=0;
  int	numLines=0;
  float	*dataMatrix;
  clusterRec cluster;
  float  *eWeights;
  FILE	*istream;
  char **experimentNames;
  int matrixWidth;
  int x=1, y=1; /* dimensions of SOM */
  DensityOptions geneDensity={0}, experimentDensity={0};
  
  
  if (argc==1){
    PrintHelp(stderr);
    return 1;
  }
  if (argc==2 && (!strcmp(argv[1], "-h") || !strcmp(argv[1], "--help"))){
    PrintHelp(stdout);
    return 0;
  }
  ifile=ParseOptions(argc, argv, &x, &y, &geneDensity, &experimentDensity);
  
  istream=OpenInFile(ifile);
  
  GetDataSize(istream, &numExperiments, &numLines);
  if (gPartition==2 && x>numLines) Error("More k-means clusters than genes");
  
  cluster.numGenes=numLines; /* put these in experiment to cut down on number of arguments that need passing */
  
  DoMemoryAllocation(&eWeights, numExperiments, &experimentNames, &cluster, &dataMatrix, &matrixWidth, x, y);
  
  rewind(istream);	
  ReadInData(istream, &cluster, numExperiments, eWeights, experimentNames, dataMatrix, matrixWidth);
  fclose (istream);
  
  if(gLogData){
    
    LogTransformData(dataMatrix, cluster.numGenes, numExperiments, matrixWidth);
    
  }
  
  if (geneDensity.cutoff || experimentDensity.cutoff){
    float *geneWeights=NULL, *experimentWeights=NULL;
    int gene;
    if (geneDensity.cutoff)
      geneWeights=CalculateDensityWeights(&cluster, dataMatrix, numExperiments, eWeights,
          matrixWidth, 'G', geneDensity.cutoff, geneDensity.exponent);
    if (experimentDensity.cutoff)
      experimentWeights=CalculateDensityWeights(&cluster, dataMatrix, numExperiments, eWeights,
          matrixWidth, 'E', experimentDensity.cutoff, experimentDensity.exponent);
    if (geneWeights){
      for (gene=0; gene<cluster.numGenes; ++gene) cluster.genes[gene].rowWeight=geneWeights[gene];
      free(geneWeights);
    }
    if (experimentWeights){
      free(eWeights);
      eWeights=experimentWeights;
    }
  }

  switch (gPartition){
    
  case 0:	/* no partitioning */
    HierarchicallyCluster(ifile, numExperiments, &cluster, dataMatrix, eWeights, numLines, matrixWidth, 
			  experimentNames);
    break;
  case 1: /* Make SOM */
    dataMatrix=MakeSOM(dataMatrix, &cluster, numExperiments, eWeights, matrixWidth, experimentNames, ifile, x, y);
    break;
  case 2: /* k-means cluster */
    KMeansCluster(dataMatrix, &cluster, numExperiments, eWeights, experimentNames, ifile, x);
    break;
    
  }
  
  free (dataMatrix);
  free (eWeights);
  FreeExperimentNames(experimentNames, numExperiments);
  FreeCluster(&cluster);
  
  printf("Finished\n");
  fflush(stdout);
  
  return 0;
  
}

static void PrintHelp(FILE *stream){
  fputs(
    "Usage: cluster -f FILE [options]\n"
    "  -h       Show this help\n"
    "  -f FILE  Tab-delimited PCL input\n"
    "  -g 0|1|2 Gene clustering: off, uncentered (default), centered\n"
    "  -e 0|1|2 Experiment clustering: off (default), uncentered, centered\n"
    "  -p 0|1   Similarity: Euclidean or correlation (default)\n"
    "  -l 0|1   Log2-transform input (default 0)\n"
    "  -s 0|1   Self-organizing map (default 0)\n"
    "  -x N     SOM width (default 1)\n"
    "  -y N     SOM height (default 1)\n"
    "  -k N     Partition into N k-means clusters\n"
    "  -r 0|1   Seed partitioning from the clock (default 1)\n"
    "  -u STEM  Name outputs STEM in the input directory\n"
    "  -j N     Initial pairwise correlation workers (1-64, default 1)\n"
    "  -v 0|1   SIMD gene correlations on ARM64 (default 0)\n"
    "  --weight-genes CUTOFF EXPONENT        Calculate GWEIGHT for experiment comparisons\n"
    "  --weight-experiments CUTOFF EXPONENT  Calculate EWEIGHT for gene comparisons\n",
    stream);
}

static int OptionNumber(const char *option, const char *value, int min, int max){
  char *end;
  long number;
  if (*value < '0' || *value > '9') Error("Invalid value for %s: %s", option, value);
  errno=0;
  number=strtol(value, &end, 10);
  if (*end || errno || number<min || number>max)
    Error("Invalid value for %s: %s", option, value);
  return (int)number;
}

static char *ParseOptions(int argc, char **argv, int *x, int *y,
    DensityOptions *geneDensity, DensityOptions *experimentDensity){
  char *input=NULL;
  int som=0, centroids=0;
  int index;
  for (index=1; index<argc; index+=2){
    const char *option=argv[index];
    const char *value;
    int mode;
    if (!strcmp(option, "--weight-genes") || !strcmp(option, "--weight-experiments")){
      DensityOptions *density=!strcmp(option, "--weight-genes") ? geneDensity : experimentDensity;
      if (argc-index<3) Error("%s requires a cutoff and an exponent", option);
      density->cutoff=StringToReal(argv[index+1]);
      density->exponent=StringToReal(argv[index+2]);
      if (density->cutoff<=0 || density->exponent<0)
        Error("%s requires a positive cutoff and a nonnegative exponent", option);
      ++index;
      continue;
    }
    if (strlen(option)!=2 || option[0]!='-') Error("Unknown option: %s", option);
    if (argc-index<2) Error("Expected a value for %s. See -h.", option);
    value=argv[index+1];
    switch (option[1]){
    case 'f': input=argv[index+1]; break;
    case 'g':
      mode=OptionNumber(option, value, 0, 2);
      gShouldClusterGenes=mode!=0;
      kgCentered=mode==2;
      break;
    case 'e':
      mode=OptionNumber(option, value, 0, 2);
      gShouldClusterExperiments=mode!=0;
      keCentered=mode==2;
      break;
    case 'p': gUsePearson=OptionNumber(option, value, 0, 1); break;
    case 'l': gLogData=OptionNumber(option, value, 0, 1); break;
    case 'r': gRandomize=OptionNumber(option, value, 0, 1); break;
    case 'j': gThreads=OptionNumber(option, value, 1, 64); break;
    case 'v': gSimd=OptionNumber(option, value, 0, 1); break;
    case 's': som=OptionNumber(option, value, 0, 1); break;
    case 'x': *x=OptionNumber(option, value, 1, INT_MAX); break;
    case 'y': *y=OptionNumber(option, value, 1, INT_MAX); break;
    case 'k': centroids=OptionNumber(option, value, 1, INT_MAX); break;
    case 'u':
      if (!*value || strchr(value, '/')) Error("-u requires a filename stem");
      gPrefix=value;
      gUID=1;
      break;
    default: Error("Unknown option: %s. See -h.", option);
    }
  }
  if (!input || !*input) Error("Specify an input file with -f. See -h.");
  if (som && centroids) Error("Choose either SOM (-s 1) or k-means (-k)");
  if ((som || centroids) && (geneDensity->cutoff || experimentDensity->cutoff))
    Error("Automatic weighting requires hierarchical clustering");
  if (som && *x>INT_MAX / *y) Error("SOM dimensions are too large");
  gPartition=som ? 1 : (centroids ? 2 : 0);
  if (centroids) *x=centroids;
  return input;
}

/*
 * Function: Error
 * Usage: Error(msg, ...)
 * ----------------------
 * This function generates an error string, expanding % constructions
 * appearing in the error message string just as printf does.
 * After printing the error message, the program terminates,
 * This code was taken from Eric Roberts' "The Art and Science of C".
 */

void Error(char *msg, ...){

  va_list args;
  
  va_start(args, msg);
  fprintf(stderr, "Error: ");
  vfprintf(stderr, msg, args);
  fprintf(stderr, "\n");
  va_end(args);
  exit(1);
  
}
