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
#include "cli.h"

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
int gMergeThreads=1;
int gMergeSimd=0;
int gSimd=0;
int gForce=0;
int gHasSeed=0;
unsigned int gSeed;

int main(int argc, char *argv[]){
  
  char *ifile;
  int	numExperiments=0;
  int	numLines=0;
  float	*dataMatrix;
  PclFormat format={0};
  clusterRec cluster={.format=&format};
  float  *eWeights;
  FILE	*istream;
  char **experimentNames;
  int matrixWidth;
  RunOptions options={.width=1, .height=1};
  int x, y;
  
  
  ifile=ParseOptions(argc, argv, &options);
#ifdef XCLUSTER_PROFILE_MERGES
  fprintf(stderr, "scoring config: initial threads %d, merge threads %d, initial SIMD %s, merge SIMD %s\n",
      gThreads, gMergeThreads, gSimd ? "on" : "off", gMergeSimd ? "on" : "off");
#endif
  x=options.width;
  y=options.height;
  
  istream=OpenInFile(ifile);
  
  GetDataSize(istream, &format, &numExperiments, &numLines);
  if (gPartition==2 && x>numLines) Error("More k-means clusters than genes");
  
  cluster.numGenes=numLines; /* put these in experiment to cut down on number of arguments that need passing */
  
  DoMemoryAllocation(&eWeights, numExperiments, &experimentNames, &cluster, &dataMatrix, &matrixWidth, x, y);
  
  rewind(istream);	
  ReadInData(istream, &format, &cluster, numExperiments, eWeights, experimentNames, dataMatrix, matrixWidth);
  fclose (istream);
  
  if(gLogData){
    
    LogTransformData(dataMatrix, cluster.numGenes, numExperiments, matrixWidth);
    
  }
  
  if (options.genes.cutoff || options.experiments.cutoff){
    float *geneWeights=NULL, *experimentWeights=NULL;
    int gene;
    if (options.genes.cutoff)
      geneWeights=CalculateDensityWeights(&cluster, dataMatrix, numExperiments, eWeights,
          matrixWidth, 'G', options.genes.cutoff, options.genes.exponent);
    if (options.experiments.cutoff)
      experimentWeights=CalculateDensityWeights(&cluster, dataMatrix, numExperiments, eWeights,
          matrixWidth, 'E', options.experiments.cutoff, options.experiments.exponent);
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
  FreePclFormat(&format, numExperiments);
  
  printf("Finished\n");
  fflush(stdout);
  
  return 0;
  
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

_Noreturn void Error(const char *msg, ...){

  va_list args;
  
  va_start(args, msg);
  fprintf(stderr, "Error: ");
  vfprintf(stderr, msg, args);
  fprintf(stderr, "\n");
  va_end(args);
  exit(1);
  
}
