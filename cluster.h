#ifndef XCLUSTER_H
#define XCLUSTER_H

/* File : cluster.h : contains all function protypes, structs, #includes, #defines etc. ****************/

/********************************************************************** # includes *********************/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>
#include <stdarg.h>
#include <time.h>
#include <sys/stat.h>

/********************************************************************** # defines **********************/

#define CR	0x0D
#define LF	0x0A
#define MISSING_VALUE_BITS UINT32_C(0x7fc00001)
#define MAXBESTCORRELATIONS 13 /* keep track of up to the 13 best correlations */
#define BOTH 1 /* these three #defines are used to indicate whether subtrees are compound nodes */
#define LEFT 2
#define RIGHT 3

_Static_assert(sizeof(float)==sizeof(uint32_t) && FLT_RADIX==2 &&
    FLT_MANT_DIG==24 && FLT_MAX_EXP==128, "XCluster requires IEEE binary32 float");

static inline float MissingValue(void){
  uint32_t bits=MISSING_VALUE_BITS;
  float value;
  memcpy(&value, &bits, sizeof value);
  return value;
}

static inline int IsMissingValue(float value){
  uint32_t bits;
  memcpy(&bits, &value, sizeof bits);
  return bits==MISSING_VALUE_BITS;
}

static inline bool SizeAdd(size_t left, size_t right, size_t *result){
  if (right>SIZE_MAX-left) return false;
  *result=left+right;
  return true;
}

static inline bool SizeMultiply(size_t left, size_t right, size_t *result){
  if (left && right>SIZE_MAX/left) return false;
  *result=left*right;
  return true;
}

/************************************************ structs that are used to store data structures *****/

/* the nameRec structure is used to identify a list of correlations associated 
 * with either a gene, or a node.  In the clusterRec struct there is an array of
 * nameRec structs that are dynamically allocated.  There is enough space allocated
 * to store 2*numLines-1 nameRecs, where numLines is the number of genes for which
 * there is data.  The nameRecs from 0 to numLines-1 correspond to genes, and the 
 * nameRecs from numLines to 2*numLines-1 correspond to nodes.  This same array is
 * reused to store the correlations that are used when experiments are clustered.  In
 * this case 2*numExperiments-1 nameRecs are used, the first numExperiments worth are used for
 * experiments, the rest for compound nodes.
 */

typedef struct{
  char *orf;
  char *name;
  float rowWeight;
  int joined; /* to check whether a gene/experiment or node has been joined to another gene/experiment or node yet */
  struct correlationRec *first;
  struct correlationRec *last;
  int numCorrelations;
} nameRec;

typedef struct {
  int metadataColumns;
  int annotationRows;
  bool hasGeneWeight;
  bool hasExperimentWeights;
  char **extraHeaders;
  char ***annotations;
} PclFormat;

typedef struct{
  nameRec *genes;
  char ***geneAnnotations;
  const PclFormat *format;
  int numGenes;
  char *uid; /* will hold the name of the first column */
  char *name; /* will hold the name of the second column */
} clusterRec;

typedef struct correlationRec{
  int ORFnumber;
  float corr;
  struct correlationRec *next;
} correlationRec;

/* The nodeRec allows a binary tree to be built that represents the cluster
 * itself.  The nodeRec simply stores the correlation with which two nodes/genes
 * are joined, and pointers to nodes to the left and right nodeRecs.  At the 
 * leaves, these pointers will be NULL and leafIndex identifies an input item.
 * joiningCorr holds a score only for internal nodes.
 */

typedef struct nodeRec{
  float *summedData;
  float *dataWeights;
  float joiningCorr;
  int leafIndex;
  struct nodeRec *left;
  struct nodeRec *right;
} nodeRec;

typedef struct SOM{
  int x;
  int y;
  int iterations;
} SOM;

static inline float SOMLearningRate(int iteration, int iterations){
  if (iteration<1000) return (float)(0.9*(1.0-iteration/1000.0));
  return (float)((0.02*iterations)/(iterations+100.0*iteration));
}


/************************************************************** Global Variables ******************************/

extern int gLogData;
extern int kgCentered;
extern int keCentered;
extern int gShouldClusterGenes;
extern int gShouldClusterExperiments;
extern int gUsePearson;
extern int gRandomize;
extern int gPartition;
extern const char* gPrefix;
extern int  gUID;
extern int gThreads;
extern int gMergeThreads;
extern int gMergeSimd;
extern int gSimd;
extern int gForce;
extern int gHasSeed;
extern unsigned int gSeed;

/************************************************************** Function Prototypes ***************************/

/************************************************************** General Functions *****************************/

void	MakeFileNames(char *ifile, char **gtrFileName, char **cdtFileName, char **atrFileName);
char	*GetFilePrefix(char *ifile);


void GetDataSize(FILE *istream, PclFormat *format, int *numExperiments, int *numLines);
void *AllocateArray(size_t count, size_t itemSize, const char *purpose);
float *AllocateExpressionMatrix(size_t rows, size_t width);
nameRec *AllocateNameRecords(size_t count);
void	DoMemoryAllocation(float **eWeights, int numExperiments, char ***experimentNames,
			   clusterRec *cluster, float **dataMatrix, int *matrixWidth, int x, int y);

void ReadInData(FILE *istream, PclFormat *format, clusterRec *cluster,
    int numExperiments, float *eWeights, char **experimentNames, float *dataMatrix, int matrixWidth);
void InitializeArray(nameRec *names);
char ***AllocateGeneAnnotations(const PclFormat *format, int numGenes);
char **CopyGeneAnnotations(const PclFormat *format, char **annotations);
void FreeGeneAnnotation(const PclFormat *format, char **annotation);
void FreePclFormat(PclFormat *format, int numExperiments);
double	StringToReal(char *s);
FILE	*OpenInFile(char *ifile);
FILE	*OpenOutFile(char *ofile);
FILE    *OpenForAppend(char *ofile);
void CloseOutputFile(FILE *stream, const char *path);
void CheckNewOutputFile(const char *path);
void LogTransformData(float *dataMatrix, int numGenes, int numExperiments, int matrixWidth);

int		*MakeRandomOrder(int numGenes);
void	AllocateTempMemory(int numInSOM, int numExperiments, float **tempMatrix, int *tempMatrixWidth, clusterRec *tempCluster);
void	PopulateTempMemory(int file, int numExperiments, int tempMatrixWidth, clusterRec *tempCluster, float *tempMatrix, 
						clusterRec *cluster, int *bestHits, float *dataMatrix);
void AddHeadersToCluster(clusterRec *tempCluster, clusterRec *cluster);
/*************************************************************** Functions for Hierarchically Clustering ********/

void    HierarchicallyCluster(char *ifile, int numExperiments, clusterRec *cluster, float *dataMatrix, float *eWeights,
			      int numLines, int matrixWidth, char **experimentNames);

void	FreeCluster(clusterRec *cluster);
void	FreeGeneRecords(nameRec *genes, int count);
void	MakeCorrelations(clusterRec *cluster, float *dataMatrix, int numExperiments, float *eWeights,
			 int total, char type, int matrixWidth);
typedef struct MergeWorkers MergeWorkers;
typedef struct {
  const int *partners;
  const float *scores;
  int count;
} MergeScores;
MergeWorkers *StartMergeWorkers(clusterRec *cluster, float *matrix, int experiments,
    float *weights, int width, char type, int capacity);
MergeScores ScoreMergedNode(MergeWorkers *workers, int newNode, int remaining);
void StopMergeWorkers(MergeWorkers *workers);
float	CalculateCorrelation(int geneCounter, int comparedToCounter, float *dataMatrix, int numExperiments,
			     float *eWeights, char type, int numGenes, clusterRec *cluster, int matrixWidth);
void	CheckToInsert(clusterRec *cluster, int geneCounter, int comparedToCounter, float pearsonCorrelation);
int ScoreFourGenes(const float *left, const float *right, int columns, int stride,
                   const float *weights, float scores[4]);
bool GeneSimdAvailable(void);
int ScoreFourGenesAgainstCentroid(const float *matrix, int stride, const int genes[4],
    const float *centroid, int columns, const float *weights, float scores[4]);
float *CalculateDensityWeights(clusterRec *cluster, float *matrix, int experiments,
    float *weights, int width, char type, double cutoff, double exponent);
void	InsertSorted(correlationRec **list, correlationRec *newOne);
correlationRec *SwitchLast(correlationRec **list, correlationRec* newOne);
correlationRec	*DeleteLast(correlationRec **list);
correlationRec	*MakeNewRecord(double correlation, int geneNumber);
void	ClusterNodes(clusterRec *cluster, float *dataMatrix, int numExperiments, float *eWeights, 
		     nodeRec *nodeRecArray, char *gtrFileName, int matrixWidth);
void 	FindMaxCorrelation(clusterRec *cluster, int *node1, int *node2, int nodeCounter, int maxNumber);
void	JoinNodes(int node1, int node2, int numExperiments, float *dataMatrix, clusterRec *cluster, 
		  int nodeCounter, nodeRec *nodeRecArray, float *eWeights, 
		  int matrixWidth, int maxNumber, char type, int numDataPoints);
void	AddInNodeData(int node, nodeRec *nodeRecArray, int nodeCounter, int numGenes, int numDataPoints);
void	HookUp(int node, char side, nodeRec *nodeRecArray, int nodeCounter, int maxNumber);
void 	ReverseIfNecessary(nodeRec *node, int number, float *dataMatrix, int numExperiments, float *eWeights, 
			   clusterRec *cluster, int matrixWidth, char type);
int		IsLeaf(nodeRec *theNode);
int 	GetLeftMost(nodeRec *node);
int 	GetRightMost(nodeRec *node);
void	PrintTreeFile(nodeRec *arrayRecArray, FILE *atrFile, char type, int numNodes);
void 	Reverse (nodeRec* node);
void 	SwitchLeftAndRight(nodeRec *node);
void 	FreeCorrelations(correlationRec **node);
void 	DeleteOldNodesFromLists(clusterRec *cluster, correlationRec **node, int gene, int *numCorrelations, 
				int nodeCounter, float *dataMatrix, int numExperiments, float *eWeights,
				int current, int matrixWidth, char type, int maxNumber);
void 	PrintCDTFile(clusterRec *cluster, float *dataMatrix, int numExperiments, nodeRec *nodeRecArray, 
		     char **experimentNames, int *experimentOrder, char *cdtFileName, int matrixWidth, 
		     int experimentsWereClustered, const float *experimentWeights);
void PrintPclHeaders(FILE *outfile, const char *idHeader, int numExperiments,
    char **experimentNames, const clusterRec *cluster, const float *weights,
    const int *order, bool arrayIds);
void PrintGeneMetadata(FILE *outfile, const clusterRec *cluster, int geneNumber);
void 	PrintLeaves(nodeRec *tree, int numExperiments, float *dataMatrix, clusterRec *cluster, FILE *outfile, 
		    int * experimentOrder, int matrixWidth);
void 	PrintLeaf(int correlation, int numExperiments, float *dataMatrix, clusterRec *cluster, FILE *outfile, 
		  int * experimentOrder, int matrixWidth);
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 1, 2)))
#endif
_Noreturn void Error(const char *msg, ...);
void 	FreeNodeRecArray(nodeRec *nodeRecArray, int numLines);
void 	ClusterExperiments(clusterRec *cluster, float *dataMatrix, int numExperiments, float *eWeights, 
			   nodeRec* arrayRecArray, char *atrFileName, int matrixWidth);
void 	ChangeExperimentOrder(int *experimentOrder, nodeRec *arrayRecArray, int *index);
void 	FreeExperimentNames(char **experimentNames, int numExperiments);

/**************************************************** Functions for debugging purposes *****************************************/

void 	PrintCorrelations(clusterRec *cluster);
void 	PrintOneGene(correlationRec *list, FILE *outfile, clusterRec *cluster);
void 	PrintData(float *dataMatrix, int numExperiments, int numLines, clusterRec *cluster, float *eWeights, int matrixWidth);
void	PrintOrder(nodeRec *node);

/**************************************************** SOM function prototypes **************************************************/
 

float *MakeSOM(float *dataMatrix, clusterRec *cluster, int numExperiments, float *eWeights, int matrixWidth, char **experimentNames, char *ifile, int x, int y);

SOM *designSOM(int x, int y);

float *FilterData(float *dataMatrix, clusterRec *cluster, int numExperiments, int numNodes, char *ifile);

void MakeSOMFileNames(char **fileNames, char *ifile, int numNodes, SOM *SOMdesign);

void InitializeSOM(float *dataMatrix, clusterRec* cluster, SOM *SOMdesign, int numExperiments);

void MakeUnitVector(float *dataMatrix, int currNode, int numExperiments, int matrixOffset);

void OrganizeSOM(clusterRec* cluster, SOM *SOMdesign, float *dataMatrix, float *eWeights, int numExperiments, int matrixWidth, char *ifile);

void MakeEvolutionFileNames(char **evolutionFileNames, int numNodes, char *ifile, SOM *SOMdesign);

void PrintEvolutionFiles(char **evolutionFiles, int numNodes, float *dataMatrix, int matrixOffset, int matrixWidth, int iteration);

float PutGeneInDataMatrix(int matrixWidth, int matrixOffset, float *dataMatrix, int numNodes, int pickedGene);

void NormalizeGene(int matrixWidth, int matrixOffset, float *dataMatrix, int numNodes, float nodeLength);

void AdjustNodes(int bestNode, SOM *SOMdesign, int iteration, int numNodes, int gene, float *dataMatrix, 
				int matrixWidth, int numExperiments, int numGenes, float totalDist);

int *SortSOMData(int numExperiments, float *dataMatrix, int numGenes, int numNodes, float *eWeights, clusterRec *cluster, 
				int matrixWidth, char *ifile, SOM *SOMdesign);

void MakeCorrelationFileNames(char **correlationFilenames, char *ifile, int numNodes, SOM *SOMdesign);

void PrintSOMOrganization(int numNodes, int *bestHits, int numExperiments, char **experimentNames, clusterRec *cluster, int numGenes, float *dataMatrix,
						 int matrixWidth, char *ifile, SOM *SOMdesign, float *eWeights);
						 
void PrintSomData(float *dataMatrix, int numNodes, int matrixWidth, int numGenes, char *ifile, SOM *SOMdesign);

void PrintFirstLine(FILE* outfile, int numExperiments, char** experimentNames,
                    clusterRec* cluster, const float *experimentWeights);

void PrintOneLine(clusterRec *cluster, int geneNumber, FILE *outfile, float *dataMatrix, int matrixWidth);

/********************************************************** K-means Functions prototypes **********************************************************/

void KMeansCluster(float *dataMatrix, clusterRec *cluster, int numExperiments, float *eWeights,
	char **experimentNames, char *ifile, int k);
	
void MakeRandomSeeds(float *dataMatrix, clusterRec* cluster, int numExperiments, int k);

void MakeClusters(float *dataMatrix, clusterRec *cluster, int numExperiments, int k, int *centroidAssignments, 
	float *eWeights, int *numInCentroids);

	
void CalculateCentroids(float *dataMatrix, clusterRec *cluster, int numExperiments, int k, 
	int *centroidAssignments);

void OrganizeKClusters(int *centroidAssignments, int *numInCentroid, int numExperiments, char **experimentNames, clusterRec *cluster, 
int numGenes, float *dataMatrix, char *ifile, int k, float *eWeights);

void MakeKMeansFileNames(char **fileNames, char *ifile, int k);

#endif
