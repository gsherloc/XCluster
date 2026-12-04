#include "cluster.h"
#include <limits.h>
#include <float.h>

static void SeedPartition(void){
  if (gHasSeed) srand(gSeed);
  else if (gRandomize) srand((unsigned int)time(NULL));
}

/*************************************************************************************************************
 *
 * SOM functions from here on down
 *
 *************************************************************************************************************/

/*
 * Function : MakeSOM
 * Usage : dataMatrix=MakeSOM(dataMatrix, &cluster, numExperiments, eWeights, matrixWidth, experimentNames, ifile, x, y)
 * ----------------------------------------------------------------------------------------------------------------------
 * This Functions calls all the routines necessary
 * to make a SOM.  It returns dataMatrix, otherwise the function would leak memory, as dataMatrix is freed in main,
 * but during the course of this function, dataMatrix may be reallocated.  MakeSOM first design the SOM, by initializing
 * its dimensions, then filters the data for expression profiles that don't vary much (2 fold).  It then generates
 * random SOM nodes, which it then organizes by goping through a randomly ordered list of the genes.
 * The function finally sorts the SOM, by seeing to which node a gene is most similar.  The contents of each
 * node are then sent to be hierachically clustered.  Files are also printed to indicate the evolution of each
 * SOM node, and to also indicate the correlations between a gene and it's most similar node.
 */

float *MakeSOM(float *dataMatrix, clusterRec *cluster, int numExperiments, float *eWeights, int matrixWidth, char **experimentNames, char *ifile, int x, int y){

  SOM *SOMdesign;
  int numNodes;
  int *bestHits;
  int changedUsePearson=0;

  if(!gUsePearson){
    gUsePearson=1;  /* we want to use pearson for the organizing of the SOM */
    changedUsePearson=1;
  }

  SOMdesign=designSOM(x, y);

  numNodes=SOMdesign->x * SOMdesign->y;

  printf("Initializing SOM\n");

  dataMatrix=FilterData(dataMatrix, cluster, numExperiments, numNodes, ifile);

  InitializeSOM(dataMatrix, cluster, SOMdesign, numExperiments);

  printf("Organizing SOM\n");

  OrganizeSOM(cluster, SOMdesign, dataMatrix, eWeights, numExperiments, matrixWidth, ifile);

  printf("Sorting SOM\n");

  bestHits=SortSOMData(numExperiments, dataMatrix, cluster->numGenes, numNodes, eWeights, cluster, matrixWidth, ifile, SOMdesign);

  printf("Printing SOM\n");

  if(changedUsePearson){ /* if they want to use Euclidean, we'll use it for clustering within the SOMs */
    gUsePearson=0;
  }

  PrintSOMOrganization(numNodes, bestHits, numExperiments, experimentNames, cluster, cluster->numGenes, dataMatrix, matrixWidth, ifile, SOMdesign, eWeights);

  free(SOMdesign);

  return(dataMatrix);

}


/*
 * Function : designSom
 * Usage : SOMdesign=designSOM(x, y)
 * ---------------------------------
 * This function returns a SOM struct that
 * describes the dimensions of the SOM.
 * Currently the SOM dimensions, and the number
 * of iterations are fixed, but these will eventually
 * be input by the user.
 */

SOM *designSOM(int x, int y){

  SOM *descriptions=malloc(sizeof(SOM));

  if (descriptions == NULL) Error ("Not enough memory for SOM\n");

  descriptions->x=x;
  descriptions->y=y;

  descriptions->iterations=100000;

  return(descriptions);

}

/*
 * Function : FilterData
 * Usage : dataMatrix=FilterData(dataMatrix, cluster, numExperiments, numNodes, ifile);
 * ----------------------
 * This functions filters the data to weed out any expression
 * patterns that are essentially constant.  In the future I will
 * allow the filter criterion to be user defined.  Once it has filtered the data
 * it sets up a new dataMatrix and nameRecArray, then frees the memory associated with the
 * old data structures.
 */

float *FilterData(float *dataMatrix, clusterRec *cluster, int numExperiments, int numNodes, char *ifile){

  float max, min, value;
  float *filteredData;
  int *goodData;
  int gene, numGenes, experiment, filteredGene, ORFLength, nameLength, seen;
  int numGoodGenes=0;
  nameRec *filteredNameRecs;
  FILE *filteredFile;
  char *filteredName;
  char *prefix;

  numGenes=cluster->numGenes;

  goodData=malloc(numGenes*sizeof(int));
  if (goodData==NULL) Error("Not enough memory for good data array");

  for (gene=0; gene<numGenes; gene++){ /* go through each gene */

    experiment=0;
    seen=0; /* haven't seen a good piece of data yet */
    max=min=0;

    while (experiment<numExperiments && IsMissingValue(dataMatrix[gene*numExperiments+experiment])){ /* find first good data point */

      experiment++;

    }

    /* assign first good data point (if one exists) to min and max */

    if (experiment<numExperiments && !IsMissingValue(dataMatrix[gene*numExperiments+experiment])){
      max=min=dataMatrix[gene*numExperiments+experiment]; /* assign max and min to the first good datapoint for the particular gene */
      seen++;
    }

    experiment++;

    /* now check remaing data points (if any) to find overall max and min */
    /* if we go into the loop, we must have seen at least one good data point,
     * hence max and min will have been initialized to that datapoint */

    for (; experiment<numExperiments; experiment++){

      value=dataMatrix[gene*numExperiments+experiment];

      if (IsMissingValue(value)) continue; /* if no data, get the next value */

      seen++; /* record number of good values */

      if (value>max) max=value;
      if (value<min) min=value;

    }

    if (seen<3 || ((max-min)<1)){ /* 2 fold difference between max and min */
      goodData[gene]=0;
    }else{
      goodData[gene]=1;
      numGoodGenes++;
    }

  }

  printf("numGenes: %d, numGoodGenes: %d\n", numGenes, numGoodGenes);

  /* NOTE early return here, if no data to be filtered out */

  if(numGoodGenes==numGenes){

    free(goodData);

    return (dataMatrix);

  }

  if (numGoodGenes==0){
    printf("No genes passed the filtering criteria of varying at least 2-fold across the experiment.\n");
    printf("A Self Organizing Map can therefore not be made.\n");
    printf("Please try with a different dataset\n");
    exit(10); /* error code for nothing passing filtering */
  }

  /* otherwise need to set up new matrix with the filtered data */

  filteredData=malloc((numGoodGenes+numNodes+1)*numExperiments*sizeof(float));
  if (filteredData==NULL) Error("Not enough memory for filtered Data array");

  filteredNameRecs=malloc(numGoodGenes*sizeof(nameRec));
  if (filteredNameRecs==NULL) Error("Not enough memory for filteredNameRecs");
  for(filteredGene=0; filteredGene<numGoodGenes; filteredGene++){
    InitializeArray(&filteredNameRecs[filteredGene]);
  }

  prefix=GetFilePrefix(ifile);

  filteredName=malloc((strlen(prefix)+4)*sizeof(char));
  if (!filteredName) Error("Not enough memory for filtered filename");

  strcpy(filteredName, prefix);

  strcpy(filteredName+strlen(prefix), "fil\0");

  filteredFile=OpenOutFile(filteredName);

  filteredGene=0;

  for (gene=0; gene<numGenes; gene++){

    if (goodData[gene]){

      for (experiment=0; experiment<numExperiments; experiment++){

	filteredData[filteredGene*numExperiments+experiment]=dataMatrix[gene*numExperiments+experiment];

      }

      if (cluster->genes[gene].orf!=NULL){
	ORFLength=strlen(cluster->genes[gene].orf);
	filteredNameRecs[filteredGene].orf=malloc((ORFLength+1)*sizeof(char));
	if (filteredNameRecs[filteredGene].orf==NULL) Error ("Not enough memory for orf name");
	strcpy(filteredNameRecs[filteredGene].orf, cluster->genes[gene].orf);

      }

      if(cluster->genes[gene].name!=NULL){
	nameLength=strlen(cluster->genes[gene].name);
	filteredNameRecs[filteredGene].name=malloc((nameLength+1)*sizeof(char));
	if (filteredNameRecs[filteredGene].name==NULL) Error ("Not enough memory for gene name");
	strcpy(filteredNameRecs[filteredGene].name, cluster->genes[gene].name);

      }

      filteredNameRecs[filteredGene].rowWeight=cluster->genes[gene].rowWeight;

      filteredGene++;

    }else{

      /* print out the gene here that is being filtered out, so there is a record */

      PrintOneLine(cluster, gene, filteredFile, dataMatrix, numExperiments);

    }

  }


  CloseOutputFile(filteredFile, filteredName);
  free(prefix);
  free(filteredName);
  FreeGeneRecords(cluster->genes, numGenes);
  cluster->genes=filteredNameRecs;
  cluster->numGenes=numGoodGenes;
  free(dataMatrix);
  free(goodData);
  return(filteredData);

}


/*
 * Function : InitializeSOM
 * Usage : InitializeSOM(dataMatrix, &cluster, SOMdesign, numExperiments)
 * -------------------------------------------
 * This function initializes the SOM nodes (which are
 * at the end of the dataMatrix) to represent the initially random
 * locations in k-dimensional space (where k is the
 * number of experiments) that the SOM nodes occupy.
 */

void InitializeSOM(float *dataMatrix, clusterRec* cluster, SOM *SOMdesign, int numExperiments){

  int currNode;
  int currDataPoint;
  int matrixOffset;
  int numNodes=SOMdesign->x * SOMdesign->y;
  matrixOffset=cluster->numGenes*numExperiments;

  SeedPartition();

  for (currNode=0; currNode<numNodes; currNode++){

    for (currDataPoint=0; currDataPoint<numExperiments; currDataPoint++){

      /*
       * generate a random datapoint between -1 and +1
       */

      dataMatrix[matrixOffset+currNode*numExperiments+currDataPoint]=((((float)rand())/(float)RAND_MAX)*2)-1;

    }

    /* now make each of the random node into unit vector */

    MakeUnitVector(dataMatrix, currNode, numExperiments, matrixOffset);

  }

}

/*
 * Function : MakeUnitVector
 * Usage : MakeUnitVector(dataMatrix, currNode, numExperiments, matrixOffset);
 * -------------------------------
 * This functions iterates over the data for a node,
 * then makes it into a unit vector, by dividing
 * each value by the sum of the squares.
 */

void MakeUnitVector(float *dataMatrix, int currNode, int numExperiments, int matrixOffset){

  int currDataPoint;
  float currValue=0;
  float nodeLength=0;

  for (currDataPoint=0; currDataPoint<numExperiments; currDataPoint++){

    currValue=dataMatrix[matrixOffset+currNode*numExperiments+currDataPoint];

    nodeLength+=currValue*currValue; /* keep track of the sum of the squares */

  }

  nodeLength=sqrt(nodeLength);

  NormalizeGene(numExperiments, matrixOffset, dataMatrix, currNode, nodeLength);

}

/*
 * Function : OrganizeSOM
 * Usage : OrganizeSOM(cluster, SOMdesign, dataMatrix, eWeights, numExperiments, matrixWidth, ifile)
 * ---------------------
 * This function actually does the work to generate the
 * Self Organizing Map.  It first sets up an array of
 * numbers ranging from zero to numGenes, in random order,
 * to determine the order in which the genes will be sampled.
 * It then determines which node is most similar to that genes
 * (by cacluating a pearson correlation, and adjusts the nodes
 * accordingly.
 */

void OrganizeSOM(clusterRec* cluster, SOM *SOMdesign, float *dataMatrix, float *eWeights, int numExperiments, int matrixWidth, char *ifile){

  int *randomOrder;
  int iteration;
  int node;
  int numNodes;
  int numIterations;
  float pearsonCorrelation;
  int bestNode=-1;
  float bestScore=-1;
  float totalDist;
  float nodeLength;
  int matrixOffset=cluster->numGenes*numExperiments;
  int pickedGene;
  char **evolutionFileNames;

  numNodes=SOMdesign->x * SOMdesign->y;
  numIterations=SOMdesign->iterations;
  totalDist=(float)sqrt(SOMdesign->x*SOMdesign->x + (SOMdesign->y-1)*(SOMdesign->y-1)); /* distance from origin to furthest corner of last node */


  randomOrder=MakeRandomOrder(cluster->numGenes);
  evolutionFileNames=malloc(numNodes*sizeof(char*));
  if (evolutionFileNames==NULL) Error ("Not enough memory for evolution filenames");

  MakeEvolutionFileNames(evolutionFileNames, numNodes, ifile, SOMdesign);

  for (iteration=0; iteration<numIterations; iteration++){

    pickedGene=randomOrder[iteration%(cluster->numGenes)];

    nodeLength=0;

    if (!(iteration%10000)){

      printf("%d\n", iteration);

      fflush(stdout);

      PrintEvolutionFiles(evolutionFileNames, numNodes, dataMatrix, matrixOffset, matrixWidth, iteration);

    }

    /* copy the randomly picked gene's data into the extra row that was allocated in the dataMatrix */

    nodeLength=PutGeneInDataMatrix(matrixWidth, matrixOffset, dataMatrix, numNodes, pickedGene);

    NormalizeGene(matrixWidth, matrixOffset, dataMatrix, numNodes, nodeLength);

    for (node=0; node<numNodes; node++){

      pearsonCorrelation=CalculateCorrelation(cluster->numGenes+numNodes, cluster->numGenes+node, dataMatrix, numExperiments,
					      eWeights, 'G', cluster->numGenes, cluster, matrixWidth);
      if (pearsonCorrelation>bestScore){

	bestScore=pearsonCorrelation;
	bestNode=node;
      }

    }

    AdjustNodes(bestNode, SOMdesign, iteration, numNodes, cluster->numGenes+numNodes, dataMatrix, matrixWidth, numExperiments, cluster->numGenes, totalDist);

    bestScore=-1;
    bestNode=-1;

  }

  for (node=0; node<numNodes;node++){
    free (evolutionFileNames[node]);
  }
  free (evolutionFileNames);
  free(randomOrder);


}

/*
 * Function : MakeEvolutionFileNames
 * Usage : MakeEvolutionFileNames(evolutionFileNames, numNodes, ifile, SOMdesign)
 * -------------------------------------------------------------------
 * This functions make the filenames for the SOM evolution data to be stored in
 */

void MakeEvolutionFileNames(char **fileNames, int numNodes, char *ifile, SOM* SOMdesign){

  char* prefix;
  int i;
  char num[48];
  FILE *current;

  prefix=GetFilePrefix(ifile);

  for (i=0; i<numNodes; i++){

    snprintf(num, sizeof num, "_%d_%d_som%d.evo", SOMdesign->x, SOMdesign->y, i);

    fileNames[i]=malloc((strlen(prefix)+strlen(num)+1)*sizeof(char));

    if (fileNames[i]==NULL) Error("Not enough memory for fileNames[%d]\n", i+1);

    strcpy(fileNames[i], prefix);

    strcpy(fileNames[i]+strlen(prefix)-1, num);

    current=OpenOutFile(fileNames[i]);

    CloseOutputFile(current, fileNames[i]); /* because FOPEN_MAX is set to 32, 1st clear files
				    * then later we will append to them */
  }

  free(prefix);

}

/*
 * Function : MakeRandomOrder
 * Usage : randomOrder = MakeRandomOrder(cluster->numGenes)
 * --------------------------------------------------------
 * This function sets up an array with the index of each gene
 * in random order.  It does this by setting up an array, with
 * each number entered into it in order, then picking a random number
 * in that range, and putting the number at that index at the next
 * available slot in the random number array.  To 'delete' that number from
 * the source array, it simply shifts everything to the left of that
 * number one to the left, and decreases the range in which it is
 * generating random numbers by one.
 */

int *MakeRandomOrder(int numGenes){

  int *numbersToChoose;
  int *randomOrder;
  int i;
  int randNumber;
  int numsLeft=numGenes;

  numbersToChoose=malloc(numGenes*sizeof(int));
  if(numbersToChoose==NULL)Error("Not enought memory for numbersToChoose");
  randomOrder=malloc(numGenes*sizeof(int));
  if(randomOrder==NULL)Error("Not enought memory for randomOrder");

  for (i=0; i<numGenes; i++){

    numbersToChoose[i]=i;

  }

  while (numsLeft>0){

    randNumber=rand()%numsLeft;

    randomOrder[numGenes-numsLeft]=numbersToChoose[randNumber];

    numbersToChoose[randNumber]=numbersToChoose[numsLeft-1]; /* Switch picked number with last number in array */

    numsLeft--;

  }

  free(numbersToChoose);

  return(randomOrder);

}

/* Function : PrintEvolutionFiles
 * Usage : PrintEvolutionFiles(evolutionFiles, numNodes, dataMatrix, matrixOffset, matrixWidth, iteration);
 * -------------------------------------------------------------------------------------------------------
 * This function prints out the data to show the evolution of the SOMs
 */

void PrintEvolutionFiles(char **evolutionFileNames, int numNodes, float *dataMatrix, int matrixOffset, int matrixWidth, int iteration){

  int file, dataPoint;
  FILE *current;

  for(file=0; file<numNodes; file++){

    current=OpenForAppend(evolutionFileNames[file]);

    fprintf(current, "SOM%d\t%d", file, iteration);

    for (dataPoint=0; dataPoint<matrixWidth; dataPoint++){

      if (!IsMissingValue(dataMatrix[matrixOffset+file*matrixWidth+dataPoint])){

	fprintf(current, "\t%f", dataMatrix[matrixOffset+file*matrixWidth+dataPoint]);

      }else{

	fprintf(current, "\t\t");

      }

    }

    fprintf(current, "\n");
    CloseOutputFile(current, evolutionFileNames[file]);

  }

}

/*
 * Function : PutGeneInMatrix
 * Usage : nodeLength=PutGeneInDataMatrix(matrixWidth, matrixOffset, dataMatrix, numNodes, pickedGene);
 * -----------------------------
 * This function copies the data for the randomly picked gene into the last position
 * of the dataMatrix.  It calculates and returns the length of the vector.
 */

float PutGeneInDataMatrix(int matrixWidth, int matrixOffset, float *dataMatrix, int numNodes, int pickedGene){

  int dataPoint;
  float currValue;
  float nodeLength=0;

  for(dataPoint=0; dataPoint<matrixWidth; dataPoint++){

    dataMatrix[matrixOffset+numNodes*matrixWidth+dataPoint]=dataMatrix[pickedGene*matrixWidth+dataPoint];

    currValue=dataMatrix[matrixOffset+numNodes*matrixWidth+dataPoint];

    if (!IsMissingValue(currValue)){

      nodeLength+=currValue*currValue;

    }

  }

  nodeLength=sqrt(nodeLength);

  return nodeLength;

}

/* Function : NormalizeGene
 * Usage : NormalizeGene(matrixWidth, matrixOffset, dataMatrix, numNodes, nodeLength)
 * ------------------------
 * This function normalizes a gene or nodes vector,
 * such that it length is 1, ie it's a unit vector,
 * by dividing each value by the vector length.
 */

void NormalizeGene(int matrixWidth, int matrixOffset, float *dataMatrix, int node, float nodeLength){

  int dataPoint;

  for (dataPoint=0; dataPoint<matrixWidth; dataPoint++){

    if (!IsMissingValue(dataMatrix[matrixOffset+node*matrixWidth+dataPoint])){

      dataMatrix[matrixOffset+node*matrixWidth+dataPoint]/=nodeLength;

    }

  }

}
/*
 * Function : AdjustNodes
 * Usage : AdjustNodes(bestNode, SOMdesign, iteration, numNodes, cluster->numGenes+numNodes, dataMatrix, matrixWidth, numExperiments, cluster->numGenes, totalDist);
 * --------------------------------------------------------------------------------------------------------------------------------------
 * This function adjust the nodes, given the node closest to the
 * datapoint of interest.
 */

void AdjustNodes(int bestNode, SOM *SOMdesign, int iteration, int numNodes, int gene, float *dataMatrix, int matrixWidth, int numExperiments, int numGenes, float totalDist){

  float dist;
  float nodeDist;
  int xj, yj; /* coordinates of best node */
  int xi, yi;
  int k;
  int val;
  float tau;
  int matrixOffset=numGenes*numExperiments;

  xj=bestNode%SOMdesign->x;/* work out x and y coordinates of the best node */
  yj=bestNode/SOMdesign->x;

  /* calculate a distance, based on size of SOM, and iteration we're on */

  dist = (float) (totalDist*(0.75-((0.75*iteration)/SOMdesign->iterations)));

  if(iteration<1000){ /* higher rate of learning during the first 1000 iterations */

    tau = (float)(0.9*(1-iteration/1000));

  }else{

    tau = (float)(0.02*SOMdesign->iterations)/(SOMdesign->iterations+(100*iteration));

  }

  for (k=0; k<numNodes; k++){

    xi=k%SOMdesign->x; /* work out x and y coordinates of the current node */
    yi=k/SOMdesign->x;

    /* calculate Euclidean distance between current node and best node in 2D space */

    nodeDist=sqrt((xi - xj)*(xi-xj) + (yi - yj)*(yi-yj));

    if (nodeDist< dist) { /* if it's closer than a certain distance */

      for (val=0; val<numExperiments; val++){

	if (!IsMissingValue(dataMatrix[gene*matrixWidth+val])){

	  /* move reference vector of node towards gene, one datapoint at a time */

	  dataMatrix[(numGenes+k)*matrixWidth+val] += (float)(tau * (dataMatrix[gene*matrixWidth+val]-dataMatrix[(numGenes+k)*matrixWidth+val]));

	}

      }

    }

    MakeUnitVector(dataMatrix, k, numExperiments, matrixOffset);

  }

}

/*
 * Function : SortSOMData
 * Usage : bestHits=SortSOMData(numExperiments, dataMatrix, cluster->numGenes, numNodes, eWeights, cluster, matrixWidth, ifile, SOMdesign);
 * --------------------------------------------------------------------------------------------------------------------------------------
 * This function generates an array of ints that says which
 * SOM node a gene is closest to.
 */

int *SortSOMData(int numExperiments, float *dataMatrix, int numGenes, int numNodes, float *eWeights, clusterRec *cluster, int matrixWidth, char *ifile, SOM *SOMdesign){

  int *bestHits;
  int gene, node;
  float bestScore;
  float pearsonCorrelation;
  char **correlationFilenames;
  FILE *current;

  correlationFilenames=malloc(numNodes*sizeof(char*));
  if (correlationFilenames==NULL) Error("Not enough room for correlation filenames\n");

  MakeCorrelationFileNames(correlationFilenames, ifile, numNodes, SOMdesign);

  bestHits=malloc(numGenes*sizeof(int));
  if (bestHits==NULL) Error("Not enough memory for bestHits");

  for (gene=0; gene<numGenes; gene++){

    bestScore=-2;

    for (node=0; node<numNodes; node++){

      pearsonCorrelation=CalculateCorrelation(gene, numGenes+node, dataMatrix, numExperiments,
					      eWeights, 'G', numGenes, cluster, matrixWidth);
      if (pearsonCorrelation>bestScore){

	bestScore=pearsonCorrelation;
	bestHits[gene]=node;

      }

    }

    current=OpenForAppend(correlationFilenames[bestHits[gene]]);

    if(cluster->genes[gene].orf!=NULL){

      fprintf(current, "%s", cluster->genes[gene].orf);

    }else{

      fprintf(current, "\t");

    }

    if(cluster->genes[gene].name!=NULL){

      fprintf(current, "\t%s\t%f\n", cluster->genes[gene].name, bestScore);

    }else{

      fprintf(current, "\t\t%f\n", bestScore);

    }

    CloseOutputFile(current, correlationFilenames[bestHits[gene]]);

  }

  for (node=0; node<numNodes; node++){
    free(correlationFilenames[node]);
  }
  free(correlationFilenames);

  return(bestHits);

}

/*
 * Function: MakeCorrelationFileNames
 * Usage : MakeCorrelationFileNames(correlationFilenames, ifile, numNodes, SOMdesign)
 * ----------------------------------------------------------------------------------
 * This function makes the filenames needed to record the correlations that genes have to
 * the node with which they become associated.
 */

void MakeCorrelationFileNames(char **fileNames, char *ifile, int numNodes, SOM *SOMdesign){

  char *prefix;
  int i;
  char num[48];
  FILE *current;

  prefix=GetFilePrefix(ifile);

  for (i=0; i<numNodes; i++){

    snprintf(num, sizeof num, "_%d_%d_som%d.cor", SOMdesign->x, SOMdesign->y, i);

    fileNames[i]=malloc((strlen(prefix)+strlen(num)+1)*sizeof(char));

    if (fileNames[i]==NULL) Error("Not enough memory for fileNames[%d]\n", i+1);

    strcpy(fileNames[i], prefix);

    strcpy(fileNames[i]+strlen(prefix)-1, num);

    current=OpenOutFile(fileNames[i]);

    CloseOutputFile(current, fileNames[i]); /* because FOPEN_MAX is set to 32, 1st clear files
				    * then later we will append to them */
  }

  free(prefix);

}

/*
 * Function : PrintSOMOrganization
 * Usage : PrintSOMOrganization(numNodes, bestHits, numExperiments, experimentNames, cluster, cluster->numGenes, dataMatrix, matrixWidth, ifile, SOMdesign, eWeights);
 * -------------------------------
 * This functions prints out the contents of each SOM,
 * simply in the order that the genes appear in the original dataset.
 * The functions prints out one big file, with the SOMs concatenated,
 * separated by a blank line, and also a separate file for each SOM,
 * which can subsequently be clustered.  The filenames for the each file
 * are passed in in an array, fileNames, with the name of the large file being the
 * first entry.
 */

void PrintSOMOrganization(int numNodes, int *bestHits, int numExperiments, char **experimentNames, clusterRec *cluster, int numGenes, float *dataMatrix, int matrixWidth, char *ifile, SOM *SOMdesign, float *eWeights){

  FILE *current;
  int file;
  int gene;
  char** fileNames;
  int* remember;
  int* numInSOM;
  int num=0;
  float *tempMatrix;
  clusterRec tempCluster;
  int tempMatrixWidth;
  char *cdtFileName;
  char *gtrFileName;
  char *atrFileName;
  int changedUIDstatus=0;

  remember=malloc(numNodes*sizeof(int));
  numInSOM=malloc(numNodes*sizeof(int));
  if (remember==NULL) Error("Not enough memory for 'remember array'\n");
  if (numInSOM==NULL) Error("Not enoght memory for 'numInSOM array'\n");

  fileNames = malloc((numNodes+1)*sizeof(char*));
  if (fileNames==NULL) Error("Not enough memory for filenames");

  MakeSOMFileNames(fileNames, ifile, numNodes, SOMdesign);

  for (file=0; file<numNodes; file++){

    numInSOM[file]=0;

    remember[file]=0;

    for (gene=0; gene<numGenes; gene++){

      if (bestHits[gene]==file){

	numInSOM[file]++;

	remember[file]=1;

      }

    }

  }

  if (gUID){

    gUID=0;
    changedUIDstatus=1;

  }

  for (file=0; file<numNodes; file++){

    if(numInSOM[file]>2){ /* only need to do if have more than 2 genes in a SOM */

      AddHeadersToCluster(&tempCluster, cluster);

      AllocateTempMemory(numInSOM[file], numExperiments, &tempMatrix, &tempMatrixWidth, &tempCluster);

      PopulateTempMemory(file, numExperiments, tempMatrixWidth, &tempCluster, tempMatrix, cluster, bestHits, dataMatrix);

      HierarchicallyCluster(fileNames[file+1], numExperiments, &tempCluster, tempMatrix, eWeights,
			    numInSOM[file], tempMatrixWidth, experimentNames);

      free(tempMatrix);
      FreeCluster(&tempCluster);


    }else{

      MakeFileNames(fileNames[file+1], &gtrFileName, &cdtFileName, &atrFileName);

      current=OpenOutFile(cdtFileName);

      PrintFirstLine(current, numExperiments, experimentNames, cluster, eWeights);

      if (numInSOM[file]){

	for (gene=0; gene<numGenes; gene++){

	  if (bestHits[gene]==file){

	    PrintOneLine(cluster, gene, current, dataMatrix, numExperiments);

	  }

	}

      }

      CloseOutputFile(current, cdtFileName);

      free (cdtFileName);
      free (atrFileName);
      free (gtrFileName);

    }


  }

  if (changedUIDstatus){

    gUID=1;

  }

  PrintSomData(dataMatrix, numNodes, matrixWidth, numGenes, ifile, SOMdesign);
  free(fileNames[0]);
  for(file=1; file<=numNodes; file++){
    if (remember[file-1]) num++;

    free(fileNames[file]);
  }
  printf("%d have hits\n", num);
  free(fileNames);
  free(bestHits);
  free(numInSOM);
  free(remember);

}

/*
 * Function : PrintSomData
 * Usage : PrintSomData(dataMatrix, numNodes, matrixWidth, numGenes, ifile, SOMdesign)
 * ------------------------------------------------------------------------
 * This function print the data from the final SOM nodes to a file.
 */

void PrintSomData(float *dataMatrix, int numNodes, int matrixWidth, int numGenes, char *ifile, SOM *SOMdesign){

  char *prefix;
  char *somFileName;
  FILE *somFile;
  char num[48];
  int i, j;
  int matrixOffset=numGenes*matrixWidth;

  prefix=GetFilePrefix(ifile);

  snprintf(num, sizeof num, "_%d_%d.som", SOMdesign->x, SOMdesign->y);

  somFileName=malloc((strlen(prefix)+strlen(num)+1)*sizeof(char));
  if (!somFileName) Error("Not enough memory for SOM filename");

  strcpy(somFileName, prefix);

  strcpy(somFileName + strlen(prefix)-1, num);

  somFile=OpenOutFile(somFileName);

  for (i=0; i<numNodes; i++){

    fprintf(somFile, "SOM%d\t%d", i, SOMdesign->iterations);

    for	(j=0; j<matrixWidth; j++){

      fprintf(somFile, "\t%.2f", dataMatrix[matrixOffset+i*matrixWidth+j]);

    }

    fprintf(somFile, "\n");

  }

  CloseOutputFile(somFile, somFileName);
  free(prefix);
  free(somFileName);

}


/*
 *
 */

void MakeSOMFileNames(char **fileNames, char *ifile, int numNodes, SOM *SOMdesign){

  char* prefix;
  int i;
  char num[48];

  prefix=GetFilePrefix(ifile);

  fileNames[0]=malloc((strlen(prefix)+4)*sizeof(char)); /* space for the big fileName */
  if (fileNames[0]==NULL) Error("Not enough memory for fileName[0]\n");
  strcpy(fileNames[0], prefix);
  strcpy(fileNames[0]+strlen(prefix), "cdt\0");

  for (i=0; i<numNodes; i++){

    snprintf(num, sizeof num, "_%d_%d_som%d.txt", SOMdesign->x, SOMdesign->y, i);

    fileNames[i+1]=malloc((strlen(prefix)+strlen(num)+1)*sizeof(char));

    if (fileNames[i+1]==NULL) Error("Not enough memory for fileNames[%d]\n", i+1);

    strcpy(fileNames[i+1], prefix);

    strcpy(fileNames[i+1]+strlen(prefix)-1, num);

  }

  free(prefix);

}

/*
 * Function : PrintFirstLine
 * Usage : PrintFirstLine(current, numExperiments, experimentNames, cluster);
 * -------------------------
 * This function prints out the first line of the output files.
 * I put it into a separate function, as it gets used from
 * several places.
 */

void PrintFirstLine(FILE* outfile, int numExperiments, char** experimentNames,
                    clusterRec* cluster, const float *experimentWeights){

  int i;

  fprintf(outfile, "UID\t%s\t%s\tGWEIGHT", cluster->uid, cluster->name);

  for (i=0; i<numExperiments; i++){

    fprintf(outfile, "\t%s", experimentNames[i]);

  }

  fprintf(outfile, "\n");
  PrintExperimentWeights(outfile, numExperiments, experimentWeights, NULL);

}

/*
 * Function : PrintOneLine
 * Usage : PrintOneLine(cluster, gene, current, dataMatrix, numExperiments)
 * --------------------------------------------------------------------
 * This function print out one line from the SOM
 * organized data.
 */

void PrintOneLine(clusterRec *cluster, int geneNumber, FILE *outfile, float *dataMatrix, int matrixWidth){

  int column;
  const nameRec *gene=&cluster->genes[geneNumber];
  fprintf(outfile, "GENE0X\t%s\t%s\t%.9g\t",
      gene->orf ? gene->orf : "", gene->name ? gene->name : "", gene->rowWeight);

  for (column=0; column<matrixWidth; column++){

    if (!IsMissingValue(dataMatrix[geneNumber*matrixWidth+column])){
      fprintf(outfile, "%.2f\t", dataMatrix[geneNumber*matrixWidth+column]);

    }else{
      fprintf(outfile, "\t");
    }
  }

  fprintf(outfile, "\n");

}

/*
 * Function : AllocateTempMemory
 * Usage : AllocateTempMemory(numInSOM[file], numExperiments, &tempMatrix, &tempMatrixWidth, &tempCluster)
 * ---------------------------------------------------------------------------------------------------
 * This function allocates necessary data structures to hierarchically cluster
 * the gene expression data associated with each SOM.
 */


void AllocateTempMemory(int numInSOM, int numExperiments, float **tempMatrix, int *tempMatrixWidth, clusterRec *tempCluster){

  int count;
  size_t rows=2*(size_t)numInSOM-1;
  size_t width=gShouldClusterExperiments ? 2*(size_t)numExperiments-1 : (size_t)numExperiments;
  if (rows>(size_t)INT_MAX/width) Error("Partition expression matrix is too large");

  /* first allocate memory for temporary data */

  tempCluster->numGenes=numInSOM; /* put these in experiment to cut down on number of arguments that need passing */

  if (numExperiments >tempCluster->numGenes && gShouldClusterExperiments){
    (*tempCluster).genes=malloc((2*(numExperiments)-1) * (sizeof(nameRec)));/* allocate the memory for the name records */
  }else{
    (*tempCluster).genes=malloc((2*(tempCluster->numGenes)-1) * (sizeof(nameRec)));/* allocate the memory for the name records */
  }

  if ((*tempCluster).genes==NULL) Error("No memory available for nameRecs");

  /* now initialize the genes array */

  if (numExperiments >tempCluster->numGenes && gShouldClusterExperiments){
    for (count=0; count<2*numExperiments-1; count++){
      InitializeArray(&(tempCluster->genes[count]));
    }
  }else{
    for (count=0; count<2*tempCluster->numGenes-1; count++){
      InitializeArray(&(tempCluster->genes[count]));
    }
  }

  *tempMatrix=malloc(rows*width*sizeof(float));
  *tempMatrixWidth=(int)width;

  if (*tempMatrix==NULL) Error("No memory available for dataMatrix");

}

/*
 * Function : PopulateTempMemory
 * Usage : PopulateTempMemory(file, numExperiments, tempMatrixWidth, &tempCluster, tempMatrix, cluster, bestHits, dataMatrix)
 * ----------------------------------------------------------------------------------------------------------------------
 * This function should populate the temporary data structures
 * with the relevant gene data for clustering.
 */

void PopulateTempMemory(int file, int numExperiments, int tempMatrixWidth, clusterRec *tempCluster, float *tempMatrix, clusterRec *cluster, int *bestHits, float *dataMatrix){

  int gene;
  int row=0;
  int column;
  int ORFLength;
  int nameLength;
  int numGenes=cluster->numGenes;

  for (gene=0; gene<numGenes; gene++){

    if (bestHits[gene]==file){

      for (column=0; column<numExperiments; column++){ /* copy across actual data */

	tempMatrix[row*tempMatrixWidth+column]=dataMatrix[gene*numExperiments+column];

      }

      /* now get gene name stuff */

      if (cluster->genes[gene].orf!=NULL){

	ORFLength=strlen(cluster->genes[gene].orf);
	tempCluster->genes[row].orf=malloc((ORFLength+1)*sizeof(char));
	if (tempCluster->genes[row].orf==NULL) Error ("Not enough memory for orf name");
	strcpy(tempCluster->genes[row].orf, cluster->genes[gene].orf);

      }

      if(cluster->genes[gene].name!=NULL){
	nameLength=strlen(cluster->genes[gene].name);
	tempCluster->genes[row].name=malloc((nameLength+1)*sizeof(char));
	if (tempCluster->genes[row].name==NULL) Error ("Not enough memory for gene name");
	strcpy(tempCluster->genes[row].name, cluster->genes[gene].name);
      }

      tempCluster->genes[row].rowWeight=cluster->genes[gene].rowWeight;

      row++;

    }

  }

}

/*
 * Function : AddHeadersToCluster
 * Usage    : AddHeadersToCluster(&tempCluster, cluster);
 * ------------------------------------------------------
 * This function simply takes two clusterRec's by reference.
 * One is a temp clusterRec, used during SOM or k-means creation,
 * and the other is the clusterRec that was generated during initial
 * reading of the input file
 */

void AddHeadersToCluster(clusterRec *tempCluster, clusterRec *cluster){

    tempCluster->uid = malloc((strlen(cluster->uid) + 1) * sizeof(char));
    if (tempCluster->uid == NULL) Error("Not enough memory for uid.");

    tempCluster->name = malloc((strlen(cluster->name) + 1) * sizeof(char));
    if (tempCluster->name == NULL) Error("Not enough memory for name.");

    strcpy(tempCluster->uid, cluster->uid);
    strcpy(tempCluster->name, cluster->name);

}

/*
 * All Methods below are involved in the generation of k-means clusters
 */

/*
 * Function: KMeansCluster
 * Usage :
 * ------------------------------------------------------------------------------------------------
 * This function handles all the functions and data structures necessary to partition the data
 * into k different clusters, and to then cluster the genes that map to those clusters hierarchically.
 * Want to write an algorithm that will optimize the number of clusters into which the data are split,
 * by looking at average correlation of a gene to it's centroid, using the real data vs using randomized
 * data, and maximizing the difference between them.
 */

void KMeansCluster(float *dataMatrix, clusterRec *cluster, int numExperiments, float *eWeights,
		   char **experimentNames, char *ifile, int k){

  int *centroidAssignments;
  int *numInCentroids;
  int i;

  /* keep a record of to which centroid a gene is assigned */
  centroidAssignments=malloc(cluster->numGenes*sizeof(int));
  if (centroidAssignments==NULL) Error("Not enough memory for cetroidAssignments");
  /* initially assign genes to no centroid (-1) */
  for (i=0; i<cluster->numGenes; i++){
    centroidAssignments[i]=-1;
  }

  numInCentroids=malloc(k*sizeof(int));
  if (numInCentroids==NULL) Error("Not enough memory for centroid assignments");

  MakeRandomSeeds(dataMatrix, cluster, numExperiments, k);

  MakeClusters(dataMatrix, cluster, numExperiments, k, centroidAssignments, eWeights, numInCentroids);

  OrganizeKClusters(centroidAssignments, numInCentroids, numExperiments, experimentNames, cluster,
		    cluster->numGenes, dataMatrix, ifile, k, eWeights);

  free (numInCentroids);
  free (centroidAssignments);

}

/*
 * Function : MakeRandomSeeds
 * Usage :
 * -------------------------------------------------------------------------------------
 * This function sets up random centroids to begin the clustering process with
 */

void MakeRandomSeeds(float *dataMatrix, clusterRec* cluster, int numExperiments, int k){

  int currCentroid;
  int currDataPoint;
  int matrixOffset;
  matrixOffset=cluster->numGenes*numExperiments;

  SeedPartition();

  for (currCentroid=0; currCentroid<k; currCentroid++){

    for (currDataPoint=0; currDataPoint<numExperiments; currDataPoint++){

      /*
       * generate a random datapoint between -1 and +1
       */

      dataMatrix[matrixOffset+currCentroid*numExperiments+currDataPoint]=((((float)rand())/(float)RAND_MAX)*2)-1;

    }

  }

}

static int HasComparableValues(const float *profile, const float *centroid,
    const float *weights, int length){
  int column;
  for (column=0; column<length; ++column){
    if (weights[column]>0 && !IsMissingValue(profile[column]) &&
        !IsMissingValue(centroid[column])) return 1;
  }
  return 0;
}

static void AssignGenesToCentroids(float *matrix, clusterRec *cluster, int experiments,
    int k, float *weights, const int *previous, int *assignments, int *sizes, float *fit){
  int gene, centroid;
  memset(sizes, 0, (size_t)k*sizeof *sizes);
  for (gene=0; gene<cluster->numGenes; ++gene){
    int best=previous[gene]>=0 ? previous[gene] : 0;
    float bestScore=-INFINITY;
    for (centroid=0; centroid<k; ++centroid){
      int centroidRow=cluster->numGenes+centroid;
      float score;
      if (!HasComparableValues(matrix+gene*experiments, matrix+centroidRow*experiments,
          weights, experiments)) continue;
      score=CalculateCorrelation(gene, centroidRow, matrix, experiments, weights, 'G',
          cluster->numGenes, cluster, experiments);
      if (score>bestScore || (score==bestScore && centroid==previous[gene])){
        best=centroid;
        bestScore=score;
      }
    }
    assignments[gene]=best;
    fit[gene]=bestScore;
    ++sizes[best];
  }
}

static void FillEmptyClusters(int k, int genes, int *assignments, int *sizes, const float *fit){
  int empty;
  for (empty=0; empty<k; ++empty){
    int gene, donor=-1;
    if (sizes[empty]) continue;
    for (gene=0; gene<genes; ++gene){
      if (sizes[assignments[gene]]>1 && (donor<0 || fit[gene]<fit[donor])) donor=gene;
    }
    if (donor<0) Error("Could not fill empty k-means cluster %d", empty+1);
    --sizes[assignments[donor]];
    assignments[donor]=empty;
    ++sizes[empty];
  }
}

void MakeClusters(float *matrix, clusterRec *cluster, int experiments, int k,
    int *assignments, float *weights, int *sizes){
  enum { MAX_KMEANS_ITERATIONS=1000 };
  size_t assignmentBytes=(size_t)cluster->numGenes*sizeof *assignments;
  int *next=malloc(assignmentBytes);
  float *fit=malloc((size_t)cluster->numGenes*sizeof *fit);
  int iteration;
  if (!next || !fit) Error("Not enough memory for k-means assignments");
  for (iteration=1; iteration<=MAX_KMEANS_ITERATIONS; ++iteration){
    printf("Assigning Genes to Centroids: iteration %d\n", iteration);
    AssignGenesToCentroids(matrix, cluster, experiments, k, weights, assignments, next, sizes, fit);
    FillEmptyClusters(k, cluster->numGenes, next, sizes, fit);
    if (!memcmp(assignments, next, assignmentBytes)){
      free(fit);
      free(next);
      puts("Converged");
      return;
    }
    memcpy(assignments, next, assignmentBytes);
    CalculateCentroids(matrix, cluster, experiments, k, assignments);
  }
  free(fit);
  free(next);
  Error("K-means did not converge after %d iterations", MAX_KMEANS_ITERATIONS);
}

/*
 * Function : CalculateCentroids
 * Usage :
 * ----------------------------------------------------------------------------------------
 * Given the centroids to which each gene has been assigned, and the data for those genes,
 * this function calculates new centroids.
 */

void CalculateCentroids(float *dataMatrix, clusterRec *cluster, int numExperiments, int k, int *centroidAssignments){

  int centroid;
  int gene;
  int i;
  float *total;
  int *numPoints;
  int matrixOffset;

  matrixOffset=cluster->numGenes*numExperiments;

  total=malloc(numExperiments*sizeof(float));
  if (total==NULL) Error ("Not enough memory for total\n");

  numPoints=malloc(numExperiments*sizeof(int));
  if (numPoints==NULL) Error("Not enough room for numPoints\n");


  for (centroid=0; centroid<k; centroid++){ /* look at each centroid */

    /* initialize the arrays keeping track of the data contributing to the new centroids */

    for (i=0; i<numExperiments; i++){
      total[i]=0;
      numPoints[i]=0;
    }

    for(gene=0; gene<cluster->numGenes; gene++){ /* compare it to each gene's assignment */

      if (centroidAssignments[gene]==centroid){ /* if they're the same */

	for (i=0; i<numExperiments; i++){ /* add in the data */

	if (!IsMissingValue(dataMatrix[gene*numExperiments+i])){

	    total[i]+=dataMatrix[gene*numExperiments+i];
	    numPoints[i]++;

	  }

	}

      }

    }

    /* now calculate new centroid data */

    for (i=0; i<numExperiments; i++){

      if (numPoints[i]){

	dataMatrix[matrixOffset+centroid*numExperiments+i]=total[i]/numPoints[i];

      }else{ /* pretty unlikely, but nevertheless */

	dataMatrix[matrixOffset+centroid*numExperiments+i]=MissingValue();

      }

    }

  }

  free(total);
  free(numPoints);

}

/*
 * Function : OrganizeKClusters
 * Usage :
 * -------------------------------------------------------
 * This function takes the data that indicates to which centroid
 * each gene is most similar to, to set-up structures to send to
 * the HierarchicallyCluster function.
 * Note this is almost identical to the code in PrintSOMOrganization,
 * and should be effectively consolidated.
 */

void OrganizeKClusters(int *centroidAssignments, int *numInCentroid, int numExperiments, char **experimentNames,
		       clusterRec *cluster, int numGenes, float *dataMatrix, char *ifile, int k, float *eWeights){

  FILE *current;
  int centroid;
  float *tempMatrix;
  clusterRec tempCluster;
  int tempMatrixWidth;
  int gene;
  char** fileNames;
  char *cdtFileName;
  char *gtrFileName;
  char *atrFileName;
  int savedUID=gUID;

  fileNames = malloc(k*sizeof(char*));
  if (fileNames==NULL) Error("Not enough memory for filenames");

  MakeKMeansFileNames(fileNames, ifile, k);
  gUID=0;

  for (centroid=0; centroid<k; centroid++){

    if(numInCentroid[centroid]>2){ /* only need to do if have more than 2 genes in a SOM */

      AddHeadersToCluster(&tempCluster, cluster);

      AllocateTempMemory(numInCentroid[centroid], numExperiments, &tempMatrix, &tempMatrixWidth, &tempCluster);

      PopulateTempMemory(centroid, numExperiments, tempMatrixWidth, &tempCluster, tempMatrix, cluster, centroidAssignments, dataMatrix);

      HierarchicallyCluster(fileNames[centroid], numExperiments, &tempCluster, tempMatrix, eWeights,
			    numInCentroid[centroid], tempMatrixWidth, experimentNames);

      free(tempMatrix);
      FreeCluster(&tempCluster);

    }else{

      MakeFileNames(fileNames[centroid], &gtrFileName, &cdtFileName, &atrFileName);

      current=OpenOutFile(cdtFileName);

      PrintFirstLine(current, numExperiments, experimentNames, cluster, eWeights);

      if (numInCentroid[centroid]){

	for (gene=0; gene<numGenes; gene++){

	  if (centroidAssignments[gene]==centroid){

	    PrintOneLine(cluster, gene, current, dataMatrix, numExperiments);

	  }

	}

      }

      CloseOutputFile(current, cdtFileName);

      free (cdtFileName);
      free (atrFileName);
      free (gtrFileName);

    }

  }

  for(centroid=0; centroid<k; centroid++){
    free(fileNames[centroid]);
  }
  free(fileNames);
  gUID=savedUID;

}

 /*
  * Function : MakeKMeansFileNames
  * Usage :
  * ------------------------------
  * This function makes the filenames used for the clustered k-means files
  */

void MakeKMeansFileNames(char **fileNames, char *ifile, int k){

  char* prefix;
  int i;
  char num[48];

  prefix=GetFilePrefix(ifile);

  for (i=0; i<k; i++){

    snprintf(num, sizeof num, "_%d_k%d.txt", k, i);

    fileNames[i]=malloc((strlen(prefix)+strlen(num)+1)*sizeof(char));

    if (fileNames[i]==NULL) Error("Not enough memory for fileNames[%d]\n", i+1);

    strcpy(fileNames[i], prefix);

    strcpy(fileNames[i]+strlen(prefix)-1, num);

  }

  free(prefix);

}

/*
 * Function : LogTransformData
 * Usage : LogTransformData(dataMatrix, numGenes, numExperiments)
 * --------------------------------------------------------------
 * This function transforms all the data in the dataMatrix into
 * into log base2
 */

void LogTransformData(float *dataMatrix, int numGenes, int numExperiments, int matrixWidth){

  int gene;
  int experiment;
  float log2=log(2);

  printf("Log Transforming Data\n");

  for (experiment=0; experiment<numExperiments; experiment++){

    for (gene=0; gene<numGenes; gene++){

      if (!IsMissingValue(dataMatrix[gene*matrixWidth+experiment])){

	if (dataMatrix[gene*matrixWidth+experiment]<=0){

	  Error("There's is a value in gene %d, experiment %d, at or below zero, that can't be logged", gene, experiment);

	}else{

	  dataMatrix[gene*matrixWidth+experiment]=log(dataMatrix[gene*matrixWidth+experiment])/log2;

	}

      }

    }

  }

}
