#include "cluster.h"
#include <float.h>

#ifdef XCLUSTER_PROFILE_MERGES
#include <stdint.h>

static struct {
  double select, join, upkeep, sampledScore, sampledRefill;
  uint64_t newPairs, refillPairs, refills, scoreSamples, refillSamples;
} mergeProfile;

static double ProfileTime(void){
  struct timespec now;
  clock_gettime(CLOCK_MONOTONIC, &now);
  return (double)now.tv_sec + (double)now.tv_nsec / 1e9;
}

static void ProfileMergeEdge(double *stage, double *start){
  double now=ProfileTime();
  *stage+=now-*start;
  *start=now;
}

static float ProfileCorrelation(int left, int right, float *matrix, int experiments,
    float *weights, char type, clusterRec *cluster, int width, int refill){
  uint64_t *calls=refill ? &mergeProfile.refillPairs : &mergeProfile.newPairs;
  float score;
  if ((++*calls & 63)!=0)
    return CalculateCorrelation(left, right, matrix, experiments, weights, type,
        cluster->numGenes, cluster, width);
  double start=ProfileTime();
  score=CalculateCorrelation(left, right, matrix, experiments, weights, type,
      cluster->numGenes, cluster, width);
  if (refill){
    ++mergeProfile.refillSamples;
    ProfileMergeEdge(&mergeProfile.sampledRefill, &start);
  }else{
    ++mergeProfile.scoreSamples;
    ProfileMergeEdge(&mergeProfile.sampledScore, &start);
  }
  return score;
}

static void PrintMergeProfile(char type){
  fprintf(stderr,
      "merge profile %c: select %.6fs, join %.6fs, upkeep %.6fs\n"
      "merge profile %c: %llu new pairs (%.6fs sampled across %llu), "
      "%llu refill pairs (%.6fs sampled across %llu), %llu refills\n",
      type, mergeProfile.select, mergeProfile.join, mergeProfile.upkeep, type,
      (unsigned long long)mergeProfile.newPairs, mergeProfile.sampledScore,
      (unsigned long long)mergeProfile.scoreSamples,
      (unsigned long long)mergeProfile.refillPairs, mergeProfile.sampledRefill,
      (unsigned long long)mergeProfile.refillSamples, (unsigned long long)mergeProfile.refills);
  memset(&mergeProfile, 0, sizeof mergeProfile);
}

#define MERGE_START() double mergeStart=ProfileTime()
#define MERGE_EDGE(stage) ProfileMergeEdge(&mergeProfile.stage, &mergeStart)
#define MERGE_REFILL() (++mergeProfile.refills)
#define MERGE_REPORT(type) PrintMergeProfile(type)
#define MERGE_SCORE(left, right, matrix, experiments, weights, type, cluster, width, refill) \
  ProfileCorrelation(left, right, matrix, experiments, weights, type, cluster, width, refill)
#else
#define MERGE_START() ((void)0)
#define MERGE_EDGE(stage) ((void)0)
#define MERGE_REFILL() ((void)0)
#define MERGE_REPORT(type) ((void)0)
#define MERGE_SCORE(left, right, matrix, experiments, weights, type, cluster, width, refill) \
  CalculateCorrelation(left, right, matrix, experiments, weights, type, \
      (cluster)->numGenes, cluster, width)
#endif

/*
 * Function : HierarchicallyCluster
 * Usage : HierarchicallyCluster(ifile, numExperiments, &cluster, dataMatrix, eWeights, numLines, matrixWidth, experimentNames)
 * -----------------------------------------------------------------------------------------------------------------------------
 * This functions handles all the necessary calls that
 * are required to make a hierarchical cluster.
 */

void HierarchicallyCluster(char *ifile, int numExperiments, clusterRec *cluster, float *dataMatrix, float *eWeights,
			   int numLines, int matrixWidth, char **experimentNames){

  char *gtrFileName;
  char *cdtFileName;
  char *atrFileName;
  nodeRec *arrayRecArray=NULL;
  nodeRec *nodeRecArray=NULL;
  int *experimentOrder;
  int i;
  int index=0;
  int experimentsWereClustered=0;

  experimentOrder=malloc(numExperiments*sizeof(int));
  if (experimentOrder==NULL) Error("Not enough memory available for experimentOrder");
  /* initialize experimentOrder to default values */
  for (i=0; i<numExperiments; i++){
    experimentOrder[i]=i;
  }

  MakeFileNames(ifile, &gtrFileName, &cdtFileName, &atrFileName);
  CheckNewOutputFile(cdtFileName);
  if (gShouldClusterGenes && cluster->numGenes>1) CheckNewOutputFile(gtrFileName);
  if (gShouldClusterExperiments && numExperiments>1) CheckNewOutputFile(atrFileName);

  if (gShouldClusterGenes){
    if (cluster->numGenes > 1){ /* can't cluster if they only have one gene */
    nodeRecArray=malloc((cluster->numGenes-1)*sizeof(nodeRec));
    if (nodeRecArray==NULL) Error("Not enough memory for the nodeRec array");
    /*PrintData(dataMatrix, numExperiments, numLines, &cluster, eWeights, matrixWidth);*/

    MakeCorrelations(cluster, dataMatrix, numExperiments, eWeights, numLines, 'G', matrixWidth);
    /*PrintCorrelations(cluster);*/

    ClusterNodes(cluster, dataMatrix, numExperiments, eWeights, nodeRecArray, gtrFileName, matrixWidth);
    }else{
      printf("There was not enough genes for them to be clustered, so gene clustering will not be done.\n");
      gShouldClusterGenes = 0;
    }
  }

  if (gShouldClusterExperiments){
    if (numExperiments > 1){ /* Can't cluster if they have only onne experiment */
      for (i=0; i<numExperiments*2-1; i++){
	cluster->genes[i].joined=0;
      }
      MakeCorrelations(cluster, dataMatrix, numExperiments, eWeights, numExperiments, 'E', matrixWidth);
      printf("Clustering Experiments\n");
      fflush(stdout);
      arrayRecArray=malloc((numExperiments-1)*sizeof(nodeRec));
      if (arrayRecArray==NULL) Error("Not enough memory for the arrayRecArray");
      ClusterExperiments(cluster, dataMatrix, numExperiments, eWeights, arrayRecArray, atrFileName, matrixWidth);
      ChangeExperimentOrder(experimentOrder, &(arrayRecArray[numExperiments-2]), &index);
      printf("Done Clustering Experiments\n");
      fflush(stdout);
      experimentsWereClustered=1;
      FreeNodeRecArray(arrayRecArray, numExperiments);
    }else{
      printf("There were not enough experiments to be clustered, so experiment clustering will not be done.\n");
      gShouldClusterExperiments = 0;
    }
  }


  PrintCDTFile(cluster, dataMatrix, numExperiments, nodeRecArray, experimentNames, experimentOrder,
      cdtFileName, matrixWidth, experimentsWereClustered, eWeights);

  /* now clean up memory */
  free (cdtFileName);
  free (atrFileName);
  free (gtrFileName);
  free (experimentOrder);

  if (gShouldClusterGenes){
    FreeNodeRecArray(nodeRecArray, numLines);
  }

}




/*
 * Function: CheckToInsert
 * Usage: CheckToInsert(cluster, geneCounter, comparedToCounter, pearsonCorrelation);
 * -------------------------------------------------------------------------------------
 * This function checks whether a correlation that was just made is
 * worthy of insertion into a list of correlations, based on it's value.
 * if so it makes a new record, which contains a number that indicates
 * the gene to which the geneCounter gene is correlated to, then calls
 * a function to insert it.  It will also check whether there are enough
 * correlations already in the list, and delete the lowest one if appropriate.
 */

void CheckToInsert(clusterRec *cluster, int geneCounter, int comparedToCounter, float pearsonCorrelation){

  correlationRec *newOne;

  if ((cluster->genes[geneCounter].last==NULL)||
      (pearsonCorrelation > cluster->genes[geneCounter].last->corr)){

    if (cluster->genes[geneCounter].numCorrelations==MAXBESTCORRELATIONS){

      cluster->genes[geneCounter].last->corr=pearsonCorrelation;
      cluster->genes[geneCounter].last->ORFnumber=comparedToCounter;

      cluster->genes[geneCounter].last=SwitchLast(&(cluster->genes[geneCounter].first), cluster->genes[geneCounter].last);
    }else{

      newOne=MakeNewRecord(pearsonCorrelation, comparedToCounter);

      InsertSorted(&(cluster->genes[geneCounter].first), newOne);

      if (newOne->next==NULL){
	cluster->genes[geneCounter].last=newOne;
      }

      ++cluster->genes[geneCounter].numCorrelations;

    }
  }

}

/*
 * Function: SwitchLast
 */

correlationRec *SwitchLast(correlationRec **list, correlationRec* newOne){
  correlationRec *curr, *prev;
  prev=NULL;

  for (curr=*list; curr->next!=NULL; curr=curr->next){
    if (curr->corr<newOne->corr) break; /* We passed it, so now want to insert here */
    prev=curr;
  }

  /* now curr points to the entry to delete (we already actually knew this)
   * and prev points to the entry that will now be the end of the list
   */

  newOne->next=curr;

  if (prev!=NULL){
    prev->next=newOne;
  }else{
    *list=newOne;
  }

  for(;curr->next!=newOne;curr=curr->next){}

  curr->next=NULL;
  return curr;

}

/*
 * Function: MakeNewRecord
 * Usage: MakeNewRecord(pearsonCorrelation, comparedToCounter)
 * -----------------------------------------------------------
 * This function allocates space for a new correlationRec
 * and initializes its fields
 */
correlationRec *MakeNewRecord(double correlation, int geneNumber){

  correlationRec *newOne;
  newOne=malloc(sizeof(correlationRec));
  if (newOne==NULL) Error("Not enough memory available for a new correlationRec");
  newOne->corr=correlation;
  newOne->ORFnumber=geneNumber;
  newOne->next=NULL;
  return (newOne);

}
/*
 * Function: InsertSorted
 * Usage: InsertSorted(&(cluster->genes[geneCounter]), cp)
 * ----------------------------------------------------------
 * This function will insert a correlationRec in order (with
 * respect to the value of the correlation it contains).  It
 * handles the special case of their being no previous correlationRecs
 * in the list.  This is why the list has to be passed in as a double
 * pointer.
 */

void InsertSorted(correlationRec **list, correlationRec *newOne){

  correlationRec *prev, *curr;
  prev=NULL;
  for (curr=*list; curr!=NULL; curr=curr->next){
    if (curr->corr<newOne->corr) break; /* We passed it, so now want to insert here */
    prev=curr;
  }

  /* now, "prev" points to the one before where the newOne will be inserted,
     next "curr" points to the one after */

  newOne->next=curr;

  if (prev !=NULL){
    prev->next=newOne;
  }else{
    *list = newOne;
  }

}

/*
 * Function: DeleteLast
 * Usage: cluster->genes[geneCounter].last=DeleteLast(cluster->genes[geneCounter].first)
 * -------------------------------------------------------
 * This function is invoked when the last correlation in a list is to a gene
 * that has just been joined into a node.  Hence the correlationRec associated
 * with that correlation is deleted, and the one in the list previous to it
 * is returned as now being at the end of the list.
 */

correlationRec *DeleteLast(correlationRec **list){
  correlationRec *curr, *prev;
  prev=NULL;

  for (curr=*list; curr->next!=NULL; curr=curr->next){
    prev=curr;
  }

  /* now curr points to the entry to delete (we already actually knew this)
   * and prev points to the entry that will now be the end of the list
   */

  prev->next=NULL;
  free (curr);
  return prev;

}

/* Function: ClusterNodes
 * Usage: ClusterNodes(&cluster, dataMatrix, numExperiments, eWeights, nodeRecArray)
 * ----------------------------------------------------------------
 * This function takes the initial correlations and uses them to start
 * making nodes.  As each new node is made, a list of correlations associated
 * with it are generated.  Correlations are only generated against genes or nodes
 * that are 'still in play', ie that have not themselves been assimilated
 * into larger nodes. In addition as each node or gene is assimilated into a
 * larger node, the correlations that did exist for that node or gene are deleted from
 * every linked list of correlations.  This allows the program to track whether
 * the linked list of correlations for any node or gene ever reaches zero length.
 * If that case does arise, then correlations for that node or gene will be
 * recalculated.
 */

void ClusterNodes(clusterRec *cluster, float *dataMatrix, int numExperiments, float *eWeights, nodeRec *nodeRecArray, char *gtrFileName, int matrixWidth){

  int nodeCounter; /* need to make numGenes-1 nodes in total */
  int node1, node2, count;
  FILE *gtrFile;
  float pearsonCorrelation;
  int column;
  int numAfterWhichToPrint=1+400000/cluster->numGenes;

  printf("Clustering genes\n");
  fflush(stdout);

  gtrFile=OpenOutFile(gtrFileName);

  for (nodeCounter=1; nodeCounter<cluster->numGenes; nodeCounter++){

    /* allocate space for both dataWeight and summedData arrays */

    nodeRecArray[nodeCounter-1].summedData=malloc(numExperiments*sizeof(float));
    nodeRecArray[nodeCounter-1].dataWeights=malloc(numExperiments*sizeof(float));
    if (nodeRecArray[nodeCounter-1].summedData==NULL) Error("Not Enough Memory for summedData");
    if (nodeRecArray[nodeCounter-1].dataWeights==NULL) Error("Not Enough Memory for dataWeights");

    /* initialize arrays to zeros */
    for (column=0; column<numExperiments; column++){

      nodeRecArray[nodeCounter-1].summedData[column]=0.0;
      nodeRecArray[nodeCounter-1].dataWeights[column]=0.0;
    }

    MERGE_START();
    FindMaxCorrelation(cluster, &node1, &node2, nodeCounter, cluster->numGenes);
    MERGE_EDGE(select);

    if (!(nodeCounter%numAfterWhichToPrint)){
      printf("%d\n", nodeCounter);
      fflush(stdout);
    }
    JoinNodes(node1, node2, numExperiments, dataMatrix, cluster, nodeCounter, nodeRecArray,
	      eWeights, matrixWidth, cluster->numGenes, 'G', numExperiments);
    MERGE_EDGE(join);

    /* mark the old nodes as joined, and free their associated memory */

    cluster->genes[node1].joined=1;
    cluster->genes[node2].joined=1;

    FreeCorrelations(&(cluster->genes[node1].first));
    FreeCorrelations(&(cluster->genes[node2].first));
    cluster->genes[node1].first=NULL;
    cluster->genes[node2].first=NULL;
    cluster->genes[node1].last=NULL;
    cluster->genes[node2].last=NULL;
    cluster->genes[node1].numCorrelations=0;
    cluster->genes[node2].numCorrelations=0;


    /* Now calculate correlations for the new node and add them in to the linked lists.
     * At the same time go through all linked lists and delete correlations to the nodes that have now
     * been joined.  Whilst going through, need to check whether any have no correlations left.
     */

    for (count=0; count<(cluster->numGenes+nodeCounter-1); count++){

      if (!(cluster->genes[count].joined)){

	pearsonCorrelation=MERGE_SCORE(count, cluster->numGenes+nodeCounter-1, dataMatrix,
	    numExperiments, eWeights, 'G', cluster, matrixWidth, 0);
	CheckToInsert(cluster, count, (cluster->numGenes+nodeCounter-1), pearsonCorrelation);

	if (cluster->genes[count].last->ORFnumber==node1 && cluster->genes[count].first->ORFnumber!=node1){
	  cluster->genes[count].last=DeleteLast(&(cluster->genes[count].first));
	  cluster->genes[count].numCorrelations--;
	  /* need to put in code to check if more correlations need to be calculated? */
	}else{
	  DeleteOldNodesFromLists(cluster, &(cluster->genes[count].first), node1, &(cluster->genes[count].numCorrelations), nodeCounter, dataMatrix, numExperiments, eWeights, count, matrixWidth, 'G', cluster->numGenes);
	}

	if(cluster->genes[count].last->ORFnumber==node2 && cluster->genes[count].first->ORFnumber!=node2){
	  cluster->genes[count].last=DeleteLast(&(cluster->genes[count].first));
	  cluster->genes[count].numCorrelations--;
	}else{
	  DeleteOldNodesFromLists(cluster, &(cluster->genes[count].first), node2, &(cluster->genes[count].numCorrelations), nodeCounter, dataMatrix, numExperiments, eWeights, count, matrixWidth, 'G', cluster->numGenes);
	}
      }
    }

    MERGE_EDGE(upkeep);
  }
  MERGE_REPORT('G');

  free(nodeRecArray[nodeCounter-2].summedData);
  free(nodeRecArray[nodeCounter-2].dataWeights);

  PrintTreeFile(nodeRecArray, gtrFile, 'G', cluster->numGenes-1);

  CloseOutputFile(gtrFile, gtrFileName);

  printf("Done clustering genes\n");
  fflush(stdout);


}

/*
 * Function: FindMaxCorrelation
 * Usage: FindMaxCorrelation(cluster, &node1, &node2, nodeCounter)
 * -----------------------------------------------------
 * This function looks at the first entry in all of the linked
 * lists, and keeps track of the maximum, and the nodes/genes
 * that were responsible for generating that correlation.
 * It has no return value, because the calling function passed in
 * by reference two variables where the identity of those nodes
 * can be stored.
 */

void FindMaxCorrelation(clusterRec *cluster, int *node1, int *node2, int nodeCounter, int maxNumber){

  int count, bestLeft=-1, bestRight=-1;
  double max=-DBL_MAX;

  for (count=0; count<maxNumber+nodeCounter-2; count++){

    const correlationRec *candidate=cluster->genes[count].first;
    if (!cluster->genes[count].joined && candidate && isfinite(candidate->corr) && candidate->corr>max){
      max=candidate->corr;
      bestLeft=count;
      bestRight=candidate->ORFnumber;
    }
  }
  if (bestLeft<0) Error("No finite score found for merge %d", nodeCounter);
  *node1=bestLeft;
  *node2=bestRight;
}

/* Function: JoinNodes
 * Usage: JoinNodes(node1, node2, numExperiments, dataMatrix, cluster, nodeCounter, nodeRecArray, eWeights)
 * -----------------------------------------------------------------------------------------------------------------
 * This function takes two nodes (or genes) and joins them.
 * In doing so it creates a new expression data series to correspond
 * to the joined node, which is calculated from the genes underlying
 * the node.  It also creates a new nodeRec, which contains pointers
 * to the underlying nodes to create the new node.  In addition,
 * when it joins two nodes, or a node and a gene, it calculates the
 * highest correlation that exists when making pairwise comparisons
 * of the outside members of the nodes, or the outside members of a
 * node and a single gene.  It uses this information to ensure that
 * the most highly correlated outside members of nodes are placed
 * adjacent to each other in the cluster as it is built.  The way
 * in which this is accomplished is to have a recursive algorithm
 * that can go reverse the order of all the leaves in a tree, by
 * switching every left and right pointer in each nodeRec.
 */

static void DoNode(int node, float *dataMatrix, nodeRec *nodeRecArray, int nodeCounter,
    int matrixWidth, int maxNumber, int numDataPoints, char type);

void JoinNodes(int node1, int node2, int numExperiments, float *dataMatrix, clusterRec *cluster,
	       int nodeCounter, nodeRec *recArray, float *eWeights,
	       int matrixWidth, int maxNumber, char type, int numDataPoints){

  int dataPoint;

  /* hook up nodes in a nodeRec */

  HookUp(node1, 'l', recArray, nodeCounter, maxNumber);
  HookUp(node2, 'r', recArray, nodeCounter, maxNumber);

  /* put in correlation */

  recArray[nodeCounter-1].joiningCorr=cluster->genes[node1].first->corr;

  /* check whether node(s) need to be reversed to bring together most similar correlations */

  if (node1>=maxNumber&&node2>=maxNumber){

    ReverseIfNecessary(&(recArray[nodeCounter-1]), BOTH, dataMatrix, numExperiments, eWeights, cluster, matrixWidth, type);

  }else if (node1>=maxNumber){

    ReverseIfNecessary(&(recArray[nodeCounter-1]), LEFT, dataMatrix, numExperiments, eWeights, cluster, matrixWidth, type);

  }else if (node2>=maxNumber){

    ReverseIfNecessary(&(recArray[nodeCounter-1]), RIGHT, dataMatrix, numExperiments, eWeights, cluster, matrixWidth, type);

  }

  /* now add data from each node to be joined to the arrays */
  DoNode(node1, dataMatrix, recArray, nodeCounter, matrixWidth, maxNumber, numDataPoints, type);
  DoNode(node2, dataMatrix, recArray, nodeCounter, matrixWidth, maxNumber, numDataPoints, type);

  /* and then calculate the profile for the new node	*/
  for (dataPoint=0; dataPoint<numDataPoints; dataPoint++){
    if (recArray[nodeCounter-1].dataWeights[dataPoint]){
      float average=recArray[nodeCounter-1].summedData[dataPoint]/recArray[nodeCounter-1].dataWeights[dataPoint];
      if (!isfinite(average)) Error("Centroid sum exceeded the floating-point range at merge %d", nodeCounter);
      switch (type){
      case 'G':
	dataMatrix[(maxNumber+nodeCounter-1)*matrixWidth+dataPoint]=average;
	break;
      case 'E':
	dataMatrix[dataPoint*matrixWidth+nodeCounter-1+maxNumber]=average;
	break;
      }
    }else{
      switch (type){
      case 'G':
	dataMatrix[(maxNumber+nodeCounter-1)*matrixWidth+dataPoint]=MissingValue();
	break;
      case 'E':
	dataMatrix[dataPoint*matrixWidth+nodeCounter-1+maxNumber]=MissingValue();
	break;
      }
    }
  }

}

/*
 * Function: DoNode
 * Usage: DoNode(node1, numExperiments, *dataMatrix, *cluster,  summedData, dataWeights, nodeRecArray)
 * -------------------------------------------------------------------
 * This function iterates over all the genes that constitue a node, and uses
 * the data that are pertinent to those genes to build a summed profile for the
 * those genes.  This is a slightly wasteful way to calculate compound nodes,
 * and it could be done more quickly, simply using the expression profile for the
 * node that has already been generated.  However I am initially opting for this
 * somewhat overkill method to prevent overweighting of some datapoints, which occurs
 * when a compound node contains datapoints that were calculated from less datapoints than
 * there are genes contributing to the whole node.  If the time hit is large, then
 * I can change to do it the quicker, though less accurate way.
 */

static void AddInSingleData(int node, float *dataMatrix, nodeRec *recArray, int nodeCounter,
    int matrixWidth, int numDataPoints, char type);

static void DoNode(int node, float *dataMatrix, nodeRec *nodeRecArray, int nodeCounter, int matrixWidth, int maxNumber, int numDataPoints, char type){

  if (node < maxNumber){ /* if the node is a single gene/experiment */

    AddInSingleData(node, dataMatrix, nodeRecArray, nodeCounter, matrixWidth, numDataPoints, type);

  }else{ /* otherwise it's a compound node */

    AddInNodeData(node, nodeRecArray, nodeCounter, maxNumber, numDataPoints);
  }

}

/*
 * Function: AddInSingleData
 * Usage: AddInSingleData(node, numExperiments, dataMatrix, summedData, dataWeights)
 * -----------------------------------------------------------------------
 * This simple function processes the data for a single gene/experiment by adding it
 * to the values already stored in the summedData array, and incrementing
 * the dataWeights array values accordingly.
 */

static void AddInSingleData(int node, float *dataMatrix, nodeRec *recArray, int nodeCounter, int matrixWidth, int numDataPoints, char type){

  int dataPoint;

  for (dataPoint=0; dataPoint<numDataPoints; dataPoint++){

    switch (type){

    case 'G':

      if (!IsMissingValue(dataMatrix[node*matrixWidth+dataPoint])){

	recArray[nodeCounter-1].summedData[dataPoint]+= dataMatrix[node*matrixWidth+dataPoint];
	recArray[nodeCounter-1].dataWeights[dataPoint]+=1;

      }
      break;

    case 'E':

      if (!IsMissingValue(dataMatrix[dataPoint*matrixWidth+node])){

	recArray[nodeCounter-1].summedData[dataPoint]+=dataMatrix[dataPoint*matrixWidth+node];
	recArray[nodeCounter-1].dataWeights[dataPoint]+=1;

      }
      break;
    }

  }
}

/*
 * Function: AddInNodeData
 * Usage: AddInNodeData(node, numExperiments, dataMatrix, summedData, dataWeights, nodeRecArray, nodeCounter);
 * ---------------------------------------------------------------------------------------------------
 * This function adds the data from a previous node into the relevant arrays for a new node.
 * Once the data has been added in, the arrays of data in the node can then be disposed
 * of, with the relevant calls to free.
 */

void AddInNodeData(int node, nodeRec *nodeRecArray, int nodeCounter, int maxNumber, int numDataPoints){

  int dataPoint;

  for (dataPoint=0; dataPoint<numDataPoints; dataPoint++){

    nodeRecArray[nodeCounter-1].summedData[dataPoint] += nodeRecArray[node-maxNumber].summedData[dataPoint];
    nodeRecArray[nodeCounter-1].dataWeights[dataPoint] += nodeRecArray[node-maxNumber].dataWeights[dataPoint];
  }

  free(nodeRecArray[node-maxNumber].summedData);
  free(nodeRecArray[node-maxNumber].dataWeights);

}

/*
 * Function: IsLeaf
 * Usage: if(IsLeaf(node))
 * -----------------------
 * This simple helper function simply checks whether the node passed in is
 * a leaf of the tree by checking to see if both its children are NULL
 */

int IsLeaf(nodeRec *theNode){

  return ((theNode->left==NULL)&&(theNode->right==NULL));

}


/* Function: HookUp
 * Usage: HookUp(node1, 'l', cluster, nodeRecArray, nodeCounter)
 * --------------------
 * This functionchecks to see if the node that is passed in represents
 * a single gene, and if so creates and a new nodeRec, and hooks it
 * up to the correct nodeRec in the nodeRecArray.  If the node passed in
 * is a compound node, then the function hooks the compound node into the node.
 * The function hooks up a node1 to the left pointer, and a node2 to a right pointer.
 */

void HookUp(int node, char side, nodeRec *recArray, int nodeCounter, int maxNumber){

  if (node<maxNumber){

    switch (side){
    case 'l':
      recArray[nodeCounter-1].left=malloc(sizeof(nodeRec));
      if (recArray[nodeCounter-1].left==NULL) Error("Not Enough Memory for nodeRecArray");
      recArray[nodeCounter-1].left->joiningCorr=node;
      recArray[nodeCounter-1].left->left=NULL;
      recArray[nodeCounter-1].left->right=NULL;
      break;
    case 'r':
      recArray[nodeCounter-1].right=malloc(sizeof(nodeRec));
      if (recArray[nodeCounter-1].right==NULL) Error("Not Enough Memory for nodeRecArray");
      recArray[nodeCounter-1].right->joiningCorr=node;
      recArray[nodeCounter-1].right->left=NULL;
      recArray[nodeCounter-1].right->right=NULL;
      break;
    }

  }else{

    switch (side){
    case 'l':
      recArray[nodeCounter-1].left=&(recArray[node-maxNumber]);
      break;
    case 'r':
      recArray[nodeCounter-1].right=&(recArray[node-maxNumber]);
      break;
    }
  }

}

/*
 * Function: ReverseIfNecessary
 * Usage: ReverseIfNecessary(&(nodeRecArray[nodeCounter-1]), BOTH, dataMatrix, numExperiments, eWeights, cluster)
 * ----------------------------------------
 * This function examines the structure of the node, at least
 * one branch of which is a compound node, and calculate the up
 * to four pairwise correlations that could exists between the outside
 * members of the nodes children.  Upon determining which of the
 * correlations is highest it reverses the nodes as appropriate,
 * such that the highest correlated pair will be adjacent in the cluster.
 * The variable "number" indicates which of the nodes are compound.
 */

void ReverseIfNecessary(nodeRec *node, int number, float *dataMatrix, int numExperiments, float *eWeights, clusterRec *cluster, int matrixWidth, char type){

  int left1,right1,left2,right2,onlyLeft,onlyRight, count;
  double corr[4];
  int max=0;

  switch (number) {

  case BOTH:
    left1=GetLeftMost(node->left);
    right1=GetRightMost(node->left);
    left2=GetLeftMost(node->right);
    right2=GetRightMost(node->right);
    corr[0]=CalculateCorrelation(left1, left2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    corr[1]=CalculateCorrelation(left1, right2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    corr[2]=CalculateCorrelation(right1, left2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    corr[3]=CalculateCorrelation(right1, right2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    for (count=1; count<4; count++){
      if (corr[count]>corr[max]){
	max=count;
      }
    }
    switch (max){
    case 0:
      Reverse(node->left);
      break;
    case 1: /* if the two outside nodes are most similar, simply switch at the top most level */
      SwitchLeftAndRight(node);
      break;
    case 2:
      break;
    case 3:
      Reverse(node->right);
      break;
    }

    break;
  case LEFT:
    left1=GetLeftMost(node->left);
    right1=GetRightMost(node->left);
    onlyRight=(int)node->right->joiningCorr;
    corr[0]=CalculateCorrelation(left1, onlyRight, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    corr[1]=CalculateCorrelation(right1, onlyRight, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    if (corr[0]>corr[1]){
      SwitchLeftAndRight(node);
    }
    break;

  case RIGHT:
    onlyLeft=(int)node->left->joiningCorr;
    left2=GetLeftMost(node->right);
    right2=GetRightMost(node->right);
    corr[0]=CalculateCorrelation(onlyLeft, left2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    corr[1]=CalculateCorrelation(onlyLeft, right2, dataMatrix, numExperiments, eWeights, type, cluster->numGenes, cluster, matrixWidth);
    if (corr[1]>corr[0]){
      SwitchLeftAndRight(node);
    }
    break;

  }

}

/*
 * Function: Reverse
 * Usage: Reverse(node->left)
 * --------------------------
 * This function will recursively traverse a tree to switch all of the
 * left and right pointers in the tree, thus reversing the order of the
 * leaves on the tree.
 */

void Reverse (nodeRec* node){

  if (node!=NULL){
    Reverse(node->left);
    Reverse(node->right);
    SwitchLeftAndRight(node);
  }
}

/*
 * Function: SwitchLeftAndRight
 * Usage: SwitchLeftAndRight(node)
 * ------------------------------
 * This simply switches the left and right pointers of a single node
 */

void SwitchLeftAndRight(nodeRec *node){
  nodeRec* temp;

  temp=node->right;
  node->right=node->left;
  node->left=temp;

}

/*
 * Function: GetLeftMost
 * Usage: left1=GetLeftMost(node->left)
 * ------------------------------
 * This function returns the number contained in the joiningCorr
 * field of the left most node.  This number corresponds to the
 * gene represented by that node.
 */

int GetLeftMost(nodeRec *node){


  while (node->left!=NULL){
    node=node->left;

  }

  return ((int)node->joiningCorr);

}

/*
 * Function: GetRightMost
 * Usage: right1=GetRightMost(node->left)
 * ------------------------------
 * This function returns the number contained in the joiningCorr
 * field of the left most node.  This number corresponds to the
 * gene represented by that node.
 */

int GetRightMost(nodeRec *node){

  while (node->right!=NULL){
    node=node->right;
  }

  return ((int)node->joiningCorr);

}

/*
 * Function : PrintTreeFile
 * Usage : PrintTreeFile(nodeRecArray, gtrFile, 'G', cluster->numGenes-1)
 * ----------------------------------------------------------------------
 * This function prints out the treefile for either the genes or
 * experiments, by goinf through the relevant nodeRecArray, and
 * determining in what order what was joind, and with what correlation
 * This routine fixes a bug, that meant that the tree files didn't
 * correctly reflect the reordering of the nodes that had taken place.
 */

void PrintTreeFile(nodeRec *arrayRecArray, FILE *outFile, char type, int numNodes){

  int nodeCounter;
  int num;
  int node;

  for (nodeCounter=1; nodeCounter<=numNodes; nodeCounter++){

    fprintf(outFile, "NODE%dX\t", nodeCounter);

    if (!IsLeaf(arrayRecArray[nodeCounter-1].left)){
      node=arrayRecArray[nodeCounter-1].left-arrayRecArray+1;
      fprintf(outFile, "NODE%dX\t", node);
    }else{
      num=arrayRecArray[nodeCounter-1].left->joiningCorr;
      if (type=='G'){
	fprintf(outFile, "GENE%dX\t", num);
      }else{
	fprintf(outFile, "ARRY%dX\t", num);
      }
    }

    if (!IsLeaf(arrayRecArray[nodeCounter-1].right)){
      node=arrayRecArray[nodeCounter-1].right-arrayRecArray+1;
      fprintf(outFile, "NODE%dX\t", node);
    }else{
      num=arrayRecArray[nodeCounter-1].right->joiningCorr;
      if (type=='G'){
	fprintf(outFile, "GENE%dX\t", num);
      }else{
	fprintf(outFile, "ARRY%dX\t", num);
      }
    }

    if (gUsePearson){

      fprintf(outFile, "%f\n", arrayRecArray[nodeCounter-1].joiningCorr);

    }else{

      fprintf(outFile, "%f\n", 1.0+arrayRecArray[nodeCounter-1].joiningCorr);

    }

  }

}


/*
 * Function: FreeCorrelations
 * Usage: FreeCorrelations(&(cluster->genes[node1].first))
 * ----------------------------------------------------------
 * This function walks through a linked list freeing the memory
 * associated with each stored correlation.
 */

void FreeCorrelations(correlationRec **node){

  correlationRec *curr, *next;

  for (curr=*node; curr!=NULL;){
    next=curr->next;
    free(curr);
    curr=next;
  }
}


/* Function: DeleteOldNodesFromLists
 * Usage: DeleteOldNodesFromLists(cluster, &(cluster->genes[count].first), node1, &(cluster->genes[count].numCorrelations))
 * ------------------------------------------------------------------------
 * This function takes a pointer to a linked list of correlations, and checks
 * that list to see if there are any correlations to the nodes that have just
 * been joined.  If so it deletes them.  Because it is possible that the first
 * node in a list is to be deleted, the list is passed in as a double pointer.
 */

void DeleteOldNodesFromLists(clusterRec* cluster, correlationRec **node, int gene, int *numCorrelations, int nodeCounter, float *dataMatrix, int numExperiments, float *eWeights, int current, int matrixWidth, char type, int maxNumber){

  correlationRec* curr, *prev;
  double pearsonCorrelation;
  int count;
  int found=0;
  prev=NULL;


  for (curr=*node; curr!=NULL; curr=curr->next){
    if (curr->ORFnumber==gene){ /* We found it, so now want to delete here */
      found=1;
      break;
    }
    prev=curr;
  }

  if (found){
    if (prev !=NULL){
      prev->next=curr->next;
    }else{
      *node = curr->next;
    }

    free(curr);

    if(--(*numCorrelations)==0){ /* if we've run out of correlations for a gene */

      MERGE_REFILL();
      cluster->genes[current].last=NULL;

      for (count=current+1; count<(maxNumber+nodeCounter); count++){

	if (!(cluster->genes[count].joined)){

	  pearsonCorrelation=MERGE_SCORE(count, current, dataMatrix, numExperiments,
	      eWeights, type, cluster, matrixWidth, 1);

	  CheckToInsert(cluster, current, count, pearsonCorrelation);

	}
      }

    }

  }

}

/*
 * Function: FreeNodeRecArray
 * Usage: FreeNodeRecArray(nodeRecArray, numLines);
 * ------------------------------------------------
 * This function frees all the leaves attached to the nodeRecArray,
 * and then finally frees the array itself
 */

void FreeNodeRecArray(nodeRec *nodeRecArray, int numLines){

  int count;

  for (count=0; count<numLines-1; count++){

    if (IsLeaf(nodeRecArray[count].left)) free(nodeRecArray[count].left);
    if (IsLeaf(nodeRecArray[count].right)) free(nodeRecArray[count].right);
  }

  free(nodeRecArray);

}

/*
 * Function: ClusterExperiments
 * Usage:  ClusterExperiments(cluster, dataMatrix, numExperiments, eWeights, arrayRecArray, atrFileName, matrixWidth)
 * ----------------------------------------------
 * This function clusters the columns, or experiments, and in the process of doing
 * so, outputs an .atr file, to generate the tree to go above the expression profiles,
 * and also overwrites an array with the new order in which the experiments should be
 * printed.  This array was initially set-up so that if experiments are not be be
 * clustered, then data is printed in the order in which it was read.
 */

void ClusterExperiments(clusterRec *cluster, float *dataMatrix, int numExperiments, float *eWeights,
			nodeRec *arrayRecArray, char *atrFileName, int matrixWidth){
  int nodeCounter; /* need to make numExperiments-1 nodes in total */
  int node1, node2, count;
  FILE *atrFile;
  float pearsonCorrelation;
  int row;

  atrFile=OpenOutFile(atrFileName);

  for (nodeCounter=1; nodeCounter<numExperiments; nodeCounter++){

    /* allocate space for both dataWeight and summedData arrays */

    arrayRecArray[nodeCounter-1].summedData=malloc(cluster->numGenes*sizeof(float));
    arrayRecArray[nodeCounter-1].dataWeights=malloc(cluster->numGenes*sizeof(float));
    if (arrayRecArray[nodeCounter-1].summedData==NULL) Error("Not Enough Memory for summedData");
    if (arrayRecArray[nodeCounter-1].dataWeights==NULL) Error("Not Enough Memory for dataWeights");

    /* initialize arrays to zeros */
    for (row=0; row<cluster->numGenes; row++){

      arrayRecArray[nodeCounter-1].summedData[row]=0.0;
      arrayRecArray[nodeCounter-1].dataWeights[row]=0.0;
    }

    MERGE_START();
    FindMaxCorrelation(cluster, &node1, &node2, nodeCounter, numExperiments);
    MERGE_EDGE(select);

    if (!(nodeCounter%10)) printf("%d\n", nodeCounter);

    JoinNodes(node1, node2, numExperiments, dataMatrix, cluster, nodeCounter, arrayRecArray,
	      eWeights, matrixWidth, numExperiments, 'E', cluster->numGenes);
    MERGE_EDGE(join);

    /* mark the old nodes as joined, and free their associated memory */

    cluster->genes[node1].joined=1;
    cluster->genes[node2].joined=1;

    FreeCorrelations(&(cluster->genes[node1].first));
    FreeCorrelations(&(cluster->genes[node2].first));
    cluster->genes[node1].first=NULL;
    cluster->genes[node2].first=NULL;
    cluster->genes[node1].last=NULL;
    cluster->genes[node2].last=NULL;
    cluster->genes[node1].numCorrelations=0;
    cluster->genes[node2].numCorrelations=0;

    /* Now calculate correlations for the new node and add them in to the linked lists.
     * At the same time go through all linked lists and delete correlations to the nodes that have now
     * been joined.  Whilst going through, need to check whether any have no correlations left.
     */

    for (count=0; count<(numExperiments+nodeCounter-1); count++){

      if (!(cluster->genes[count].joined)){

	pearsonCorrelation=MERGE_SCORE(count, numExperiments+nodeCounter-1, dataMatrix,
	    numExperiments, eWeights, 'E', cluster, matrixWidth, 0);
	CheckToInsert(cluster, count, (numExperiments+nodeCounter-1), pearsonCorrelation);

	if (cluster->genes[count].last->ORFnumber==node1 && cluster->genes[count].first->ORFnumber!=node1){
	  cluster->genes[count].last=DeleteLast(&(cluster->genes[count].first));
	  cluster->genes[count].numCorrelations--;
	  /* need to put in code to check if more correlations need to be calculated? */
	}else{
	  DeleteOldNodesFromLists(cluster, &(cluster->genes[count].first), node1, &(cluster->genes[count].numCorrelations), nodeCounter, dataMatrix, numExperiments, eWeights, count, matrixWidth, 'E', numExperiments);
	}

	if(cluster->genes[count].last->ORFnumber==node2 && cluster->genes[count].first->ORFnumber!=node2){
	  cluster->genes[count].last=DeleteLast(&(cluster->genes[count].first));
	  cluster->genes[count].numCorrelations--;
	}else{
	  DeleteOldNodesFromLists(cluster, &(cluster->genes[count].first), node2, &(cluster->genes[count].numCorrelations), nodeCounter, dataMatrix, numExperiments, eWeights, count, matrixWidth, 'E', numExperiments);
	}
      }
    }


    MERGE_EDGE(upkeep);
  }
  MERGE_REPORT('E');

  free(arrayRecArray[nodeCounter-2].summedData);
  free(arrayRecArray[nodeCounter-2].dataWeights);

  PrintTreeFile(arrayRecArray, atrFile, 'E', numExperiments-1);

  CloseOutputFile(atrFile, atrFileName);

}

/* Function: ChangeExperimentOrder
 * Usage: ChangeExperimentOrder(experimentOrder, &(arrayRecArray[numExperiments-2]), &index)
 * --------------------------------------------------------------------
 * This function changes the order in which the experimental data will
 * be printed to the .cdt file, by iterating over the arrayRecArray
 * and putting the order in which the experiments have been clustered
 * into the experimentOrder array
 */

void ChangeExperimentOrder(int *experimentOrder, nodeRec *tree, int *index){

  if(IsLeaf(tree)){
    experimentOrder[(*index)++]=(int)tree->joiningCorr;
  }else{
    ChangeExperimentOrder(experimentOrder, tree->left, index);
    ChangeExperimentOrder(experimentOrder, tree->right, index);
  }

}

/* Debugging Functions */

/*
 * Function: PrintData
 * Usage: PrintData (dataMatrix, numExperiments, numLines, cluster, eWeights, matrixWidth)
 * -----------------------------------------------
 * This function is for debugging purposes only, to check that the
 * data has been read into the array correctly.
 */

void PrintData(float *dataMatrix, int numExperiments, int numLines, clusterRec *cluster, float *eWeights, int matrixWidth){
  int i,j;
  printf("\t\t");
  for (i=0; i<numExperiments; i++){
    printf("%f\t", eWeights[i]);
  }
  printf("\n");
  for (i=0; i<numLines; i++){
    printf("%d\t%s\t%s\t%f\t", i, cluster->genes[i].orf, cluster->genes[i].name, cluster->genes[i].rowWeight);
    for (j=0; j<numExperiments; j++){
      printf("%f\t", dataMatrix[i*matrixWidth+j]);
    }
    printf("\n");
  }
}

/*
 * Function: PrintCorrelations
 * Usage: PrintCorrelations(&cluster)
 * -------------------------------------
 * This function prints out the top MAXBESTCORRELATIONS correlations for each gene
 * to a file, with a format such that the gene which is being
 * correlated is at the front of the line, and the correlations,
 * and the genes to which they correspond are tab delimited on the
 * same line.
 */

void PrintCorrelations(clusterRec *cluster){

  int counter;
  FILE *outfile;

  printf ("Printing Correlations\n");
  outfile=OpenOutFile("sortedCorrelations.txt");

  for (counter=0; counter<cluster->numGenes; counter++){
    fprintf(outfile, "%s", cluster->genes[counter].orf);
    PrintOneGene(cluster->genes[counter].first, outfile, cluster);

  }

  CloseOutputFile(outfile, "sortedCorrelations.txt");
  printf("Done Printing Correlations");

}

/*
 * Function: PrintOneGene
 * Usage: PrintOneGene(cluster->genes[counter].first, outfile)
 * --------------------------------------------------------------
 * This function will print out the correlations to a particular gene,
 * The output is tab delimited, and consists of both the gene name,
 * and the correlation value itself.
 */

void PrintOneGene(correlationRec *list, FILE *outfile, clusterRec *cluster){

  correlationRec *curr;

  for (curr=list; curr!=NULL; curr=curr->next){

    if (curr->corr>=0.5){

      fprintf(outfile, "\t%s\t%f", cluster->genes[(curr->ORFnumber)].orf, curr->corr);

    }

  }

  fprintf(outfile, "\n");

}

/*
 * Function: PrintOrder
 * Usage: PrintOrder(node->left)
 * -----------------------------
 * This function will print out the order of genes within a node.
 * It is used to debug the Reverse function, so I can see the order
 * of genes before and after switching.
 */

void PrintOrder(nodeRec* node){

  if(IsLeaf(node)){
    printf("%.0f\n", node->joiningCorr);
  }else{
    PrintOrder(node->left);
    PrintOrder(node->right);
  }

}
