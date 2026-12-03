#include "cluster.h"

/*
 * Function: CalculateCorrelation
 * Usage: pearsonCorrelation=CalculateCorrelation(geneCounter, comparedToCounter, dataMatrix, numExperiments, eWeights, type, cluster->numGenes)
 * ------------------------------------------------------------------------------------------------------------------------
 * This function calculates the correlation between two expression profiles, whose identities are
 * indicated by geneCounter and comparedToCounter.  The algorithm calculates the pearson correlation
 * and only utilizes data where the two profiles have data (experiments) in common.  It is able
 * to keep running totals, so that it does not have to go over the datasets once again after it
 * has found which experiments are in common between two profiles.  This code is taken almost verbatim
 * from Mike Eisen's original correlation code.  One bug in that code has been fixed (the original
 * code wrongly used numExperiments, instead of Count, in the final calculation) and the data access looks
 * somewhat different to reflect the nature of the way that I have stored the data in what was a
 * dynamically allocated array.  I have used pointers all the time to access the array data.  It looks
 * ugly and confusing, as I'm updating the pointers themselves, rather than a separate variable.  It is,
 * however, far quicker (~35%!).
 */

 float CalculateCorrelation(int geneCounter, int comparedToCounter, float *dataMatrix, int numExperiments, float *eWeights, char type, int numGenes, clusterRec *cluster, int matrixWidth){
   float Sum1, Sum2, Sum11, Sum22, Sum12, Ave1, Ave2, Count, Corr, norm, diff;
   float *genePtr, *cmpPtr, *colPtr;
   int row;
   register float colWeight;
   register float geneVal;
   register float cmpVal;
   Sum1 = Sum2 = Sum11 = Sum22 = Sum12 = Count = Ave1 = Ave2 = 0;
   Corr=-1.0;

   if(gUsePearson){
     if (type=='G'){ /* if we're correlating genes */
       for(genePtr=&dataMatrix[geneCounter*matrixWidth], cmpPtr=&dataMatrix[comparedToCounter*matrixWidth], colPtr=eWeights;
	   genePtr<&dataMatrix[geneCounter*matrixWidth+numExperiments];
	   genePtr++, cmpPtr++, colPtr++){

	 geneVal=*genePtr;
	 cmpVal=*cmpPtr;
	 if(geneVal!=NODATA && cmpVal!=NODATA){
	   colWeight=*colPtr;
	   Sum1+=colWeight * geneVal;
	   Sum2+=colWeight * cmpVal;
	   Sum11+=colWeight * geneVal * geneVal;
	   Sum22+=colWeight * cmpVal * cmpVal;
	   Sum12+=colWeight * geneVal * cmpVal;
	   Count+=colWeight;
	 }
       }
     } else { /* must be correlating experiments */
       for(row=0; row<numGenes; row++){

	 geneVal=dataMatrix[row*matrixWidth+geneCounter];
	 cmpVal=dataMatrix[row*matrixWidth+comparedToCounter];
	 if(geneVal!=NODATA && cmpVal!=NODATA){
	   colWeight=cluster->genes[row].rowWeight;
	   Sum1+=colWeight * geneVal;
	   Sum2+=colWeight * cmpVal;
	   Sum11+=colWeight * geneVal * geneVal;
	   Sum22+=colWeight * cmpVal * cmpVal;
	   Sum12+=colWeight * geneVal * cmpVal;
	   Count+=colWeight;
	 }
       }
     }

     if (Count){

       if((kgCentered && type=='G')||(keCentered && type =='E')){
	 Ave1 = Sum1/Count;
	 Ave2 = Sum2/Count;
	 norm=sqrt((Sum11 - 2 * Ave1 * Sum1 + Count * Ave1 * Ave1)*(Sum22 - 2 * Ave2 * Sum2 + Count * Ave2 * Ave2));
	 if (norm>0){
	   Corr = (Sum12 - Sum1 * Ave2 - Sum2 * Ave1 + Count * Ave1 * Ave2) /norm;
	 }
       }else{
	 norm=sqrt(Sum11*Sum22);
	 if (norm>0){
	   Corr=(Sum12/norm);
	 }
       }
     }else{
       Corr=0;
     }
   }else{ /* using Euclidean distance */
     if (type=='G'){ /* if we're correlating genes */
       for(genePtr=&dataMatrix[geneCounter*matrixWidth], cmpPtr=&dataMatrix[comparedToCounter*matrixWidth];
	   genePtr<&dataMatrix[geneCounter*matrixWidth+numExperiments];
	   genePtr++, cmpPtr++){

	 if(*genePtr!=NODATA && *cmpPtr!=NODATA){
	   diff=(*genePtr)-(*cmpPtr);
	   Sum1 += diff * diff;
	   Count++;
	 }
       }

     } else { /* must be correlating experiments */
       for(row=0; row<numGenes; row++){
	 genePtr=&dataMatrix[row*matrixWidth+geneCounter];
	 cmpPtr=&dataMatrix[row*matrixWidth+comparedToCounter];

	 if(*genePtr!=NODATA && *cmpPtr!=NODATA){
	   diff=(*genePtr)-(*cmpPtr);
	   Sum1 += diff * diff;
	   Count++;
	 }
       }
     }

     if (Sum1>0 && Count >0){
       Corr=1/(sqrt(Sum1)/Count);
     }else{
       Corr=0;
     }
   }

   return (Corr);

 }
