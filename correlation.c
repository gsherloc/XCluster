#include "cluster.h"

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

static float FinishPearson(float sum1, float sum2, float sum11, float sum22,
                          float sum12, float count, int centered){
  float norm;
  if (!count) return 0;
  if (centered){
    float ave1=sum1/count, ave2=sum2/count;
    norm=sqrt((sum11 - 2 * ave1 * sum1 + count * ave1 * ave1)*
              (sum22 - 2 * ave2 * sum2 + count * ave2 * ave2));
    if (norm>0)
      return (sum12 - sum1 * ave2 - sum2 * ave1 + count * ave1 * ave2)/norm;
  }else{
    norm=sqrt(sum11*sum22);
    if (norm>0) return sum12/norm;
  }
  return -1;
}

int ScoreFourGenes(const float *left, const float *right, int columns, int stride,
                   const float *weights, float scores[4]){
#if defined(__aarch64__) && defined(__ARM_NEON)
  const float32x4_t zero=vdupq_n_f32(0), missing=vdupq_n_f32(NODATA);
  float32x4_t sum1=zero, sum2=zero, sum11=zero, sum22=zero, sum12=zero, count=zero;
  int column, lane;
  for (column=0; column<columns; ++column){
    float32x4_t lhs, rhs, weight, weightedLeft, weightedRight;
    uint32x4_t valid;
    if (left[column]==NODATA) continue;
    rhs=(float32x4_t){right[column], right[stride+column],
                    right[2*stride+column], right[3*stride+column]};
    valid=vmvnq_u32(vceqq_f32(rhs, missing));
    lhs=vbslq_f32(valid, vdupq_n_f32(left[column]), zero);
    rhs=vbslq_f32(valid, rhs, zero);
    weight=vbslq_f32(valid, vdupq_n_f32(weights[column]), zero);
    weightedLeft=weight*lhs;
    weightedRight=weight*rhs;
    sum1+=weightedLeft;
    sum2+=weightedRight;
    sum11+=weightedLeft*lhs;
    sum22+=weightedRight*rhs;
    sum12+=weightedLeft*rhs;
    count+=weight;
  }
  for (lane=0; lane<4; ++lane)
    scores[lane]=FinishPearson(sum1[lane], sum2[lane], sum11[lane], sum22[lane],
                               sum12[lane], count[lane], kgCentered);
  return 1;
#else
  (void)left;
  (void)right;
  (void)columns;
  (void)stride;
  (void)weights;
  (void)scores;
  return 0;
#endif
}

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
   float Sum1, Sum2, Sum11, Sum22, Sum12, Count, Corr, diff;
   float *genePtr, *cmpPtr, *colPtr;
   int row;
   register float colWeight;
   register float geneVal;
   register float cmpVal;
   Sum1 = Sum2 = Sum11 = Sum22 = Sum12 = Count = 0;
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

     return FinishPearson(Sum1, Sum2, Sum11, Sum22, Sum12, Count,
                          type=='G' ? kgCentered : keCentered);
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
