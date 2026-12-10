#include "cluster.h"
#include <float.h>

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

static float FinishPearson(float sum1, float sum2, float sum11, float sum22,
                          float sum12, float count, int centered){
  float norm;
  if (!count) return 0;
  if (!isfinite(count)) return NAN;
  if (centered){
    float ave1=sum1/count, ave2=sum2/count;
    norm=sqrt((sum11 - 2 * ave1 * sum1 + count * ave1 * ave1)*
              (sum22 - 2 * ave2 * sum2 + count * ave2 * ave2));
    if (!isfinite(norm)) return NAN;
    if (norm>0)
      return (sum12 - sum1 * ave2 - sum2 * ave1 + count * ave1 * ave2)/norm;
  }else{
    norm=sqrt(sum11*sum22);
    if (!isfinite(norm)) return NAN;
    if (norm>0) return sum12/norm;
  }
  return -1;
}

static float WidePearson(const float *left, const float *right, const float *weights,
                         const nameRec *genes, int length, int stride, int centered){
  double leftMean=0, rightMean=0, totalWeight=0;
  double leftSquares=0, rightSquares=0, products=0;
  double leftOrigin=0, rightOrigin=0;
  int index;
  if (centered){
    for (index=0; index<length; ++index){
      float lhs=left[index*stride], rhs=right[index*stride];
      if (IsMissingValue(lhs) || IsMissingValue(rhs)) continue;
      double weight=weights ? weights[index] : genes[index].rowWeight;
      if (!weight) continue;
      if (!totalWeight){
        leftOrigin=lhs;
        rightOrigin=rhs;
      }
      leftMean+=weight*(lhs-leftOrigin);
      rightMean+=weight*(rhs-rightOrigin);
      totalWeight+=weight;
    }
    if (!totalWeight) return 0;
    leftMean/=totalWeight;
    rightMean/=totalWeight;
  }
  for (index=0; index<length; ++index){
    float lhsValue=left[index*stride], rhsValue=right[index*stride];
    if (IsMissingValue(lhsValue) || IsMissingValue(rhsValue)) continue;
    double weight=weights ? weights[index] : genes[index].rowWeight;
    double lhs=(lhsValue-leftOrigin)-leftMean, rhs=(rhsValue-rightOrigin)-rightMean;
    leftSquares+=weight*lhs*lhs;
    rightSquares+=weight*rhs*rhs;
    products+=weight*lhs*rhs;
    if (!centered) totalWeight+=weight;
  }
  if (!totalWeight) return 0;
  if (!leftSquares || !rightSquares) return -1;
  return (float)fmin(1, fmax(-1, products/sqrt(leftSquares*rightSquares)));
}

static float UncenteredGeneScore(const float *left, const float *right,
                                const float *weights, int columns){
  float leftSquares=0, rightSquares=0, products=0, totalWeight=0;
  int column;
  for (column=0; column<columns; ++column){
    float lhs=left[column], rhs=right[column];
    if (!IsMissingValue(lhs) && !IsMissingValue(rhs)){
      float weight=weights[column];
      float weightedLeft=weight*lhs, weightedRight=weight*rhs;
      leftSquares+=weightedLeft*lhs;
      rightSquares+=weightedRight*rhs;
      products+=weightedLeft*rhs;
      totalWeight+=weight;
    }
  }
  float score=FinishPearson(0, 0, leftSquares, rightSquares, products, totalWeight, 0);
  if (isfinite(score)) return score;
  return WidePearson(left, right, weights, NULL, columns, 1, 0);
}

static float EuclideanScore(int left, int right, const float *matrix, int experiments,
                            const float *weights, char type, const clusterRec *cluster, int width){
  double sum=0, totalWeight=0;
  int geneMode=type=='G';
  const float *lhs=matrix+(geneMode ? left*width : left);
  const float *rhs=matrix+(geneMode ? right*width : right);
  int index, length=geneMode ? experiments : cluster->numGenes;
  int stride=geneMode ? 1 : width;
  for (index=0; index<length; ++index){
    float first=lhs[index*stride], second=rhs[index*stride];
    if (!IsMissingValue(first) && !IsMissingValue(second)){
      double weight=geneMode ? weights[index] : cluster->genes[index].rowWeight;
      double difference=(double)first-second;
      sum+=weight*difference*difference;
      totalWeight+=weight;
    }
  }
  if (!totalWeight) return 0;
  return (float)-fmin(sum/totalWeight, FLT_MAX);
}

float *CalculateDensityWeights(clusterRec *cluster, float *matrix, int experiments,
    float *weights, int width, char type, double cutoff, double exponent){
  int total=type=='G' ? cluster->numGenes : experiments;
  double *density=calloc(total, sizeof *density);
  float *result=malloc(total*sizeof *result);
  int left, right;
  if (!density || !result) Error("Could not allocate density weights");
  for (left=0; left<total; ++left){
    density[left]+=1;
    for (right=0; right<left; ++right){
      float score=CalculateCorrelation(left, right, matrix, experiments, weights,
          type, cluster->numGenes, cluster, width);
      double distance=gUsePearson ? fmax(0, 1.0-score) : -score;
      if (distance<cutoff){
        double contribution=pow(1-distance/cutoff, exponent);
        density[left]+=contribution;
        density[right]+=contribution;
      }
    }
  }
  for (left=0; left<total; ++left) result[left]=(float)(1/density[left]);
  free(density);
  return result;
}

#if defined(__aarch64__) && defined(__ARM_NEON)
static inline void ScoreFourPearson(const float *fixed, const float *const group[4],
    bool fixedIsRight, bool centered, int columns, const float *weights, float scores[4]){
  const float32x4_t zero=vdupq_n_f32(0);
  const uint32x4_t missing=vdupq_n_u32(MISSING_VALUE_BITS);
  float32x4_t sum1=zero, sum2=zero, sum11=zero, sum22=zero, sum12=zero, count=zero;
  int column, lane;
  for (column=0; column<columns; ++column){
    float32x4_t lhs, rhs, weight, weightedLeft, weightedRight;
    uint32x4_t valid;
    float fixedValue=fixed[column];
    if (IsMissingValue(fixedValue)) continue;
    float32x4_t values={group[0][column], group[1][column], group[2][column], group[3][column]};
    valid=vmvnq_u32(vceqq_u32(vreinterpretq_u32_f32(values), missing));
    float32x4_t common=vbslq_f32(valid, vdupq_n_f32(fixedValue), zero);
    values=vbslq_f32(valid, values, zero);
    lhs=fixedIsRight ? values : common;
    rhs=fixedIsRight ? common : values;
    weight=vbslq_f32(valid, vdupq_n_f32(weights[column]), zero);
    weightedLeft=weight*lhs;
    weightedRight=weight*rhs;
    if (centered){
      sum1+=weight*lhs;
      sum2+=weight*rhs;
    }
    sum11+=weightedLeft*lhs;
    sum22+=weightedRight*rhs;
    sum12+=weightedLeft*rhs;
    count+=weight;
  }
  for (lane=0; lane<4; ++lane){
    scores[lane]=FinishPearson(sum1[lane], sum2[lane], sum11[lane], sum22[lane],
                               sum12[lane], count[lane], centered);
    if (!isfinite(scores[lane]))
      scores[lane]=WidePearson(fixedIsRight ? group[lane] : fixed,
          fixedIsRight ? fixed : group[lane], weights, NULL, columns, 1, centered);
  }
}
#endif

bool GeneSimdAvailable(void){
#if defined(__aarch64__) && defined(__ARM_NEON)
  return true;
#else
  return false;
#endif
}

int ScoreFourGenes(const float *left, const float *right, int columns, int stride,
                   const float *weights, float scores[4]){
#if defined(__aarch64__) && defined(__ARM_NEON)
  const float *group[4]={right, right+stride, right+2*stride, right+3*stride};
  if (kgCentered) ScoreFourPearson(left, group, false, true, columns, weights, scores);
  else ScoreFourPearson(left, group, false, false, columns, weights, scores);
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

int ScoreFourGenesAgainstCentroid(const float *matrix, int stride, const int genes[4],
    const float *centroid, int columns, const float *weights, float scores[4]){
#if defined(__aarch64__) && defined(__ARM_NEON)
  const float *group[4]={matrix+genes[0]*stride, matrix+genes[1]*stride,
                        matrix+genes[2]*stride, matrix+genes[3]*stride};
  if (kgCentered) ScoreFourPearson(centroid, group, true, true, columns, weights, scores);
  else ScoreFourPearson(centroid, group, true, false, columns, weights, scores);
  return 1;
#else
  (void)matrix;
  (void)stride;
  (void)genes;
  (void)centroid;
  (void)columns;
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
   float Sum1, Sum2, Sum11, Sum22, Sum12, Count;
   float *genePtr, *cmpPtr, *colPtr;
   int row;
   register float colWeight;
   register float geneVal;
   register float cmpVal;
   Sum1 = Sum2 = Sum11 = Sum22 = Sum12 = Count = 0;
   if (!gUsePearson){
     return EuclideanScore(geneCounter, comparedToCounter, dataMatrix, numExperiments,
                           eWeights, type, cluster, matrixWidth);
   }
   if (type=='G' && !kgCentered){
     return UncenteredGeneScore(dataMatrix+geneCounter*matrixWidth,
         dataMatrix+comparedToCounter*matrixWidth, eWeights, numExperiments);
   }

     if (type=='G'){ /* if we're correlating genes */
       for(genePtr=&dataMatrix[geneCounter*matrixWidth], cmpPtr=&dataMatrix[comparedToCounter*matrixWidth], colPtr=eWeights;
	   genePtr<&dataMatrix[geneCounter*matrixWidth+numExperiments];
	   genePtr++, cmpPtr++, colPtr++){

	 geneVal=*genePtr;
	 cmpVal=*cmpPtr;
	 if(!IsMissingValue(geneVal) && !IsMissingValue(cmpVal)){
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
	 if(!IsMissingValue(geneVal) && !IsMissingValue(cmpVal)){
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

   int centered=type=='G' ? kgCentered : keCentered;
   float score=FinishPearson(Sum1, Sum2, Sum11, Sum22, Sum12, Count, centered);
   if (isfinite(score)) return score;
   if (type=='G')
     return WidePearson(dataMatrix+geneCounter*matrixWidth, dataMatrix+comparedToCounter*matrixWidth,
         eWeights, NULL, numExperiments, 1, centered);
   return WidePearson(dataMatrix+geneCounter, dataMatrix+comparedToCounter,
       NULL, cluster->genes, numGenes, matrixWidth, centered);
 }
