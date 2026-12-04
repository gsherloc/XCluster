#include "cluster.h"
#include <pthread.h>

enum { PAIR_BATCH = 262144, MAX_WORKERS = 64, MIN_PAIRS_PER_WORKER = 4096 };

typedef struct {
  int left;
  int right;
} Pair;

typedef struct {
  clusterRec *cluster;
  float *matrix;
  float *weights;
  int experiments;
  int total;
  int width;
  char type;
  Pair first;
  float *scores;
  size_t count;
} PairWork;

static void Advance(Pair *pair, int total){
  if (++pair->right==total){
    ++pair->left;
    pair->right=pair->left+1;
  }
}

static float Score(const PairWork *work, Pair pair){
  return CalculateCorrelation(pair.left, pair.right, work->matrix, work->experiments,
      work->weights, work->type, work->cluster->numGenes, work->cluster, work->width);
}

static size_t ScoreGroup(const PairWork *work, Pair pair, size_t remaining, float *scores){
  if (gSimd && work->type=='G' && gUsePearson && remaining>=4 &&
      work->total-pair.right>=4 &&
      ScoreFourGenes(work->matrix+pair.left*work->width,
          work->matrix+pair.right*work->width, work->experiments, work->width,
          work->weights, scores))
    return 4;
  *scores=Score(work, pair);
  return 1;
}

static void *ScoreBatch(void *context){
  const PairWork *work=context;
  Pair pair=work->first;
  size_t index;
  for (index=0; index<work->count;){
    size_t scored=ScoreGroup(work, pair, work->count-index, work->scores+index);
    index+=scored;
    while (scored--) Advance(&pair, work->total);
  }
  return NULL;
}

static void SerialPairs(PairWork *work){
  Pair pair={0, 1};
  while (pair.left<work->total-1){
    float scores[4];
    size_t index, count=ScoreGroup(work, pair, 4, scores);
    for (index=0; index<count; ++index){
      CheckToInsert(work->cluster, pair.left, pair.right, scores[index]);
      Advance(&pair, work->total);
    }
  }
}

static void ParallelPairs(PairWork *work, uint64_t remaining){
  Pair next={0, 1};
  float *scores=malloc(PAIR_BATCH*sizeof(*scores));
  if (!scores){
    SerialPairs(work);
    return;
  }
  while (remaining){
    PairWork jobs[MAX_WORKERS];
    pthread_t threads[MAX_WORKERS];
    int started[MAX_WORKERS];
    size_t batch=remaining<PAIR_BATCH ? (size_t)remaining : PAIR_BATCH;
    int workers=gThreads;
    int worker;
    size_t offset=0;
    Pair start=next;
    if (batch/MIN_PAIRS_PER_WORKER<(size_t)workers)
      workers=(int)(batch/MIN_PAIRS_PER_WORKER);
    if (!workers) workers=1;
    for (worker=0; worker<workers; ++worker){
      size_t end=batch*(worker+1)/workers;
      size_t skip=end-offset;
      jobs[worker]=*work;
      jobs[worker].first=start;
      jobs[worker].count=skip;
      jobs[worker].scores=scores+offset;
      while (skip){
        size_t inRow=(size_t)(work->total-start.right);
        if (skip<inRow){
          start.right+=(int)skip;
          break;
        }
        skip-=inRow;
        ++start.left;
        start.right=start.left+1;
      }
      started[worker]=worker+1<workers &&
          pthread_create(&threads[worker], NULL, ScoreBatch, &jobs[worker])==0;
      if (!started[worker]) ScoreBatch(&jobs[worker]);
      offset=end;
    }
    for (worker=0; worker<workers; ++worker)
      if (started[worker] && pthread_join(threads[worker], NULL)!=0)
        Error("Could not join correlation worker");
    for (offset=0; offset<batch; ++offset){
      CheckToInsert(work->cluster, next.left, next.right, scores[offset]);
      Advance(&next, work->total);
    }
    remaining-=batch;
  }
  free(scores);
}

void MakeCorrelations(clusterRec *cluster, float *dataMatrix, int numExperiments,
    float *eWeights, int total, char type, int matrixWidth){
  PairWork work={cluster, dataMatrix, eWeights, numExperiments, total, matrixWidth, type,
      {0, 1}, NULL, 0};
  uint64_t count=(uint64_t)total*(total-1)/2;
  puts("Making correlations");
  fflush(stdout);
  if (gThreads==1 || count<2*MIN_PAIRS_PER_WORKER) SerialPairs(&work);
  else ParallelPairs(&work, count);
  puts("Done Making Correlations");
  fflush(stdout);
}
