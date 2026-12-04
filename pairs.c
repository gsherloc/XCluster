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

typedef struct {
  MergeWorkers *pool;
  pthread_t thread;
  int index;
} MergeWorker;

struct MergeWorkers {
  clusterRec *cluster;
  float *matrix;
  float *weights;
  int experiments;
  int width;
  char type;
  int *partners;
  float *scores;
  int minPairsPerWorker;
  MergeWorker workers[MAX_WORKERS-1];
  int background;
  int pending;
  int generation;
  bool stopping;
  int count;
  int newNode;
  pthread_mutex_t lock;
  pthread_cond_t ready;
  pthread_cond_t finished;
};

static void ScoreMergeRange(MergeWorkers *pool, int worker){
  int totalWorkers=pool->background+1;
  int index=(int)((int64_t)pool->count*worker/totalWorkers);
  int end=(int)((int64_t)pool->count*(worker+1)/totalWorkers);
  if (gMergeSimd && pool->type=='G' && gUsePearson){
    const float *centroid=pool->matrix+pool->newNode*pool->width;
    while (end-index>=4 && ScoreFourGenesAgainstCentroid(pool->matrix, pool->width,
        pool->partners+index, centroid, pool->experiments, pool->weights, pool->scores+index)){
      index+=4;
    }
  }
  for (; index<end; ++index)
    pool->scores[index]=CalculateCorrelation(pool->partners[index], pool->newNode,
        pool->matrix, pool->experiments, pool->weights, pool->type,
        pool->cluster->numGenes, pool->cluster, pool->width);
}

static void *RunMergeWorker(void *context){
  const MergeWorker *worker=context;
  MergeWorkers *pool=worker->pool;
  int seen=0;
  pthread_mutex_lock(&pool->lock);
  while (!pool->stopping){
    while (seen==pool->generation && !pool->stopping)
      pthread_cond_wait(&pool->ready, &pool->lock);
    if (pool->stopping) break;
    seen=pool->generation;
    pthread_mutex_unlock(&pool->lock);
    ScoreMergeRange(pool, worker->index);
    pthread_mutex_lock(&pool->lock);
    if (--pool->pending==0) pthread_cond_signal(&pool->finished);
  }
  pthread_mutex_unlock(&pool->lock);
  return NULL;
}

MergeWorkers *StartMergeWorkers(clusterRec *cluster, float *matrix, int experiments,
    float *weights, int width, char type, int capacity){
  enum { MIN_MERGE_PARTNERS=32, MIN_MERGE_CELLS=16384 };
  int features=type=='G' ? experiments : cluster->numGenes;
  int minimum=1+(MIN_MERGE_CELLS-1)/features;
  int workers=gMergeThreads;
  MergeWorkers *pool;
  size_t partnerBytes, scoreBytes;
  if (minimum<MIN_MERGE_PARTNERS) minimum=MIN_MERGE_PARTNERS;
  if (workers>(capacity-2)/minimum) workers=(capacity-2)/minimum;
  if (workers<2) return NULL;
  if (!SizeMultiply((size_t)capacity, sizeof(int), &partnerBytes) ||
      !SizeMultiply((size_t)capacity, sizeof(float), &scoreBytes)) return NULL;
  pool=calloc(1, sizeof *pool);
  if (!pool) return NULL;
  pool->partners=malloc(partnerBytes);
  pool->scores=malloc(scoreBytes);
  if (!pool->partners || !pool->scores || pthread_mutex_init(&pool->lock, NULL)!=0) goto freePool;
  if (pthread_cond_init(&pool->ready, NULL)!=0) goto destroyLock;
  if (pthread_cond_init(&pool->finished, NULL)!=0) goto destroyReady;
  pool->cluster=cluster;
  pool->matrix=matrix;
  pool->weights=weights;
  pool->experiments=experiments;
  pool->width=width;
  pool->type=type;
  pool->minPairsPerWorker=minimum;
  while (pool->background<workers-1){
    MergeWorker *worker=&pool->workers[pool->background];
    worker->pool=pool;
    worker->index=pool->background;
    if (pthread_create(&worker->thread, NULL, RunMergeWorker, worker)!=0) break;
    ++pool->background;
  }
  if (pool->background) return pool;
  pthread_cond_destroy(&pool->finished);
destroyReady:
  pthread_cond_destroy(&pool->ready);
destroyLock:
  pthread_mutex_destroy(&pool->lock);
freePool:
  free(pool->scores);
  free(pool->partners);
  free(pool);
  return NULL;
}

MergeScores ScoreMergedNode(MergeWorkers *pool, int newNode, int remaining){
  int partner, count=0;
  if (!pool || remaining<pool->minPairsPerWorker*(pool->background+1))
    return (MergeScores){0};
  for (partner=0; partner<newNode; ++partner)
    if (!pool->cluster->genes[partner].joined) pool->partners[count++]=partner;
  pthread_mutex_lock(&pool->lock);
  pool->count=count;
  pool->newNode=newNode;
  pool->pending=pool->background;
  ++pool->generation;
  pthread_cond_broadcast(&pool->ready);
  pthread_mutex_unlock(&pool->lock);
  ScoreMergeRange(pool, pool->background);
  pthread_mutex_lock(&pool->lock);
  while (pool->pending) pthread_cond_wait(&pool->finished, &pool->lock);
  pthread_mutex_unlock(&pool->lock);
  return (MergeScores){pool->partners, pool->scores, count};
}

void StopMergeWorkers(MergeWorkers *pool){
  int worker;
  if (!pool) return;
  pthread_mutex_lock(&pool->lock);
  pool->stopping=true;
  pthread_cond_broadcast(&pool->ready);
  pthread_mutex_unlock(&pool->lock);
  for (worker=0; worker<pool->background; ++worker)
    if (pthread_join(pool->workers[worker].thread, NULL)!=0)
      Error("Could not join merge-scoring worker");
  pthread_cond_destroy(&pool->finished);
  pthread_cond_destroy(&pool->ready);
  pthread_mutex_destroy(&pool->lock);
  free(pool->scores);
  free(pool->partners);
  free(pool);
}
