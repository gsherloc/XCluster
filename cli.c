#include "cli.h"
#include "cluster.h"
#include <errno.h>
#include <limits.h>

enum {
  OPT_LOG2=256, OPT_SOM, OPT_SEED, OPT_FORCE, OPT_WEIGHT_GENES, OPT_WEIGHT_EXPERIMENTS,
  OPT_MERGE_THREADS, OPT_MERGE_SIMD
};

enum { SIMD_OFF, SIMD_ON, SIMD_AUTO };

static const struct {
  const char *name;
  int key;
} longOptions[]={
  {"help", 'h'}, {"input", 'f'}, {"genes", 'g'}, {"experiments", 'e'},
  {"metric", 'p'}, {"log2", OPT_LOG2}, {"som", OPT_SOM}, {"som-width", 'x'},
  {"som-height", 'y'}, {"kmeans", 'k'}, {"seed", OPT_SEED},
  {"output-stem", 'u'}, {"threads", 'j'}, {"simd", 'v'}, {"force", OPT_FORCE},
  {"merge-threads", OPT_MERGE_THREADS},
  {"merge-simd", OPT_MERGE_SIMD},
  {"weight-genes", OPT_WEIGHT_GENES}, {"weight-experiments", OPT_WEIGHT_EXPERIMENTS}
};

static void PrintHelp(FILE *stream){
  fputs(
    "Usage: xcluster [options] FILE\n"
    "       xcluster -f FILE [options]\n\n"
    "Clustering\n"
    "  --genes off|uncentered|centered        Gene clustering (default uncentered)\n"
    "  --experiments off|uncentered|centered  Experiment clustering (default off)\n"
    "  --metric correlation|euclidean        Comparison metric (default correlation)\n"
    "  --log2                                Log2-transform input measurements\n"
    "  --weight-genes CUTOFF EXPONENT         Calculate gene weights for experiment clustering\n"
    "  --weight-experiments CUTOFF EXPONENT   Calculate experiment weights for gene clustering\n\n"
    "Partitioning\n"
    "  --som                                 Use a self-organizing map\n"
    "  --som-width N, --som-height N          SOM dimensions (default 1 by 1)\n"
    "  --kmeans N                            Partition into N k-means clusters\n"
    "  --seed N                              Set a repeatable partitioning seed\n\n"
    "Input, output and performance\n"
    "  -f, --input FILE                      Read a tab-delimited PCL file\n"
    "  -u, --output-stem STEM                Name outputs STEM in the input directory\n"
    "  --force                               Replace existing output files\n"
    "  -j, --threads N                       Workers for both scoring phases (1-64, default 1)\n"
    "  --merge-threads N                     Override the worker count for merge scoring\n"
    "  --simd auto|on|off                     SIMD for both phases (default auto)\n"
    "                                         ARM64 Pearson gene scores use NEON when available\n"
    "  --merge-simd auto|on|off                Override SIMD for parallel merge scoring\n"
    "  -h, --help                            Show this help\n\n"
    "Legacy short options\n"
    "  -g 0|1|2  Genes: off, uncentered, centered\n"
    "  -e 0|1|2  Experiments: off, uncentered, centered\n"
    "  -p 0|1    Metric: Euclidean, correlation\n"
    "  -l 0|1    Log2 transform off/on       -v 0|1  SIMD off/on\n"
    "  -s 0|1    SOM off/on                  -k N    K-means clusters\n"
    "  -x N      SOM width                   -y N    SOM height\n"
    "  -r 0|1    Use default seed or seed from clock (default 1)\n\n"
    "Example: xcluster --genes centered --threads 4 --output-stem result data.pcl\n",
    stream);
}

static unsigned long OptionNumber(const char *option, const char *value,
    unsigned long minimum, unsigned long maximum){
  char *end;
  unsigned long number;
  if (*value<'0' || *value>'9') Error("Invalid value for %s: %s", option, value);
  errno=0;
  number=strtoul(value, &end, 10);
  if (*end || errno || number<minimum || number>maximum)
    Error("Invalid value for %s: %s", option, value);
  return number;
}

static int OptionChoice(const char *option, const char *value, const char *const *choices, int count){
  int index;
  for (index=0; index<count; ++index)
    if (!strcmp(value, choices[index])) return index;
  Error("Invalid value for %s: %s. See --help.", option, value);
  return 0;
}

static void SetInput(char **input, char *value){
  if (*input) Error("Specify just one input file");
  if (!*value) Error("The input filename cannot be empty");
  *input=value;
}

static void SetDensity(DensityOptions *density, const char *option, char *cutoff, char *exponent){
  density->cutoff=StringToReal(cutoff);
  density->exponent=StringToReal(exponent);
  if (density->cutoff<=0 || density->exponent<0)
    Error("%s requires a positive cutoff and a nonnegative exponent", option);
}

static int FindOption(const char *name, size_t length){
  size_t index;
  if (length==2 && strchr("hfgeplrsjvxyku", name[1])) return name[1];
  if (length<3 || name[1]!='-') return 0;
  for (index=0; index<sizeof longOptions/sizeof longOptions[0]; ++index){
    const char *option=longOptions[index].name;
    if (strlen(option)==length-2 && !strncmp(option, name+2, length-2))
      return longOptions[index].key;
  }
  return 0;
}

char *ParseOptions(int argc, char **argv, RunOptions *options){
  static const char *const axisModes[]={"off", "uncentered", "centered"};
  static const char *const metrics[]={"euclidean", "correlation"};
  static const char *const simdModes[]={"off", "on", "auto"};
  char *input=NULL;
  int som=0, centroids=0, dimensionsSet=0, randomizeSet=0, positional=0;
  int mergeThreads=0, simdMode=SIMD_AUTO, mergeSimdMode=-1;
  int index;
  if (argc==1){
    PrintHelp(stderr);
    exit(1);
  }
  for (index=1; index<argc; ++index){
    char *argument=argv[index];
    char *value=NULL;
    int longForm=argument[0]=='-' && argument[1]=='-';
    int key, mode;
    if (!positional && !strcmp(argument, "--")){
      positional=1;
      continue;
    }
    if (positional || argument[0]!='-' || !argument[1]){
      SetInput(&input, argument);
      continue;
    }
    if (longForm) value=strchr(argument, '=');
    key=FindOption(argument, value ? (size_t)(value-argument) : strlen(argument));
    if (!key) Error("Unknown option: %s. See --help.", argument);
    if (key=='h' || key==OPT_LOG2 || key==OPT_SOM || key==OPT_FORCE){
      if (value) Error("Option does not take a value: %s", argument);
      switch (key){
      case 'h': PrintHelp(stdout); exit(0);
      case OPT_LOG2: gLogData=1; break;
      case OPT_SOM: som=1; break;
      case OPT_FORCE: gForce=1; break;
      }
      continue;
    }
    if (value) ++value;
    else{
      if (++index==argc) Error("Expected a value for %s. See --help.", argument);
      value=argv[index];
    }
    switch (key){
    case 'f': SetInput(&input, value); break;
    case 'g':
    case 'e':
      mode=longForm ? OptionChoice(argument, value, axisModes, 3) : (int)OptionNumber(argument, value, 0, 2);
      if (key=='g'){
        gShouldClusterGenes=mode!=0;
        kgCentered=mode==2;
      }else{
        gShouldClusterExperiments=mode!=0;
        keCentered=mode==2;
      }
      break;
    case 'p':
      gUsePearson=longForm ? OptionChoice(argument, value, metrics, 2) : (int)OptionNumber(argument, value, 0, 1);
      break;
    case 'l': gLogData=(int)OptionNumber(argument, value, 0, 1); break;
    case 'r': gRandomize=(int)OptionNumber(argument, value, 0, 1); randomizeSet=1; break;
    case 'j': gThreads=(int)OptionNumber(argument, value, 1, 64); break;
    case OPT_MERGE_THREADS: mergeThreads=(int)OptionNumber(argument, value, 1, 64); break;
    case OPT_MERGE_SIMD: mergeSimdMode=OptionChoice(argument, value, simdModes, 3); break;
    case 'v':
      simdMode=longForm ? OptionChoice(argument, value, simdModes, 3) : (int)OptionNumber(argument, value, 0, 1);
      break;
    case 's': som=(int)OptionNumber(argument, value, 0, 1); break;
    case 'x': options->width=(int)OptionNumber(argument, value, 1, INT_MAX); dimensionsSet=1; break;
    case 'y': options->height=(int)OptionNumber(argument, value, 1, INT_MAX); dimensionsSet=1; break;
    case 'k': centroids=(int)OptionNumber(argument, value, 1, INT_MAX); break;
    case 'u':
      if (!*value || strchr(value, '/')) Error("%s requires a filename stem", argument);
      gPrefix=value;
      gUID=1;
      break;
    case OPT_SEED:
      gSeed=(unsigned int)OptionNumber(argument, value, 0, UINT_MAX);
      gHasSeed=1;
      break;
    case OPT_WEIGHT_GENES:
    case OPT_WEIGHT_EXPERIMENTS:
      if (++index==argc) Error("%s requires a cutoff and an exponent", argument);
      SetDensity(key==OPT_WEIGHT_GENES ? &options->genes : &options->experiments,
          argument, value, argv[index]);
      break;
    }
  }
  if (!input) Error("Specify an input file. See --help.");
  gMergeThreads=mergeThreads ? mergeThreads : gThreads;
  if (mergeSimdMode==SIMD_ON && gMergeThreads<2)
    Error("--merge-simd on requires at least two merge threads");
  gSimd=GeneSimdAvailable() && simdMode!=SIMD_OFF;
  gMergeSimd=gMergeThreads>1 && GeneSimdAvailable() &&
      (mergeSimdMode<0 ? simdMode : mergeSimdMode)!=SIMD_OFF;
  if (som && centroids) Error("Choose either --som or --kmeans");
  if (dimensionsSet && !som) Error("SOM dimensions require --som");
  if (gHasSeed && randomizeSet) Error("Choose either --seed or -r");
  if (gHasSeed && !som && !centroids) Error("--seed requires --som or --kmeans");
  if (!gUsePearson && (kgCentered || keCentered)) Error("Centered modes require the correlation metric");
  if ((som || centroids) && (options->genes.cutoff || options->experiments.cutoff))
    Error("Automatic weighting requires hierarchical clustering");
  if (options->genes.cutoff && !gShouldClusterExperiments)
    Error("--weight-genes requires experiment clustering");
  if (options->experiments.cutoff && !gShouldClusterGenes)
    Error("--weight-experiments requires gene clustering");
  if (som && options->width>INT_MAX/options->height) Error("SOM dimensions are too large");
  gPartition=som ? 1 : (centroids ? 2 : 0);
  if (centroids) options->width=centroids;
  return input;
}
