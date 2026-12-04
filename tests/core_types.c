#include "../cluster.h"
#include <limits.h>

int main(void){
  size_t result;
  if (!SizeAdd(SIZE_MAX-1, 1, &result) || result!=SIZE_MAX ||
      SizeAdd(SIZE_MAX, 1, &result) ||
      !SizeMultiply(0, SIZE_MAX, &result) || result!=0 ||
      !SizeMultiply(SIZE_MAX/2, 2, &result) || result!=SIZE_MAX-1 ||
      SizeMultiply(SIZE_MAX/2+1, 2, &result)){
    fputs("Unexpected result at a checked-size boundary\n", stderr);
    return EXIT_FAILURE;
  }
#if INT_MAX>=16777217
  const int index=16777217;
  nodeRec leaf={.leafIndex=index};
  nodeRec join={.joiningCorr=0.5f, .left=&leaf};
  if ((int)join.left->leafIndex!=index || join.joiningCorr!=0.5f){
    fputs("Leaf ID or join score was rounded\n", stderr);
    return EXIT_FAILURE;
  }
#endif
  return EXIT_SUCCESS;
}
