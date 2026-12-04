#include "../cluster.h"

int main(void){
  const struct {
    int iteration;
    float expected;
  } cases[]={
    {0, 0.9f},
    {500, 0.45f},
    {999, 0.0009f},
    {1000, 0.01f},
    {3000, 0.005f}
  };
  size_t index;
  for (index=0; index<sizeof cases/sizeof cases[0]; ++index){
    float actual=SOMLearningRate(cases[index].iteration, 100000);
    if (!(fabsf(actual-cases[index].expected)<=1e-7f)){
      fprintf(stderr, "SOM iteration %d: expected %g, got %g\n",
          cases[index].iteration, cases[index].expected, actual);
      return EXIT_FAILURE;
    }
  }
  return EXIT_SUCCESS;
}
