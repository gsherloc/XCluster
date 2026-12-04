# XCluster release notes

## Unreleased

This release modernizes XCluster for macOS and Linux while retaining its tab-delimited PCL input, hierarchical clustering, k-means, self-organizing maps, and TreeView output formats. The XCluster source and its build and test scripts are now available under the [MIT License](LICENSE).

### Command line

- Run `xcluster FILE` or `xcluster -f FILE`. The build provides a `cluster` alias for existing scripts. Use `xcluster --help` for named options and their legacy short forms. The interactive prompts have been removed.
- Outputs go alongside the input. Use `--output-stem NAME` to keep multiple runs or `--force` to replace existing outputs. XCluster protects the input from being overwritten and reports output write failures with a nonzero exit status.
- Use `--seed N` to repeat a k-means or SOM run on the same runtime. The CLI rejects incompatible options, including centered correlation with the Euclidean metric.

### Clustering and output corrections

- Hierarchical weighting follows the Cluster 3.0 rules. `EWEIGHT` weights comparisons between genes, and `GWEIGHT` weights comparisons between experiments. Centroids average the observed values at each position. New optional density weighting can replace the weights for either axis.
- CDT files preserve the effective gene weights and include experiment weights when any differ from one. All-unit experiment weights remain implicit. The weighting change preserved the supplied unit-weight fixture’s CDT and GTR byte for byte in a before-and-after comparison.
- Euclidean comparisons now use weighted mean squared difference over shared observations. Tree files record `1 - distance`. Both scores and tree joins can differ from the legacy Euclidean mode.
- Blank measurements are tracked separately from numeric values such as `99999`. Pearson comparisons that overflow in single precision are retried in double precision. The first compound branch now orients its closer leaf toward its new neighbor, which can change the displayed row or column order.
- K-means fills empty groups from groups with members to spare and reports an error if assignments fail to stabilize within 1,000 iterations. SOM now uses floating-point decay for its early learning rate. Both fixes can change partition assignments for existing inputs and seeds.

### Performance

- `--threads N` sets the worker limit for both initial pair scoring and scoring new centroids during tree merges. One worker is the default. `--merge-threads N` overrides the merge setting. Tree joins and cache updates are applied in order, and cache refills avoid recalculating pairs owned by another profile.
- ARM64 builds with NEON use SIMD automatically for eligible Pearson gene scoring. Use `--simd off` to disable it or `--merge-simd` to control it separately for merge workers.

On the Gasch yeast stress-response dataset (6,139 genes × 174 experiments), eight threads completed gene clustering **4.06× as fast as the original**. Times are medians of five measured runs per configuration on an Apple Silicon Mac. Both binaries were built with Apple Clang at `-O3`. The original used the single-threaded baseline at `825b40e`, which contains one compiler compatibility fix in the experiment-clustering path. The current build used automatic SIMD and the same worker limit for both scoring phases. Every run produced byte-identical CDT and GTR files. [Dataset source](https://gen-files.princeton.edu/sgdlite/yeast_datasets/#expression)

| Configuration | Total | Initial correlations | Tree merge | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Original | 9.225 s | 3.134 s | 5.729 s | 1.00× |
| 4 threads | 2.416 s | 0.348 s | 1.698 s | 3.82× |
| 8 threads | 2.272 s | 0.211 s | 1.691 s | 4.06× |
| 12 threads | 2.294 s | 0.166 s | 1.756 s | 4.02× |

### Build and validation

- The code is organized into separate modules for CLI parsing, file I/O, scoring, hierarchical clustering, and partitioning. Builds use C11 and POSIX threads with GCC or Clang.
- `make test` runs the historical fixture, CLI and file-format tests, independent scoring and merge checks, and serial/threaded/SIMD comparisons. `make test-sanitize` runs the regression and integration suites with AddressSanitizer and UndefinedBehaviorSanitizer.

See the [user guide](USER_GUIDE.md) for input examples, option migration, and instructions for reading the results.
