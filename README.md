# XCluster

XCluster clusters tab-delimited microarray expression data and writes TreeView-compatible CDT, GTR and ATR files. The default run uses uncentered correlation to cluster genes. Centered correlation, Euclidean similarity, experiment clustering, k-means and self-organizing maps remain available.

See the [user guide](USER_GUIDE.md) for PCL examples, clustering options, and output formats, and the [release notes](RELEASE_NOTES.md) for changes from the original and the latest benchmark.

```sh
make
./xcluster -h
./xcluster expression.pcl --genes centered --experiments centered
./xcluster expression.pcl --output-stem parallel --threads 4
./xcluster expression.pcl --output-stem partitions --kmeans 4 --seed 42
make test
```

Build with a C11 compiler, Make and POSIX threads. The build creates `xcluster` and a `cluster` alias for existing scripts. Use `--help` for named options and their legacy short forms. Supply the PCL filename directly or use `-f` / `--input`. Use `--` before a positional filename that begins with a dash. Outputs go in the input directory. `--output-stem` (or `-u`) names a separate set of results, and `--force` explicitly replaces existing files. Hierarchical clustering checks for collisions before writing any of its output files. A write failure returns a nonzero exit status and can leave an incomplete file.

`--seed N` makes SOM or k-means initialization repeatable on the same runtime. Legacy `-r 0` uses the runtime's default random sequence, and `-r 1` seeds from the clock. Options that have no meaning for the selected mode, such as SOM dimensions without SOM or centered correlation with Euclidean distance, now report an error.

K-means repopulates empty clusters by moving a poorly matched member from a cluster with members to spare. Comparisons without shared, positively weighted measurements do not compete with valid scores. K-means reports an error if assignments have not stabilized within 1,000 iterations. SOM's early learning rate decreases linearly over the first 1,000 iterations. These corrections can change partition assignments for the same seed.

Use `--threads N` (or `-j N`) to set the maximum worker count for both the initial pair sweep and scoring new centroids during merges. The default is one thread. The initial sweep uses a bounded 1 MiB score buffer, and the main thread inserts scores in legacy pair order.

`--merge-threads N` overrides the shared count for merge scoring, regardless of option order. Use `--merge-threads 1` to keep the merge phase single-threaded. A worker pool is reused for each clustered axis. Merge selection, centroid construction, cache insertion and refills stay serial. The main thread applies the scores in the same order as the serial path. The code uses linear scratch storage for the scores and switches back to serial scoring for small rounds.

SIMD defaults to `--simd auto`. ARM64 builds with NEON use it automatically for the initial Pearson gene sweep and in parallel gene merge workers. Use `--simd off` (or `-v 0`) to disable it for both phases. `--merge-simd auto|on|off` overrides that setting for the merge workers. Each pair keeps its scalar operand and accumulation order. Experiment correlations, Euclidean scoring, small merge rounds, cache refills, and builds without NEON use scalar scoring.

## Weighting

XCluster follows the [Cluster 3.0 manual’s weighting and centroid rules](https://sources.debian.org/data/non-free/c/cluster3/1.57-1/doc/cluster3.pdf#page=19). `EWEIGHT` weights observations when comparing genes and `GWEIGHT` weights observations when comparing experiments. A centroid averages the present values from its members at each position. The observation weights are applied when comparing that centroid with another profile.

A PCL file may omit either weight marker to use unit weights for that axis. Add gene metadata columns before `GWEIGHT` and experiment annotation rows before `EWEIGHT`. The CDT preserves these annotations and their headings in display order. It includes the effective gene weights and writes an `EWEIGHT` row when any experiment weight differs from one or experiment annotations are present.

Euclidean mode uses the weighted mean squared difference over shared measurements and writes `1 - distance` as the tree similarity. This changes scores and can change joins compared with the legacy inverse-distance calculation. The Pearson path retains XCluster’s original fallback scores for undefined correlations.

Optional `--weight-genes CUTOFF EXPONENT` and `--weight-experiments CUTOFF EXPONENT` compute neighborhood-density weights before hierarchical clustering. Each option replaces the corresponding input weights for clustering. When both are selected, each density calculation uses the original input weights on the opposite axis. The cutoff is in units of the selected distance, including `1 - correlation` in correlation mode.

On the supplied 800-gene fixture, all 800 gene weights and 82 experiment weights are 1. The default run produces byte-identical CDT and GTR files before and after the weighting change. Enabling `--weight-experiments 0.3 1` on the same input retains 397 of the 799 original internal groups, counting a group by its member genes regardless of branch orientation.

## Baseline and validation

The build selects C11 and enables strict warnings for GCC and Clang. Leaf IDs are integers separate from merge scores. Checked sizing covers expression matrices and major allocation counts. The code keeps the existing signed matrix-offset limit and supports GCC 13 without C23 headers.

- `9c0e261` imports the six attached files without content changes. `825b40e` replaces one obsolete lvalue cast to let the original program compile with Apple Clang. The same legacy Makefile builds this baseline.
- The supplied CDT matched the baseline byte for byte. All 799 GTR nodes and child IDs matched in order. Eleven printed scores differed by 0.000001. The test allows a score tolerance of 0.000002 and compares modern scalar, threaded and SIMD outputs byte for byte on the same build.
- `make test` runs the historical fixture checks and the Python 3 integration suite. Small synthetic PCL inputs check weighted Pearson scores against independently calculated results, Euclidean merge scores, tree structure, preservation of CDT cells and labels, log transformation, partition membership, and parser and CLI rejection paths. Seeded and tie-heavy inputs check that threading and SIMD preserve the serial output.
- `make test-sanitize` builds an isolated binary and runs both suites with AddressSanitizer and UndefinedBehaviorSanitizer. The integration tests caught a use-after-free when SOM filtering dropped a row and a k-means output collision when using `-u`. Both cases have regression coverage.
- Audit fixes include removing interactive `gets` calls, bounding PCL fields and matrix dimensions, validating experiment weights and partition sizes, fixing all-missing SOM row scanning and k-means assignment initialization, bounding filename formatting, preventing accidental writes over the input, and avoiding a zero divisor in the Euclidean tree writer.
- Numerical checks cover non-unit weights and missing values through a second merge on both axes, plus automatically calculated weights against an independent density calculation. The exhaustive merge checker keeps every active pair, rebuilds centroids from original members, and checks each chosen merge and displayed score. It accepts alternative ties within its numeric tolerance. The normal suite checks 72 trees across both axes and three metrics. The extended 180-seed pass checked 1,080 trees without a discrepancy. Recursion depth for very large trees and floating-point behavior for extreme inputs remain open.
- The cache compares incoming scores with the current tail even when the list has spare slots. This keeps discarded candidates at or below the cached tail at the time they were skipped. Refilling when the list runs empty is what lets those discarded candidates compete again. Admitting weaker candidates merely to fill spare slots would require tracking the highest omitted score or changing the refill trigger.
- If a Pearson calculation overflows in single precision, XCluster retries that comparison in double precision, including for SIMD lanes. The merge search requires a finite candidate. If a centroid sum itself overflows, XCluster reports an error.
- Blank expression fields use a reserved IEEE binary32 representation. Numeric measurements and calculated centroids of `99999` remain valid. The suite checks that value in scalar and SIMD runs, verifies the leaf ordering of the first merged branch on both axes, and simulates truncated CDT, GTR and ATR writes.

## Performance

From the repository root, use Python 3 to compare the runnable legacy baseline with the current build:

```sh
baseline=$(mktemp -d)
git archive 825b40e | tar -x -C "$baseline"
make -C "$baseline"
make
python3 tests/benchmark.py --legacy "$baseline/cluster" --rows 4800 --repeats 3
```

The benchmark cycles through configurations after a warm-up, uses distinct IDs on repeated fixture rows, and checks their resulting output files. Darwin's sampling profiler could not attach in this environment, so phase times are wall-clock measurements between the program's flushed progress markers. Initial pair times include cache insertion.

Median seconds on Apple ARM64 and Apple Clang 21.0.0 at `-O3`, with 4,800 rows × 82 experiments, three measured runs and four workers:

| Mode | Total | Initial pairs | Gene merges |
| --- | ---: | ---: | ---: |
| Legacy baseline | 1.851 | 0.760 | 0.958 |
| Modern scalar | 1.895 | 0.776 | 0.983 |
| Four workers | 1.359 | 0.249 | 0.974 |
| NEON | 1.393 | 0.280 | 0.969 |
| Four workers + NEON | 1.211 | 0.112 | 0.962 |

All five modes produced identical outputs on this workload. The combined mode was 6.9× faster for initial pairs and 1.6× faster overall against modern scalar. The serial merge phase dominates the combined run. If optimizing further, measure the merge loop first and consider caching data needed by repeated correlations. Benchmark an independent larger dataset before generalizing these gains.

### Independent merge profile

The [Gasch et al. yeast stress-response PCL](https://gen-files.princeton.edu/sgdlite/yeast_datasets/#expression) contains 6,139 genes and 174 arrays. Prepare it for XCluster by inserting two empty metadata fields in the EWEIGHT row. The source file SHA-256 is `910250dd4449493eda0586af5b502f8ab03412080565f8fdee36dab95a22c2ab`. The dataset is used locally for benchmarking.

```sh
awk 'NR==2{sub(/^EWEIGHT\t/,"EWEIGHT\t\t\t")} {print}' stressResponse.pcl > gasch.pcl
make cluster-profile
./cluster-profile -f gasch.pcl -u profile -j 4 -v 1
python3 tests/benchmark.py --input gasch.pcl --reference /path/to/c086ee3/cluster --repeats 3
XCLUSTER_ORACLE_CASES=180 python3 tests/integration.py ./xcluster ClusterIntegration.test_sparse_cache_against_all_active_pairs
```

Three instrumented runs of the pre-optimization scorer showed a median of 5.449 s in cache updates, 0.036 s in merge selection, and 0.009 s in centroid construction and tree joining. Cache updates evaluated 18,834,453 pairs involving newly formed nodes and 11,001,621 pairs for cache refills. Pair timing samples pointed to scoring as the dominant cost within updates. The instrumented build reports exact call counts and samples one in 64 pair calculations. Apple Instruments was unavailable in this environment.

On Apple ARM64 with Apple Clang and `-O3`, three alternating measured runs after warm-up compared the standard builds at `-j 4 -v 1`. Skipping unused mean accumulators in scalar uncentered gene scoring brought the median serial merge time from **5.601 s to 5.137 s** (8.3% lower) and wall time from **6.309 s to 5.849 s** (7.3% lower). The CDT and GTR were byte-identical between builds.

A second experiment compared score memoization with restoring the original pair ownership rule during refills. The lower-index endpoint owns each pair during initial scoring and updates. The refill now follows that same rule and scores only live partners with a higher index. Lower-index partners retain responsibility for their pairs. The normal suite includes a case where the owner must recover a previously skipped pair after its best partner merges.

On the same Gasch input, three runs per build rotated the measurement order. Times are medians at `-j 4 -v 1`. All four builds wrote byte-identical CDT and GTR files.

| Refill policy | Scores recalculated during refills | Gene merges (s) | Wall time (s) |
| --- | ---: | ---: | ---: |
| Previous two-sided refill | 11,001,621 | 5.185 | 5.882 |
| 4 MiB score memo | 10,994,033 | 5.186 | 5.936 |
| 16 MiB score memo | 10,881,265 | 5.458 | 6.200 |
| Single-owner refill | 4,133,078 | 4.054 | 4.760 |

The memo tables recovered only 0.07% and 1.09% of scores, respectively. XCluster uses the single-owner refill, which needs no additional score storage. This comparison uses `b85d2c7` as the reference build.

### Parallel scoring during merges

On the same Gasch dataset and Mac, five measured runs per mode after warm-up used Apple Clang at `-O3`, four workers for the initial sweep, and NEON. All modes produced byte-identical CDT and GTR files.

| Mode | Gene merges (s) | Wall time (s) |
| --- | ---: | ---: |
| Previous build (`0d1df36`) | 4.098 | 4.805 |
| Current build, serial merge scoring | 4.147 | 4.838 |
| Current build, four merge-scoring workers | 2.159 | 2.864 |

Against the same build in serial mode, parallel merge scoring reduced merge time by 48% and total runtime by 41%. A separate instrumented run parallelized 18,762,443 of 18,834,453 new-centroid comparisons, with 4,133,078 refill comparisons still performed serially.

```sh
./xcluster gasch.pcl --threads 4 --merge-simd off --output-stem parallel
python3 tests/benchmark.py --input gasch.pcl --merge-threads 4 --repeats 5
```

### Cache refill experiment

The merge profiler also reports time spent dispatching and scoring new centroids, total refill time, and the remaining cache upkeep time. With four merge-scoring workers on Gasch, three instrumented runs gave a median of 0.949 s for parallel new-centroid scoring, 0.684 s for refills and 0.501 s for other upkeep, including the last serial new-centroid comparisons. Of 4,133,078 refill comparisons, 3,983,629 (96%) occurred in 1,906 refills with at least 512 candidates. On the supplied 800-gene fixture, all refills together took about 2.5 ms.

A local prototype reused the existing merge-worker pool for sufficiently large refills and kept serial cache insertion in the original order. It used a separate partner/score buffer so refill scoring could run while the main thread was replaying a new-centroid batch. The extra buffers take eight bytes per profile on the tested build, about 48 KiB on Gasch. One peak-resident-memory check increased by 96 KiB from about 14.9 MiB.

Five alternating measurements after warm-up reduced median Gasch merge time from 2.192 s to 1.802 s (18%) and total runtime from 2.895 s to 2.506 s (13%). The sample's median merge time was 32.7 ms in both builds. CDT and GTR matched byte for byte on both datasets. The prototype was evaluated separately. Refills in the standard build still run serially.

### SIMD in merge workers

On Gasch, with four threads for each phase and initial NEON enabled, five measured runs after warm-up compared scalar and NEON scoring in the same merge worker pool. Median merge time dropped from **2.280 s to 1.709 s** (25%), and total time dropped from **3.006 s to 2.431 s** (19%). The supplied 800-gene sample changed from 33 ms to 31 ms in the merge phase across three measured runs. The CDT and GTR were byte-identical on both datasets, including against the preceding build (`de6b255`).

```sh
./xcluster gasch.pcl --threads 4 --output-stem vector
python3 tests/benchmark.py --input gasch.pcl --merge-threads 4 --merge-simd --repeats 5
```

## License

The XCluster source and build and test scripts are available under the [MIT License](LICENSE). The PCL, CDT and GTR files in `fixtures/` are included with permission as historical regression data.
