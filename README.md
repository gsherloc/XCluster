# XCluster

XCluster clusters tab-delimited microarray expression data and writes TreeView-compatible CDT, GTR and ATR files. The default run uses uncentered correlation to cluster genes. Centered correlation, Euclidean similarity, experiment clustering, k-means and self-organizing maps remain available.

```sh
make
./cluster -h
./cluster -f expression.pcl -g 2 -e 2
./cluster -f expression.pcl -u parallel -j 4 -v 1
make test
```

Build with a C compiler, Make and POSIX threads. Outputs go in the input directory. Use `-u` to set a separate output stem for each run. The [XCluster manual](https://web.stanford.edu/group/sherlocklab/cluster.html) and [PCL tutorial](https://web.stanford.edu/group/sherlocklab/tutorial.html) describe the legacy formats.

Use `-j N` to opt into parallel scoring of the initial pair sweep. Workers share a bounded 1 MiB score buffer and replay scores on the main thread in legacy pair order. This preserves tie handling and the 13-entry per-profile correlation cache. The merge loop remains serial. Use `-v 1` to opt into ARM64 NEON for initial gene correlations. Each lane scores a different pair, with accumulations in experiment order. Other architectures, experiment correlations, Euclidean similarity and groups of fewer than four scores use the scalar path.

## Baseline and validation

- `9c0e261` imports the six attached files without content changes. `825b40e` replaces one obsolete lvalue cast to let the original program compile with Apple Clang. The same legacy Makefile builds this baseline.
- The supplied CDT matched the baseline byte for byte. All 799 GTR nodes and child IDs matched in order. Eleven printed scores differed by 0.000001. The test allows a score tolerance of 0.000002 and compares modern scalar, threaded and SIMD outputs byte for byte on the same build.
- `make test` runs the historical fixture checks and the Python 3 integration suite. Small synthetic PCL inputs check weighted Pearson scores against independently calculated results, Euclidean merge scores, tree structure, preservation of CDT cells and labels, log transformation, partition membership, and parser and CLI rejection paths. Seeded and tie-heavy inputs check that threading and SIMD preserve the serial output.
- `make test-sanitize` builds an isolated binary and runs both suites with AddressSanitizer and UndefinedBehaviorSanitizer. The integration tests caught a use-after-free when SOM filtering dropped a row and a k-means output collision when using `-u`. Both cases have regression coverage.
- Audit fixes include removing interactive `gets` calls, bounding PCL fields and matrix dimensions, validating experiment weights and partition sizes, fixing all-missing SOM row scanning and k-means assignment initialization, bounding filename formatting, preventing accidental writes over the input, and avoiding a zero divisor in the Euclidean tree writer.
- Remaining audit areas include the legacy sparse cache's insertion and replenishment rules, merge weighting with non-unit weights, recursion depth for very large trees, and floating-point behavior for extreme inputs. The independent weighted Pearson oracle covers pair scores. Multi-merge behavior still relies on fixture and structural checks.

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

## License

The XCluster source and build and test scripts are available under the [MIT License](LICENSE). The supplied PCL, CDT and GTR fixtures have a separate publication status. Confirm permission to share those files before publishing the repository or any history that includes them.
