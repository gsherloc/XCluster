# XCluster user guide

## Run your first clustering

Build XCluster from the repository with a C11 compiler, Make, and POSIX threads. Run these commands from the repository root, substituting the path to your PCL file.

```sh
make
./xcluster --help
./xcluster expression.pcl
```

The last command clusters genes using uncentered correlation and writes `expression.cdt` and, when there are at least two genes, `expression.gtr` alongside the input. Experiment clustering is off by default. This example clusters both axes using centered correlation and saves the results under a separate name.

```sh
./xcluster expression.pcl --genes centered --experiments centered --output-stem centered
```

The input may be a relative or absolute path. Quote paths containing spaces. Use `--` before a positional filename that starts with a dash. By default the output stem is the input filename without its final extension. Supply a different stem for each run or use `--force` to replace existing outputs. A failed write can leave incomplete files.

## Prepare a PCL input file

Save a plain-text, tab-delimited table. In a spreadsheet, export as tab-delimited text and keep the blank cells. The simplest layout has one header row and two metadata columns before the measurements.

```text
UID	NAME	control	stress_15m	stress_30m
gene_a	Example A	1.0	2.3	3.1
gene_b		1.2		2.6
gene_c	Example C	0.8	1.1	0.5
```

Give each gene an identifier and each experiment a heading. The gene description may be empty. Leave missing measurements blank and keep their tab delimiters, including the final tab if the last measurement is missing. Zero and `99999` are ordinary numeric measurements.

### Add weights and annotations

`GWEIGHT` marks the end of the gene metadata columns. Put the experiment columns after it. Include at least one metadata column for the gene ID. You can add further columns before `GWEIGHT`, such as a description, chromosome, or functional category. Without `GWEIGHT`, XCluster uses the first two columns as metadata and gives every gene weight `1`.

`EWEIGHT` marks the end of the experiment annotation rows. Put its label in the first column and align each weight beneath its experiment. Any rows between the header and `EWEIGHT` are experiment annotations, with their labels in the first column. Without `EWEIGHT`, gene records start immediately after the header and every experiment gets weight `1`. You can omit either weight marker independently. Explicit weights must be finite and nonnegative.

```text
UID	NAME	Chromosome	GWEIGHT	control	stress_15m	stress_30m
Batch				A	A	B
Condition				mock	stress	stress
EWEIGHT				1	0.5	1
gene_a	Example A	chrI	1	1.0	2.3	3.1
gene_b		chrII	1	1.2		2.6
gene_c	Example C	chrIII	1	0.8	1.1	0.5
```

CDT output keeps the annotation headings and values. Gene annotations follow their genes when rows are reordered, and experiment annotations follow their experiments when columns are reordered.

Use `--log2` for positive values such as untransformed ratios when you want to work in log space. XCluster skips blanks and stops if a present value is zero or negative. Leave the option off for data already on a log scale. CDT files contain the transformed values when `--log2` is used.

## Choose how to cluster

| Option | When to use it |
| --- | --- |
| `--genes uncentered` or `--experiments uncentered` | Compare the direction of profiles relative to zero. This is the default for genes. |
| `--genes centered` or `--experiments centered` | Compare profiles after subtracting their means over the shared, weighted observations. |
| `--genes off` or `--experiments off` | Keep that axis in input order in a whole-matrix run. Experiments are off by default. |
| `--metric euclidean` | Group profiles by weighted mean squared difference. Use the uncentered axis settings for axes you want clustered. |

XCluster first scores pairs of expression profiles. It joins the most similar pair, represents the new group by its centroid, and scores that centroid against the remaining groups. Each centroid coordinate is the mean of the available values among its members. XCluster repeats this until it has a single tree for the selected axis. It can rotate branches at a join to place similar outermost profiles next to each other in the heatmap. Such rotations preserve the groups in the tree.

### Weights

`EWEIGHT` controls how much each experiment contributes to comparisons between genes. `GWEIGHT` controls how much each gene contributes to comparisons between experiments. A zero weight excludes the corresponding observation from those comparisons. Blank measurements are excluded from pair comparisons. Centroids average present member values, and the observation weights are applied when the centroid is compared with another profile.

Use `--weight-genes CUTOFF EXPONENT` or `--weight-experiments CUTOFF EXPONENT` to replace the corresponding weights with neighborhood-density weights in a hierarchical run. Profiles in denser neighborhoods receive less weight. The cutoff must be positive and the exponent nonnegative. The cutoff is measured in `1 - correlation` or weighted mean squared difference, according to the metric. Enable experiment clustering to calculate gene weights, and enable gene clustering to calculate experiment weights. When calculating both sets, each calculation uses the original weights on the opposite axis.

```sh
./xcluster expression.pcl --weight-experiments 0.3 1 --output-stem weighted
```

See section 4.1.5 of the [Cluster 3.0 manual](https://sources.debian.org/data/non-free/c/cluster3/1.57-1/doc/cluster3.pdf#page=19).

## Partition genes before building trees

Use one partitioning method per run. Both methods assign genes to groups and write a CDT for each group. Groups with more than two genes are passed to hierarchical clustering using your selected axis settings. Smaller groups receive a table only.

```sh
./xcluster expression.pcl --kmeans 4 --seed 42 --output-stem km
./xcluster expression.pcl --som --som-width 2 --som-height 2 --seed 42 --output-stem map
```

- **K-means** alternates between assigning genes to representative profiles and recalculating those profiles. Choose a group count no greater than the number of input genes. The example writes tables such as `km_4_k0.cdt`. The run reports an error if it reaches 1,000 iterations without stable assignments.
- **Self-organizing map (SOM)** arranges representative profiles on a rectangular grid. Training adjusts the best-matching profile and its neighbors, so nearby cells can represent similar patterns. Rows need at least three observed measurements and a range of at least one unit on the working scale. On log2 ratios, that range corresponds to a twofold difference. The example writes tables such as `map_2_2_som0.cdt` and a `map_2_2.som` grid summary.
- Use `--seed N` to repeat the initialization on the same runtime. Without a seed, partition runs use the clock by default.

## Read the results

| File | Contents |
| --- | --- |
| `.cdt` | Generalized CDT File containing the tab-delimited expression table in display order. It includes effective gene weights and an `EWEIGHT` row when any experiment weight differs from one or experiment annotations are present. Hierarchical outputs use `GENE…X` row IDs and, when experiments are clustered, an `AID` row with `ARRY…X` IDs. |
| `.gtr` | Gene tree for a clustered gene axis. |
| `.atr` | Experiment tree for a clustered experiment axis. |

Each tree line lists the new node, its two children, and their similarity at the join. Children can be leaf IDs from the CDT or IDs of earlier tree nodes. Correlation mode writes the correlation. Euclidean mode writes `1 - distance`. Keep the CDT and its companion tree files together and open the CDT in Java TreeView. [Java TreeView file formats](https://jtreeview.sourceforge.net/docs/JTVUserManual/single.html#ch2_file)

## Use multiple threads

```sh
./xcluster expression.pcl --threads 8 --output-stem parallel
```

`--threads N` accepts 1–64 and sets the worker limit for the initial pair sweep and for scoring newly formed centroids. The default is one worker. Small merge rounds run serially. Use `--merge-threads 1` to keep merge scoring single-threaded while using more workers for the initial sweep.

SIMD is automatic for eligible Pearson gene scoring on ARM64 builds with NEON. Use `--simd off` to force scalar scoring or `--merge-simd off` to use scalar scoring just during merges. Experiment comparisons and Euclidean comparisons use scalar scoring.

## Move an existing script to named options

| Legacy option | Current equivalent |
| --- | --- |
| `-f FILE` | `--input FILE` or a positional filename |
| `-g 0/1/2` | `--genes off/uncentered/centered` |
| `-e 0/1/2` | `--experiments off/uncentered/centered` |
| `-p 0/1` | `--metric euclidean/correlation` |
| `-l 1` | `--log2` |
| `-s 1 -x X -y Y` | `--som --som-width X --som-height Y` |
| `-k N` | `--kmeans N` |
| `-r 0/1` | Keep `-r 0` for the runtime’s default sequence or `-r 1` for clock seeding. Use `--seed N` to specify a seed. |
| `-u NAME` | `--output-stem NAME` |
| `-j N` | `--threads N` |
| `-v 0/1` | `--simd off/on` |

Use `./xcluster --help` for the full list. For the original explanations and historical examples, see the [Stanford XCluster manual](https://web.stanford.edu/group/sherlocklab/cluster.html) and [Stanford XCluster tutorial](https://web.stanford.edu/group/sherlocklab/tutorial.html).
