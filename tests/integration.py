import collections
import itertools
import math
import os
from pathlib import Path
import random
import resource
import signal
import subprocess
import sys
import tempfile
import unittest


BINARY = Path(sys.argv.pop(1)).resolve()


def correlation(left, right, weights, centered):
    common = [
        (lhs, rhs, weight)
        for lhs, rhs, weight in zip(left, right, weights)
        if lhs is not None and rhs is not None and weight
    ]
    if not common:
        return 0
    total_weight = sum(weight for _, _, weight in common)
    left_mean = sum(lhs * weight for lhs, _, weight in common) / total_weight if centered else 0
    right_mean = sum(rhs * weight for _, rhs, weight in common) / total_weight if centered else 0
    residuals = [(lhs - left_mean, rhs - right_mean, weight) for lhs, rhs, weight in common]
    norm = math.sqrt(
        sum(weight * lhs**2 for lhs, _, weight in residuals)
        * sum(weight * rhs**2 for _, rhs, weight in residuals)
    )
    return sum(weight * lhs * rhs for lhs, rhs, weight in residuals) / norm if norm else -1


def pair_score(left, right, weights, metric):
    if metric != "euclidean":
        return correlation(left, right, weights, metric == "centered")
    common = [(lhs, rhs, weight) for lhs, rhs, weight in zip(left, right, weights)
              if lhs is not None and rhs is not None]
    total_weight = sum(weight for _, _, weight in common)
    return -sum(weight * (lhs - rhs)**2 for lhs, rhs, weight in common) / total_weight if total_weight else 0


def centroid(vectors):
    result = []
    for column in zip(*vectors):
        present = [value for value in column if value is not None]
        result.append(sum(present) / len(present) if present else None)
    return result


class ClusterIntegration(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.directory = Path(scratch.name)

    def run_cluster(self, *args, success=True, force=True):
        command = [str(BINARY), *map(str, args)]
        if force and success:
            command.insert(1, "--force")
        result = subprocess.run(
            command, cwd=self.directory,
            capture_output=True, text=True, timeout=30,
        )
        if success:
            self.assertEqual(result.returncode, 0, (args, result.stdout, result.stderr))
        else:
            self.assertEqual(result.returncode, 1, (args, result.stdout, result.stderr))
            self.assertTrue(result.stderr or "Usage:" in result.stdout)
        return result

    def write_pcl(self, rows, experiment_weights=None, gene_weights=None, *,
                  path="input.pcl", newline="\n", final_newline=True):
        columns = len(rows[0])
        weights = experiment_weights if experiment_weights is not None else [1] * columns
        gene_weights = gene_weights if gene_weights is not None else [1] * len(rows)
        lines = [
            ["ID", "Name", "GWEIGHT", *[f"E{column}" for column in range(columns)]],
            ["EWEIGHT", "", "", *weights],
        ]
        for index, row in enumerate(rows):
            lines.append([f"G{index}", "", gene_weights[index], *row])
        data = newline.join("\t".join("" if item is None else str(item) for item in row) for row in lines)
        target = self.directory / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes((data + (newline if final_newline else "")).encode())
        return path

    def read_table(self, name):
        return [line.split("\t") for line in (self.directory / name).read_text().splitlines()]

    def assert_tree(self, filename, leaves):
        joins = self.read_table(filename)
        self.assertEqual(len(joins), len(leaves) - 1)
        active = set(leaves)
        for number, (parent, left, right, score) in enumerate(joins, 1):
            self.assertEqual(parent, f"NODE{number}X")
            self.assertIn(left, active)
            active.remove(left)
            self.assertIn(right, active)
            active.remove(right)
            self.assertTrue(math.isfinite(float(score)))
            active.add(parent)
        self.assertEqual(active, {joins[-1][0]})
        return joins

    def assert_exhaustive_merges(self, profiles, weights, metric, leaf_prefix, joins):
        originals = {f"{leaf_prefix}{index}X": profile for index, profile in enumerate(profiles)}
        members = {name: [name] for name in originals}
        active = originals.copy()
        scores = {
            frozenset((left, right)): pair_score(active[left], active[right], weights, metric)
            for left, right in itertools.combinations(active, 2)
        }
        for step, (parent, left, right, displayed) in enumerate(joins, 1):
            actual = scores[frozenset((left, right))]
            best_pair = max(scores, key=scores.get)
            best = scores[best_pair]
            tolerance = 0.00002 * max(1, abs(best), abs(actual))
            self.assertAlmostEqual(
                actual, best, delta=tolerance,
                msg=f"step {step} joined {left}, {right} ({actual:.7g}); "
                    f"best pair {sorted(best_pair)} ({best:.7g})",
            )
            self.assertAlmostEqual(float(displayed), actual + (metric == "euclidean"), delta=tolerance)
            del active[left], active[right]
            scores = {pair: score for pair, score in scores.items() if left not in pair and right not in pair}
            members[parent] = members.pop(left) + members.pop(right)
            active[parent] = centroid([originals[member] for member in members[parent]])
            for other in active:
                if other != parent:
                    scores[frozenset((parent, other))] = pair_score(
                        active[parent], active[other], weights, metric,
                    )

    def test_sparse_cache_against_all_active_pairs(self):
        for seed in range(int(os.environ.get("XCLUSTER_ORACLE_CASES", "12"))):
            generator = random.Random(13420 + seed)
            gene_count, experiment_count = 20 + seed % 30, 16 + seed % 9
            rows = [[generator.randrange(-25, 26) if generator.randrange(7) else None
                     for _ in range(experiment_count)] for _ in range(gene_count)]
            if seed % 3 == 0:
                rows[-2:] = [rows[0][:], rows[1][:]]
            gene_weights = [generator.choice((0.5, 1, 1.5, 2)) for _ in rows]
            experiment_weights = [generator.choice((0.5, 1, 1.5, 2)) for _ in rows[0]]
            path = self.write_pcl(rows, experiment_weights, gene_weights)
            for metric, options in (
                ("uncentered", ["-g", 1, "-e", 1]),
                ("centered", ["-g", 2, "-e", 2]),
                ("euclidean", ["-p", 0, "-e", 1]),
            ):
                with self.subTest(seed=seed, metric=metric):
                    self.run_cluster("-f", path, *options)
                    for profiles, weights, leaf_prefix, suffix in (
                        (rows, experiment_weights, "GENE", "gtr"),
                        (list(zip(*rows)), gene_weights, "ARRY", "atr"),
                    ):
                        with self.subTest(axis=leaf_prefix):
                            leaves = {f"{leaf_prefix}{index}X" for index in range(len(profiles))}
                            joins = self.assert_tree(f"input.{suffix}", leaves)
                            self.assert_exhaustive_merges(profiles, weights, metric, leaf_prefix, joins)

    def test_refill_recovers_skipped_pair_after_best_partner_merges(self):
        rows = [[4, 0], [0, None], [0, 20], [10, 0]]
        for matrix, axis_flags, suffix, prefix in (
            (rows, [], "gtr", "GENE"),
            (list(zip(*rows)), ["-g", 0, "-e", 1], "atr", "ARRY"),
        ):
            with self.subTest(axis=prefix):
                path = self.write_pcl(matrix)
                self.run_cluster("-f", path, "-p", 0, *axis_flags)
                joins = self.assert_tree(f"input.{suffix}", {f"{prefix}{i}X" for i in range(4)})
                self.assertEqual(set(joins[0][1:3]), {f"{prefix}1X", f"{prefix}2X"})
                self.assertEqual(set(joins[1][1:3]), {f"{prefix}0X", f"{prefix}3X"})
                self.assertEqual(float(joins[1][-1]), -17)
                self.assert_exhaustive_merges(rows, [1, 1], "euclidean", prefix, joins)

    def test_pearson_overflow_uses_wide_scores(self):
        rows = [[1, 2, 7], [3, 4, 2], [4, -1, -2], [-2, 6, 1], [0, 3, 1]]
        for scale, weight in ((1e10, 1), (1e20, 1), (1e20, 2e38)):
            with self.subTest(scale=scale, weight=weight):
                scaled = [[value*scale for value in row] for row in rows]
                gene_weights = [weight] * len(rows)
                experiment_weights = [weight] * len(rows[0])
                path = self.write_pcl(scaled, experiment_weights, gene_weights)
                for metric, mode in (("uncentered", 1), ("centered", 2)):
                    with self.subTest(metric=metric):
                        options = ["-f", path, "-g", mode, "-e", mode]
                        self.run_cluster(*options)
                        self.run_cluster(*options, "-u", "simd", "-v", 1)
                        for vectors, weights, prefix, suffix in (
                            (rows, experiment_weights, "GENE", "gtr"),
                            (list(zip(*rows)), gene_weights, "ARRY", "atr"),
                        ):
                            leaves = {f"{prefix}{index}X" for index in range(len(vectors))}
                            joins = self.assert_tree(f"input.{suffix}", leaves)
                            self.assert_exhaustive_merges(vectors, weights, metric, prefix, joins)
                            self.assertEqual(self.read_table(f"simd.{suffix}"), joins)

    def test_out_of_range_centroid_fails_cleanly(self):
        path = self.write_pcl([[2e38, 1], [2e38, 1]])
        result = self.run_cluster("-f", path, success=False)
        self.assertIn("Centroid sum exceeded the floating-point range", result.stderr)

    def test_99999_is_a_measurement_in_scalar_simd_and_output(self):
        rows = [[99999, None, 1], [1, 2, 5], [99999, 8, None], [3, None, 9], [4, 7, 2]]
        path = self.write_pcl(rows)
        self.run_cluster(path, "-e", 1)
        self.run_cluster(path, "-e", 1, "--simd", "on", "--output-stem", "simd")
        for profiles, prefix, suffix in (
            (rows, "GENE", "gtr"), (list(zip(*rows)), "ARRY", "atr"),
        ):
            joins = self.assert_tree(f"input.{suffix}", {f"{prefix}{i}X" for i in range(len(profiles))})
            self.assert_exhaustive_merges(profiles, [1]*len(profiles[0]), "uncentered", prefix, joins)
            self.assertEqual(self.read_table(f"simd.{suffix}"), joins)
        table = self.read_table("input.cdt")
        gene_zero = next(record for record in table[2:] if record[1] == "G0")
        self.assertEqual(dict(zip(table[0][4:], gene_zero[4:])),
                         {"E0": "99999.00", "E1": "", "E2": "1.00"})

    def test_centroid_at_99999_stays_present(self):
        rows = [[99998], [100000], [100020]]
        path = self.write_pcl(rows)
        self.run_cluster(path, "--metric", "euclidean")
        joins = self.assert_tree("input.gtr", {"GENE0X", "GENE1X", "GENE2X"})
        self.assertEqual(float(joins[1][-1]), 1 - (100020 - 99999)**2)
        self.assert_exhaustive_merges(rows, [1], "euclidean", "GENE", joins)

    def test_first_merged_branch_places_the_closer_leaf_next_to_the_new_partner(self):
        for outsider, closer_index in ((10, 1), (-10, 0)):
            rows = [[0], [2], [outsider]]
            for matrix, flags, suffix, prefix in (
                (rows, [], "gtr", "GENE"),
                (list(zip(*rows)), ["--genes", "off", "--experiments", "uncentered"], "atr", "ARRY"),
            ):
                with self.subTest(outsider=outsider, axis=prefix):
                    path = self.write_pcl(matrix)
                    self.run_cluster(path, "--metric", "euclidean", *flags)
                    joins = self.assert_tree(f"input.{suffix}", {f"{prefix}{i}X" for i in range(3)})
                    self.assertEqual(set(joins[0][1:3]), {f"{prefix}0X", f"{prefix}1X"})
                    self.assertEqual(set(joins[1][1:3]), {"NODE1X", f"{prefix}2X"})
                    self.assert_exhaustive_merges(rows, [1], "euclidean", prefix, joins)
                    table = self.read_table("input.cdt")
                    order = [record[0] for record in table[1:]] if suffix == "gtr" else table[1][4:]
                    self.assertEqual(abs(order.index(f"{prefix}{closer_index}X") -
                                         order.index(f"{prefix}2X")), 1)

    def test_weighted_gene_correlation(self):
        cases = [
            ([1, None, -3, 4, 8], [2, 20, -1, -5, None], [1, 1, 0.5, 3, 1]),
            ([3, 3, 3], [1, 2, 3], [1, 1, 1]),
            ([None, 1], [2, None], [1, 1]),
            ([1, 2, 3], [5, 1, 2], [1, 0, 2]),
        ]
        for left, right, weights in cases:
            for centered in (False, True):
                with self.subTest(left=left, right=right, weights=weights, centered=centered):
                    path = self.write_pcl([left, right], weights)
                    self.run_cluster("-f", path, "-g", 2 if centered else 1)
                    joins = self.assert_tree("input.gtr", {"GENE0X", "GENE1X"})
                    self.assertAlmostEqual(
                        float(joins[0][-1]), correlation(left, right, weights, centered), delta=0.000002,
                    )

    def test_weighted_experiment_correlation(self):
        rows = [[1, 2], [None, 20], [-3, -1], [4, -5], [8, None]]
        weights = [1, 1, 0.5, 3, 1]
        path = self.write_pcl(rows, gene_weights=weights)
        left, right = zip(*rows)
        for centered in (False, True):
            with self.subTest(centered=centered):
                self.run_cluster("-f", path, "-g", 0, "-e", 2 if centered else 1)
                joins = self.assert_tree("input.atr", {"ARRY0X", "ARRY1X"})
                self.assertAlmostEqual(
                    float(joins[0][-1]), correlation(left, right, weights, centered), delta=0.000002,
                )
        self.assertFalse((self.directory / "input.gtr").exists())

    def test_euclidean_merge_and_score_normalization(self):
        path = self.write_pcl([[1], [2], [5]])
        self.run_cluster("-f", path, "-p", 0)
        first, last = self.assert_tree("input.gtr", {"GENE0X", "GENE1X", "GENE2X"})
        self.assertEqual(set(first[1:3]), {"GENE0X", "GENE1X"})
        self.assertEqual(set(last[1:3]), {"NODE1X", "GENE2X"})
        self.assertAlmostEqual(float(first[-1]), 1 - (2 - 1)**2, delta=0.000002)
        self.assertAlmostEqual(float(last[-1]), 1 - (5 - (1 + 2) / 2)**2, delta=0.000002)

    def test_centroids_average_present_values_on_both_axes(self):
        rows = [[1, 1, None], [1, 2, 1], [3, 1, 1]]
        expected = correlation([1, 1.5, 1], rows[2], [1, 1, 1], False)
        for axis, matrix, weights, options, suffix, label in (
            ("gene", rows, {"gene_weights": [2, 1, 1]}, [], "gtr", "GENE"),
            ("experiment", list(zip(*rows)), {"experiment_weights": [2, 1, 1]},
             ["-g", 0, "-e", 1], "atr", "ARRY"),
        ):
            with self.subTest(axis=axis):
                path = self.write_pcl(matrix, **weights)
                self.run_cluster("-f", path, *options)
                first, last = self.assert_tree(f"input.{suffix}", {f"{label}{i}X" for i in range(3)})
                self.assertEqual(set(first[1:3]), {f"{label}0X", f"{label}1X"})
                self.assertAlmostEqual(float(last[-1]), expected, delta=0.000002)

    def test_euclidean_weights_and_exact_matches(self):
        measurements = [[0, 0, 8], [1, 4, None]]
        weights = [3, 1, 7]
        path = self.write_pcl(measurements, experiment_weights=weights)
        self.run_cluster("-f", path, "-p", 0)
        score = float(self.read_table("input.gtr")[0][-1])
        self.assertEqual(score, 1 - (3 * (1 - 0)**2 + (4 - 0)**2) / (3 + 1))
        path = self.write_pcl(list(zip(*measurements)), gene_weights=weights)
        self.run_cluster("-f", path, "-p", 0, "-g", 0, "-e", 1)
        self.assertEqual(float(self.read_table("input.atr")[0][-1]), score)
        path = self.write_pcl([[1], [1], [2]])
        self.run_cluster("-f", path, "-p", 0)
        first = self.read_table("input.gtr")[0]
        self.assertEqual(set(first[1:3]), {"GENE0X", "GENE1X"})
        self.assertEqual(float(first[-1]), 1)

    def test_automatic_weights_match_independently_computed_weights(self):
        rows = [[1, 1, 2], [1, 1, 2], [3, 4, 4], [4, 2, 1]]
        cutoff, exponent = 6, 2

        def density_weights(vectors):
            def distance(left, right):
                return sum((a - b)**2 for a, b in zip(left, right)) / len(left)

            return [
                1 / sum(max(0, 1 - distance(left, right) / cutoff)**exponent for right in vectors)
                for left in vectors
            ]

        original = self.write_pcl(rows)
        manual = self.write_pcl(rows, path="manual.pcl", gene_weights=density_weights(rows),
                                experiment_weights=density_weights(list(zip(*rows))))
        self.run_cluster("-f", original, "-p", 0, "-e", 1)
        self.run_cluster("-f", original, "-p", 0, "-e", 1, "-u", "automatic",
                         "--weight-genes", cutoff, exponent, "--weight-experiments", cutoff, exponent)
        self.run_cluster("-f", manual, "-p", 0, "-e", 1)
        for suffix in ("gtr", "atr"):
            automatic = self.read_table(f"automatic.{suffix}")
            expected = self.read_table(f"manual.{suffix}")
            self.assertNotEqual(automatic, self.read_table(f"input.{suffix}"))
            self.assertEqual(len(automatic), len(expected))
            for actual_join, expected_join in zip(automatic, expected):
                self.assertEqual(actual_join[:3], expected_join[:3])
                self.assertAlmostEqual(float(actual_join[-1]), float(expected_join[-1]), delta=0.000002)

    def test_omitted_weights_match_explicit_unit_weights(self):
        rows = [[1, None, 4], [2, 3, None], [-1, 6, 3], [5, 3, 8]]
        source = self.write_pcl(rows, path="explicit.pcl")
        original = self.read_table(source)
        flags = ["--experiments", "uncentered"]
        self.run_cluster(source, *flags)
        for gene_weights, experiment_weights in ((False, False), (True, False), (False, True)):
            with self.subTest(gene_weights=gene_weights, experiment_weights=experiment_weights):
                table = [row[:] for row in original]
                if not experiment_weights:
                    del table[1]
                if not gene_weights:
                    for row in table:
                        del row[2]
                path = self.directory / "implicit.pcl"
                path.write_bytes("\r\n".join("\t".join(row) for row in table).encode())
                self.run_cluster(path, *flags)
                for extension in ("cdt", "gtr", "atr"):
                    self.assertEqual(
                        path.with_suffix(f".{extension}").read_bytes(),
                        (self.directory / source).with_suffix(f".{extension}").read_bytes(),
                    )

    def test_extended_pcl_preserves_annotations_through_reordering(self):
        rows = [[8, 1, 4], [1, 9, None], [7, 1, 5], [2, 7, 1]]
        source = self.write_pcl(rows, [0.5, 2, 1], [1, 2, 3, 4], path="plain.pcl")
        plain = self.read_table(source)
        gene_annotations = {row[0]: [f"chr{index+1}", "" if index == 2 else f"group {index}"]
                            for index, row in enumerate(plain[2:])}
        headings = ["Location", "Group"]
        annotations = {
            "Batch": ["", "sequencer", "", "", "B1", "B2", "B3"],
            "Treatment": ["", "", "", "", "mock", "", "treated"],
        }
        table = [plain[0][:2] + headings + plain[0][2:]]
        table.extend([[label, *fields] for label, fields in annotations.items()])
        table.append(plain[1][:2] + ["", ""] + plain[1][2:])
        table.extend([row[:2] + gene_annotations[row[0]] + row[2:] for row in plain[2:]])
        path = self.directory / "extended.pcl"
        path.write_text("\n".join("\t".join(row) for row in table), encoding="utf-8")
        flags = ["--genes", "centered", "--experiments", "uncentered"]
        self.run_cluster(source, *flags)
        self.run_cluster(path, *flags)
        for extension in ("gtr", "atr"):
            self.assertEqual(path.with_suffix(f".{extension}").read_bytes(),
                             (self.directory / source).with_suffix(f".{extension}").read_bytes())
        cdt = self.read_table("extended.cdt")
        self.assertTrue(all(len(row) == len(cdt[0]) for row in cdt))
        self.assertEqual(cdt[0][3:6], headings + ["GWEIGHT"])
        order = [plain[0][3:].index(experiment) for experiment in cdt[0][6:]]
        self.assertNotEqual(order, list(range(len(order))))
        for row, (label, fields) in zip(cdt[2:4], annotations.items()):
            self.assertEqual(row, [label, "", *fields[:4], *[fields[4+i] for i in order]])
        for row in cdt[5:]:
            self.assertEqual(row[3:5], gene_annotations[row[1]])
        stripped = [row[:3] + row[5:] for row in cdt[:2] + cdt[4:]]
        self.assertEqual(stripped, self.read_table("plain.cdt"))

    def test_annotation_rows_with_implicit_gene_weights(self):
        path = self.directory / "annotated.pcl"
        path.write_text(
            "UID\tName\tE0\tE1\n"
            "Condition\tmetadata\tcontrol\ttreatment\n"
            "EWEIGHT\t\t1\t1\n"
            "G1\tExample\t2\t5",
            encoding="utf-8",
        )
        self.run_cluster(path)
        self.assertEqual(self.read_table("annotated.cdt"), [
            ["GID", "UID", "Name", "GWEIGHT", "E0", "E1"],
            ["Condition", "", "metadata", "", "control", "treatment"],
            ["EWEIGHT", "", "", "", "1", "1"],
            ["GENE0X", "G1", "Example", "1", "2.00", "5.00"],
        ])

    def test_partition_outputs_preserve_annotations(self):
        records = [
            ["UID", "Name", "Note", "GWEIGHT", "E0", "E1", "E2"],
            ["Condition", "", "", "", "A", "B", "C"],
            ["EWEIGHT", "", "", "", "1", "1", "1"],
        ]
        profiles = [[1, 4, 8], [1, 5, 9], [1, 3, 7], [8, 4, 1], [7, 6, 1], [2, 2, 2]]
        labels = {f"G{index}": f"note {index}" for index in range(len(profiles))}
        records.extend([[gene, "", note, "1", *map(str, profile)]
                        for (gene, note), profile in zip(labels.items(), profiles)])
        path = self.directory / "partitions.pcl"
        path.write_text("\n".join("\t".join(row) for row in records), encoding="utf-8")
        for mode, options, expected in (
            ("km", ["--kmeans", 2], labels),
            ("som", ["--som"], {gene: label for gene, label in labels.items() if gene != "G5"}),
        ):
            with self.subTest(mode=mode):
                self.run_cluster(path, *options, "--seed", 42, "--output-stem", mode)
                seen = {}
                for output in self.directory.glob(f"{mode}_*.cdt"):
                    header, annotation, weights, *genes = self.read_table(output.name)
                    self.assertEqual(header[3], "Note")
                    self.assertEqual(annotation, ["Condition", "", "", "", "", "A", "B", "C"])
                    self.assertEqual(weights, ["EWEIGHT", "", "", "", "", "1", "1", "1"])
                    for record in genes:
                        self.assertEqual(len(record), len(header))
                        self.assertNotIn(record[1], seen)
                        seen[record[1]] = record[3]
                self.assertEqual(seen, expected)

    def test_line_endings_missing_values_and_log_transform(self):
        rows = [[1, None, 4], [None, 8, None]]
        expected = [
            ["GID", "ID", "Name", "GWEIGHT", "E0", "E1", "E2"],
            ["GENE0X", "G0", "", "1", "0.00", "", "2.00"],
            ["GENE1X", "G1", "", "1", "", "3.00", ""],
        ]
        for newline in ("\n", "\r\n", "\r"):
            for final_newline in (True, False):
                with self.subTest(newline=newline, final_newline=final_newline):
                    path = self.write_pcl(rows, path="data.v1/source", newline=newline,
                                          final_newline=final_newline)
                    self.run_cluster("-f", path, "-l", 1, "-g", 0)
                    self.assertEqual(self.read_table("data.v1/source.cdt"), expected)
                    self.assertFalse((self.directory / "data.v1/source.gtr").exists())
        path = self.write_pcl([[0, 2]])
        self.run_cluster("-f", path, "-l", 1, success=False)

    def test_seeded_matrix_preserves_every_leaf_and_cell(self):
        generator = random.Random(60125)
        rows = [[generator.randrange(-20, 21) if generator.randrange(8) else None
                 for column in range(17)] for gene in range(150)]
        path = self.write_pcl(rows)
        for options in ([], ["-g", 2, "-e", 2], ["-p", 0, "-e", 1]):
            with self.subTest(options=options):
                self.run_cluster("-f", path, "-u", "serial", *options)
                outputs = ["gtr", "cdt"] + (["atr"] if options else [])
                self.assert_tree("serial.gtr", {f"GENE{index}X" for index in range(len(rows))})
                table = self.read_table("serial.cdt")
                header, *records = table
                order = [int(label[1:]) for label in header[4:]]
                self.assertCountEqual(order, range(17))
                if options:
                    self.assert_tree("serial.atr", {f"ARRY{index}X" for index in range(17)})
                    self.assertEqual(records.pop(0), ["AID", "", "", "", *[f"ARRY{i}X" for i in order]])
                self.assertCountEqual([row[1] for row in records], [f"G{i}" for i in range(len(rows))])
                for gene_id, label, description, weight, *cells in records:
                    index = int(label[1:])
                    self.assertEqual((gene_id, description, weight), (f"GENE{index}X", "", "1"))
                    self.assertEqual(cells, [
                        "" if rows[index][column] is None else f"{rows[index][column]:.2f}"
                        for column in order
                    ])
                for workers, simd in [(2, 0), (4, 1), (1, 1)]:
                    self.run_cluster("-f", path, "-u", "compare", "-j", workers, "-v", simd, *options)
                    for suffix in outputs:
                        self.assertEqual(
                            (self.directory / f"compare.{suffix}").read_bytes(),
                            (self.directory / f"serial.{suffix}").read_bytes(),
                        )

    def test_partition_membership(self):
        rows = [[1, 4, 8], [2, 5, 1], [4, 1, 2], [8, 1, 5], [2, 8, 1], [None] * 3]
        path = self.write_pcl(rows)
        for stem, pattern, options, count in (
            ("kmeans", "kmeans_3_k*.cdt", ["-k", 3], 6),
            ("som", "som_2_2_som*.cdt", ["-s", 1, "-x", 2, "-y", 2], 5),
        ):
            with self.subTest(mode=stem):
                self.run_cluster("-f", path, "-u", stem, "-r", 0, *options)
                partitions = list(self.directory.glob(pattern))
                self.assertEqual(len(partitions), 3 if stem == "kmeans" else 4)
                members = collections.Counter()
                for partition in partitions:
                    members.update(row[1] for row in self.read_table(partition.name)[1:])
                self.assertEqual(members, collections.Counter(f"G{i}" for i in range(count)))

    def test_euclidean_kmeans_recovers_empty_clusters_and_converges(self):
        for rows, count in (
            ([[2], [4]], 2),
            ([[2], [2], [2]], 3),
            ([[2, None], [None, None], [4, None], [None, 3]], 3),
        ):
            with self.subTest(rows=rows):
                path = self.write_pcl(rows)
                result = self.run_cluster(path, "--kmeans", count, "--seed", 42, "--metric", "euclidean")
                self.assertIn("Converged", result.stdout)
                members = []
                for cluster in range(count):
                    records = self.read_table(f"input_{count}_k{cluster}.cdt")[1:]
                    self.assertTrue(records)
                    members.extend(record[1] for record in records)
                self.assertCountEqual(members, [f"G{i}" for i in range(len(rows))])

    def test_cdt_preserves_gene_and_experiment_weights(self):
        rows = [[1, 4, 8], [2, 5, 1], [4, 1, 2], [8, 1, 5]]
        gene_weights, experiment_weights = [0.5, 2, 0, 1.25], [0.5, 2, 1.25]
        path = self.write_pcl(rows, experiment_weights, gene_weights)

        def cdt_gene_weights(filename):
            header, *records = self.read_table(filename)
            weights = next(record for record in records if record[0] == "EWEIGHT")
            self.assertEqual(weights[:4], ["EWEIGHT", "", "", ""])
            self.assertEqual(dict(zip(header[4:], map(float, weights[4:]))),
                             {f"E{i}": weight for i, weight in enumerate(experiment_weights)})
            return {record[1]: float(record[3]) for record in records if record[0].startswith("GENE")}

        self.run_cluster(path, "--experiments", "uncentered")
        expected = {f"G{i}": weight for i, weight in enumerate(gene_weights)}
        self.assertNotEqual(self.read_table("input.cdt")[0][4:], ["E0", "E1", "E2"])
        self.assertEqual(cdt_gene_weights("input.cdt"), expected)
        self.run_cluster(path, "--kmeans", 4, "--seed", 42)
        partitions = {}
        for index in range(4):
            partitions.update(cdt_gene_weights(f"input_4_k{index}.cdt"))
        self.assertEqual(partitions, expected)

    def test_parallel_ties_preserve_serial_tree(self):
        profiles = [[1, 3, 5, None], [5, 3, 1, 2], [3, None, 2, 1]]
        rows = [profiles[index % len(profiles)] for index in range(185)]
        path = self.write_pcl(rows)
        self.run_cluster("-f", path)
        self.assert_tree("input.gtr", {f"GENE{index}X" for index in range(len(rows))})
        for workers in (2, 4, 64):
            with self.subTest(workers=workers):
                self.run_cluster("-f", path, "-u", "tied", "-j", workers, "-v", 1)
                for suffix in ("gtr", "cdt"):
                    self.assertEqual(
                        (self.directory / f"tied.{suffix}").read_bytes(),
                        (self.directory / f"input.{suffix}").read_bytes(),
                    )

    def test_parallel_merge_preserves_weighted_gene_and_experiment_trees(self):
        generator = random.Random(5917)
        rows = [[generator.randrange(-12, 13) if generator.randrange(7) else None
                 for _ in range(174)] for _ in range(500)]
        rows[-3:] = [rows[index][:] for index in range(3)]
        rows[123] = [value*1e15 if value is not None else None for value in rows[123]]
        path = self.write_pcl(rows, experiment_weights=[0.5, 1, 2] * 58,
                              gene_weights=[0.5, 1.5] * 250)
        for flags in (["--genes", "centered", "--experiments", "centered"],
                      ["--metric", "euclidean", "--experiments", "uncentered"]):
            with self.subTest(flags=flags):
                self.run_cluster(path, "-j", 4, "-v", 1, "--merge-threads", 1,
                                 "-u", "serial", *flags)
                for merge_simd in ("off", "on"):
                    with self.subTest(merge_simd=merge_simd):
                        self.run_cluster(path, "-j", 4, "-v", 1, "-u", "parallel",
                                 "--merge-threads", 4, "--merge-simd", merge_simd, *flags)
                        for suffix in ("atr", "cdt", "gtr"):
                            self.assertEqual(
                                (self.directory / f"parallel.{suffix}").read_bytes(),
                                (self.directory / f"serial.{suffix}").read_bytes(),
                            )
                self.run_cluster(path, "--threads", 4, "-u", "shared", *flags)
                for suffix in ("atr", "cdt", "gtr"):
                    self.assertEqual(
                        (self.directory / f"shared.{suffix}").read_bytes(),
                        (self.directory / f"serial.{suffix}").read_bytes(),
                    )

    def test_invalid_arguments_and_input(self):
        self.assertIn("Usage:", self.run_cluster("--help").stdout)
        path = self.write_pcl([[1, 2]])
        for options in (["-g", 3], ["-j", 0], ["-j", 65], ["--merge-threads", 0],
                        ["--merge-threads", 65], ["-v", 2], ["-x", "1.5"],
                        ["-k", 2], ["-s", 1, "-k", 1], ["-s", 1, "-x", 2147483647, "-y", 2],
                        ["-u", "../escape"], ["-z", 1], ["-g"], ["--weight-genes", 0, 1],
                        ["--weight-experiments", 1], ["--weight-experiments", 1, -1]):
            with self.subTest(options=options):
                self.run_cluster("-f", path, *options, success=False)
        huge_matrix = self.run_cluster("-f", path, "--som", "--som-width", 2147483647, success=False)
        self.assertIn("Expression matrix is too large", huge_matrix.stderr)
        header = b"ID\tName\tGWEIGHT\tE0\tE1\n"
        weights = b"EWEIGHT\t\t\t1\t1\n"
        for malformed in (b"", header, header + weights, header + weights + b"\t\t1\t2\t3\n",
                          header + weights + b"G\t\t1\t2\n", header + weights + b"G\t\t1\t2\t3\t4\n",
                          header + weights + b"G\t\t1\tNaN\t3\n",
                          header + weights + b"G\t\t1\t1e999\t3\n",
                          header + weights + b"G\t\t1\t\0\t3\n",
                          header + weights + b"G" * 1024 + b"\t\t1\t2\t3\n",
                          header + b"EWEIGHT\t\t\t1\nG\t\t1\t2\t3\n",
                          header + b"EWEIGHT\t\t\t-1\t1\nG\t\t1\t2\t3\n",
                          header + weights + b"G\t\t-1\t2\t3\n",
                          header + weights + weights + b"G\t\t1\t2\t3\n",
                          b"ID\tName\tGWEIGHT\tGWEIGHT\tE0\nG\t\t1\t1\t2\n"):
            with self.subTest(malformed=malformed[:60]):
                (self.directory / path).write_bytes(malformed)
                self.run_cluster("-f", path, success=False)
        self.assertFalse(list(self.directory.glob("*.cdt")))

    def test_named_and_legacy_options_produce_same_outputs(self):
        path = self.write_pcl([[2, 4, 8], [4, 2, 16], [8, 2, 1]], path="-data with spaces.pcl")
        self.run_cluster("-f", path, "-g", 2, "-e", 1, "-j", 4, "-v", 1, "-l", 1, "-u", "legacy")
        self.run_cluster("--genes=centered", "--experiments", "uncentered", "--metric", "correlation",
                         "--threads=4", "--simd=on", "--log2", "--output-stem", "named", "--", path)
        for suffix in ("cdt", "gtr", "atr"):
            self.assertEqual(self.read_table(f"legacy.{suffix}"), self.read_table(f"named.{suffix}"))
        self.assertIn("Partitioning", self.run_cluster("--input", path, "--help", force=False).stdout)

    def test_invalid_option_combinations_are_reported_before_opening_input(self):
        for flags, message in (
            (["--seed", 1], "requires --som or --kmeans"),
            (["--kmeans", 2, "-r", 0, "--seed", 1], "Choose either --seed or -r"),
            (["--kmeans", 2, "--som-width", 2], "SOM dimensions require"),
            (["--genes", "centered", "--metric", "euclidean"], "Centered modes require"),
            (["--weight-genes", 1, 1], "requires experiment clustering"),
            (["--genes", "off", "--weight-experiments", 1, 1], "requires gene clustering"),
            (["--som", "--kmeans", 2], "Choose either --som or --kmeans"),
            (["--kmeans", 2, "--seed=-1"], "Invalid value"),
            (["--force=yes"], "does not take a value"),
            (["--merge-simd", "on"], "requires at least two merge threads"),
            (["--input", "other.pcl"], "just one input file"),
        ):
            with self.subTest(flags=flags):
                result = self.run_cluster("absent.pcl", *flags, success=False)
                self.assertIn(message, result.stderr)

    def test_seed_repeats_partition_outputs(self):
        path = self.write_pcl([[1, 4, 8], [2, 5, 1], [4, 1, 2], [8, 1, 5], [2, 8, 1]])
        for flags in (["--kmeans", 3], ["--som", "--som-width=2", "--som-height=2"]):
            with self.subTest(flags=flags):
                self.run_cluster(path, "--output-stem", "first", "--seed", 42, *flags, force=False)
                self.run_cluster("--input", path, "--output-stem", "second", "--seed=42", *flags, force=False)
                def partition_files(stem):
                    return {file.name[len(stem):]: file.read_bytes()
                            for file in self.directory.glob(f"{stem}*")}
                first = partition_files("first")
                self.assertTrue(first)
                self.assertEqual(first, partition_files("second"))
                for file in self.directory.glob("first*"):
                    file.unlink()
                for file in self.directory.glob("second*"):
                    file.unlink()

    def test_existing_outputs_require_force_and_input_remains_protected(self):
        path = self.write_pcl([[1, 2], [3, 5]])
        cdt = self.directory / "input.cdt"
        cdt.write_text("keep this result\n")
        result = self.run_cluster(path, success=False)
        self.assertIn("Use --force", result.stderr)
        self.assertEqual(cdt.read_text(), "keep this result\n")
        self.assertFalse((self.directory / "input.gtr").exists())
        self.run_cluster(path, "--force", force=False)
        self.assertIn("GID", cdt.read_text())
        cdt.unlink()
        original = (self.directory / path).read_bytes()
        os.link(self.directory / path, cdt)
        result = self.run_cluster(path, "--force", success=False)
        self.assertIn("would overwrite the input", result.stderr)
        self.assertEqual((self.directory / path).read_bytes(), original)

    def test_write_errors_report_the_truncated_output(self):
        rows = [[gene + column for column in range(90)] for gene in range(90)]
        path = self.write_pcl(rows)

        def limit_output_file():
            signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
            resource.setrlimit(resource.RLIMIT_FSIZE, (1024, 1024))

        for suffix, flags in (("gtr", []), ("atr", ["-g", "0", "-e", "1"]), ("cdt", ["-g", "0"])):
            with self.subTest(suffix=suffix):
                result = subprocess.run(
                    [str(BINARY), "-f", path, "-u", suffix, *flags], cwd=self.directory,
                    capture_output=True, text=True, timeout=30, preexec_fn=limit_output_file,
                )
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn(f"Could not write complete output file: {suffix}.{suffix}", result.stderr)
                self.assertNotIn("Finished", result.stdout)
                self.assertEqual((self.directory / f"{suffix}.{suffix}").stat().st_size, 1024)


if __name__ == "__main__":
    unittest.main(verbosity=2)
