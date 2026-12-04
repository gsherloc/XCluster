import argparse
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile
import time


def run(binary, dataset, stem, options):
    for suffix in ("cdt", "gtr"):
        output = dataset.with_name(f"{stem}.{suffix}")
        if output.exists():
            output.unlink()
    timing = {}
    start = time.perf_counter()
    with subprocess.Popen(
        [str(binary), "-f", str(dataset), "-u", stem, *options],
        stdout=subprocess.PIPE,
        text=True,
    ) as process:
        for line in process.stdout:
            timing[line.strip()] = time.perf_counter()
        if process.wait():
            raise RuntimeError(f"{stem} exited with status {process.returncode}")
    return (
        time.perf_counter() - start,
        timing["Done Making Correlations"] - timing["Making correlations"],
        timing["Done clustering genes"] - timing["Clustering genes"],
    )


def main():
    parser = argparse.ArgumentParser(description="Time initial scoring and gene clustering")
    parser.add_argument("--legacy", type=Path)
    parser.add_argument("--reference", type=Path, help="Compare only two builds using the same combined flags")
    parser.add_argument("--input", type=Path, help="Use this PCL file in place of generated fixture copies")
    parser.add_argument("--binary", type=Path, default=Path("./cluster"))
    parser.add_argument("--rows", type=int, default=4800)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--merge-threads", type=int, help="Compare serial merges with this many merge workers")
    parser.add_argument("--merge-simd", action="store_true",
                        help="Compare scalar and NEON scoring with the specified merge workers")
    args = parser.parse_args()
    if args.rows < 2 or args.repeats < 1 or not 1 <= args.workers <= 64:
        parser.error("Require at least two rows, one repeat and 1–64 workers")
    if args.reference and args.legacy:
        parser.error("Choose either --reference or --legacy")
    if args.merge_threads is not None and (args.legacy or not 2 <= args.merge_threads <= 64):
        parser.error("--merge-threads requires 2–64 workers and cannot be used with --legacy")
    if args.merge_simd and args.merge_threads is None:
        parser.error("--merge-simd requires --merge-threads")
    binary = args.binary.resolve()
    workers = str(args.workers)
    modes = [
        ("scalar", binary, []),
        ("threads", binary, ["-j", workers]),
        ("simd", binary, ["-v", "1"]),
        ("combined", binary, ["-j", workers, "-v", "1"]),
    ]
    if args.merge_simd:
        options = ["-j", workers, "-v", "1", "--merge-threads", str(args.merge_threads)]
        modes = [
            ("scalar-merge", binary, options),
            ("neon-merge", binary, [*options, "--merge-simd", "on"]),
        ]
        if args.reference:
            modes.insert(0, ("reference", args.reference.resolve(), options))
        comparison = "reference" if args.reference else "scalar-merge"
    elif args.merge_threads is not None:
        options = ["-j", workers, "-v", "1"]
        modes = [
            ("serial-merge", binary, options),
            ("parallel-merge", binary, [*options, "--merge-threads", str(args.merge_threads)]),
        ]
        if args.reference:
            modes.insert(0, ("reference", args.reference.resolve(), options))
        comparison = "reference" if args.reference else "serial-merge"
    elif args.reference:
        options = ["-j", workers, "-v", "1"]
        modes = [("reference", args.reference.resolve(), options), ("combined", binary, options)]
        comparison = "reference"
    elif args.legacy:
        modes.insert(0, ("legacy", args.legacy.resolve(), []))
        comparison = "scalar"
    else:
        comparison = "scalar"
    samples = {stem: [] for stem, _, _ in modes}
    with tempfile.TemporaryDirectory() as scratch:
        dataset = Path(scratch) / "input.pcl"
        if args.input:
            shutil.copyfile(args.input, dataset)
            with dataset.open() as input_file:
                row_count = sum(1 for _ in input_file) - 2
        else:
            fixture = Path(__file__).resolve().parents[1] / "fixtures" / "top800CellcycleGenes.pcl"
            header, weights, *rows = fixture.read_text().splitlines()
            row_count = args.rows
            with dataset.open("w") as output:
                print(header, weights, sep="\n", file=output)
                for index in range(row_count):
                    _, rest = rows[index % len(rows)].split("\t", 1)
                    print(f"gene{index + 1}\t{rest}", file=output)
        for iteration in range(args.repeats + 1):
            offset = iteration % len(modes)
            for stem, executable, options in modes[offset:] + modes[:offset]:
                result = run(executable, dataset, stem, options)
                if iteration:
                    samples[stem].append(result)
        for stem in samples:
            if stem == comparison:
                continue
            for suffix in ("cdt", "gtr"):
                expected = dataset.with_name(f"{comparison}.{suffix}").read_bytes()
                actual = dataset.with_name(f"{stem}.{suffix}").read_bytes()
                if actual != expected:
                    if stem == "legacy":
                        print(f"legacy {suffix} differs from modern scalar")
                    else:
                        raise RuntimeError(f"{stem}.{suffix} differs from {comparison}")
    print(f"{row_count} rows, {args.repeats} measured runs, {workers} workers")
    print(f"{'mode':14} {'wall (s)':>10} {'initial pairs (s)':>20} {'gene merges (s)':>17}")
    for stem, timings in samples.items():
        wall, pairs, merges = (statistics.median(column) for column in zip(*timings))
        print(f"{stem:14} {wall:10.3f} {pairs:20.3f} {merges:17.3f}")


if __name__ == "__main__":
    main()
