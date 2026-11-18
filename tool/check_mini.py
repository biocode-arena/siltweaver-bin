"""Reproduce development measurements from work/. The binner never calls this script."""

import argparse
import hashlib
import os
from pathlib import Path
import runpy
import statistics
import subprocess
import time


def single_samples(dataset, prefix):
    lines = (dataset / "depth.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    paths = (dataset / "bams").read_text().splitlines()
    for sample in range((len(header) - 3) // 2):
        idx = 3 + 2 * sample
        case = f"S{sample + 1}"
        depth = Path(f"{prefix}_{case}_depth.tsv")
        manifest = Path(f"{prefix}_{case}_bams")
        with depth.open("w") as out:
            print(*header[:3], *header[idx:idx + 2], sep="\t", file=out)
            for line in lines[1:]:
                fields = line.split("\t")
                print(*fields[:2], fields[idx], *fields[idx:idx + 2], sep="\t", file=out)
        bam = "-" if paths == ["-"] else os.path.relpath(dataset / paths[sample], manifest.parent)
        manifest.write_text(bam + "\n")
        yield case, depth, manifest


def run(command):
    start = time.perf_counter()
    proc = subprocess.Popen(command)
    _, status, usage = os.wait4(proc.pid, 0)
    proc.returncode = os.waitstatus_to_exitcode(status)
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, command)
    return time.perf_counter() - start, usage.ru_maxrss / 1024


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("../dev/mini"))
    parser.add_argument("--scorer", type=Path, default=Path("../score.py"))
    parser.add_argument("--prefix", default="mini_check")
    parser.add_argument("--repeat", type=int, default=5)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    if min(args.repeat, args.threads) < 1:
        parser.error("repeat and threads must be positive")
    entry = Path(__file__).resolve().with_name("run.sh")
    score = runpy.run_path(str(args.scorer))["score_run"]
    dataset = args.data
    cases = [("full", dataset / "depth.tsv", dataset / "bams"), *single_samples(dataset, args.prefix)]
    print("case\tHQ\tchimeric\tbins\tovershoot_pct\tmissing_pct\tARI_bp\tmedian_s\tmax_MiB")
    for case, depth, manifest in cases:
        out = Path(f"{args.prefix}_{case}.tsv")
        times, memory, hashes = [], [], set()
        for _ in range(args.repeat):
            elapsed, rss = run([entry, dataset / "contigs.fna", depth, manifest, out, str(args.threads)])
            times.append(elapsed)
            memory.append(rss)
            hashes.add(hashlib.sha256(out.read_bytes()).digest())
        if len(hashes) != 1:
            raise RuntimeError(f"Assignments varied between repeats for {case}")
        m = score(dataset, out, dataset, None)
        if m["failed"]:
            raise RuntimeError(m["reason"])
        keys = ("bins_high", "bins_chimeric", "n_bins_emitted", "overshoot_pooled_pct",
                "missing_pooled_pct", "ari_bp")
        print(case, *(m[k] for k in keys), f"{statistics.median(times):.4f}", f"{max(memory):.1f}",
              sep="\t", flush=True)


if __name__ == "__main__":
    main()
