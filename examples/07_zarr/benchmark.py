"""Run one warm-up and five roundtrips for each FORCES configuration."""
from collections import defaultdict
from pathlib import Path
import argparse
import json
import os
import statistics
import subprocess
import tempfile


def run(executable, threads):
    groups = defaultdict(list)
    with tempfile.TemporaryDirectory() as folder:
        result = subprocess.run([executable, "--matrix"], cwd=folder, text=True, check=True,
                                stdout=subprocess.PIPE, env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
        for line in result.stdout.splitlines():
            if not line.startswith("FORCES_IO "):
                continue
            _, codec, tile, block, trial, write, read = line.split()
            if trial == "0":
                continue
            groups[codec, int(tile), int(block)].append((float(write), float(read)))
        if len(groups) != 20 or any(len(v) != 5 for v in groups.values()):
            raise ValueError("Incomplete benchmark matrix")
        for (codec, tile, block), times in groups.items():
            size = 256 * 128 * (block + 1) * 4
            write, read = map(statistics.median, zip(*times))
            yield dict(threads=threads, codec=codec, tile=tile, block=block,
                       logical_bytes=size, write_MiB_s=size/2**20/write, read_MiB_s=size/2**20/read,
                       warm_cache=True, samples_s=times)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = []
    for n in (1, 2, 4, 8, 10):
        rows.extend(run(args.executable.resolve(), n))
        args.output.write_text(json.dumps(rows, indent=2) + "\n")
        print(f"Finished {n} thread(s)", flush=True)
