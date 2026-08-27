#!/usr/bin/env python3
"""Create balanced directories of cached AF3 JSON inputs for packed inference."""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--shard-root", type=Path, required=True)
    parser.add_argument("--shards", type=int, default=3)
    args = parser.parse_args()
    if args.shards < 1:
        raise ValueError("--shards must be positive")
    with args.manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError("Manifest is empty")
    shard_root = args.shard_root.expanduser().resolve()
    shard_dirs = [shard_root / f"shard_{index:02d}" for index in range(args.shards)]
    for directory in shard_dirs:
        directory.mkdir(parents=True, exist_ok=True)
    counts = [0] * args.shards
    for index, row in enumerate(rows):
        cache = Path(row["cache_json_path"])
        if not cache.is_file():
            raise FileNotFoundError(f"Missing cached AF3 input: {cache}")
        destination = shard_dirs[index % args.shards] / cache.name
        if destination.exists() or destination.is_symlink():
            if destination.resolve() != cache.resolve():
                raise FileExistsError(f"Refusing to replace {destination}")
        else:
            os.symlink(cache.resolve(), destination)
        counts[index % args.shards] += 1
    for directory, count in zip(shard_dirs, counts):
        print(f"{directory}\t{count}")


if __name__ == "__main__":
    main()
