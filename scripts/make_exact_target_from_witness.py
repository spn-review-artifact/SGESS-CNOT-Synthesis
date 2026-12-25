#!/usr/bin/env python3
"""Make an exact-order target matrix from a verified CNOT witness.

The paper/code often accepts the AES MixColumns matrix up to an output row
permutation. The SAT encoder is stricter: it fixes the final row order. This
tool applies a known witness and writes the resulting row-permuted matrix as a
new bp-format target, so a depth-10 witness becomes exact-order feasible.
"""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
from pathlib import Path


def read_bp_matrix(path: Path) -> list[int]:
    tokens = path.read_text(encoding="utf-8").split()
    if len(tokens) < 3:
        raise ValueError(f"{path} does not look like a bp-format matrix")
    _, rows, cols = map(int, tokens[:3])
    if rows != cols:
        raise ValueError(f"expected square matrix, got {rows}x{cols}")
    values = list(map(int, tokens[3:]))
    if len(values) != rows * cols:
        raise ValueError(f"expected {rows * cols} entries, got {len(values)}")

    matrix = []
    for r in range(rows):
        row = 0
        for c in range(cols):
            if values[r * cols + c]:
                row |= 1 << c
        matrix.append(row)
    return matrix


def read_seq(path: Path) -> list[tuple[int, int]]:
    ops = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("CNOT:"):
            continue
        parts = line.split()
        if len(parts) < 2:
            raise ValueError(f"bad seq line: {line}")
        ops.append((int(parts[0]), int(parts[1])))
    return ops


def read_layers(path: Path) -> list[list[tuple[int, int]]]:
    layers = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("CNOT:"):
            continue
        nums = list(map(int, line.split()))
        if len(nums) % 2:
            raise ValueError(f"bad layer line with odd number of entries: {line}")
        layers.append([(nums[i], nums[i + 1]) for i in range(0, len(nums), 2)])
    return layers


def apply_ops(n: int, ops: list[tuple[int, int]]) -> list[int]:
    matrix = [1 << i for i in range(n)]
    for src, dst in ops:
        matrix[dst] ^= matrix[src]
    return matrix


def flatten_layers(layers: list[list[tuple[int, int]]]) -> list[tuple[int, int]]:
    return [op for layer in layers for op in layer]


def write_bp_matrix(path: Path, matrix: list[int]) -> None:
    n = len(matrix)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write(f"1 {n} {n}\n")
        for row in matrix:
            f.write(" ".join("1" if (row >> c) & 1 else "0" for c in range(n)))
            f.write("\n")


def output_permutation(actual: list[int], target: list[int]) -> list[int]:
    buckets: dict[int, deque[int]] = defaultdict(deque)
    for idx, row in enumerate(target):
        buckets[row].append(idx)

    perm = []
    for row in actual:
        if not buckets[row]:
            raise ValueError("witness output rows are not a permutation of target rows")
        perm.append(buckets[row].popleft())
    return perm


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--seq", type=Path)
    parser.add_argument("--layers", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--perm-out", type=Path)
    args = parser.parse_args()

    if bool(args.seq) == bool(args.layers):
        raise SystemExit("provide exactly one of --seq or --layers")

    target = read_bp_matrix(args.matrix)
    n = len(target)
    if args.seq:
        ops = read_seq(args.seq)
        depth = None
    else:
        layers = read_layers(args.layers)
        ops = flatten_layers(layers)
        depth = len(layers)

    actual = apply_ops(n, ops)
    perm = output_permutation(actual, target)
    write_bp_matrix(args.out, actual)

    if args.perm_out:
        args.perm_out.parent.mkdir(parents=True, exist_ok=True)
        with args.perm_out.open("w", encoding="utf-8", newline="\n") as f:
            f.write("# exact row i equals original target row perm[i]\n")
            for i, original_idx in enumerate(perm):
                f.write(f"{i} {original_idx}\n")

    print(f"wrote {args.out}")
    print(f"n={n} CNOT={len(ops)}")
    if depth is not None:
        print(f"depth={depth}")
    print("row_permutation_ok=True")


if __name__ == "__main__":
    main()
