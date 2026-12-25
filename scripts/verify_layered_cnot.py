#!/usr/bin/env python3
"""Verify a layered/serial CNOT implementation of a GF(2) matrix.

This script is intentionally small and dependency-free. It is meant to verify
the positive witness before we attempt any SAT-based lower-bound proof.
"""

from __future__ import annotations

import argparse
from pathlib import Path


def read_bp_matrix(path: Path) -> list[int]:
    tokens = path.read_text(encoding="utf-8").split()
    if len(tokens) < 3:
        raise ValueError(f"{path} does not look like a bp-format matrix")

    _, rows, cols = map(int, tokens[:3])
    if rows != cols:
        raise ValueError(f"expected a square matrix, got {rows}x{cols}")

    values = list(map(int, tokens[3:]))
    if len(values) != rows * cols:
        raise ValueError(f"expected {rows * cols} matrix entries, got {len(values)}")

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


def has_layer_conflict(layers: list[list[tuple[int, int]]]) -> bool:
    for layer in layers:
        used = set()
        for src, dst in layer:
            if src in used or dst in used:
                return True
            used.add(src)
            used.add(dst)
    return False


def same_matrix(actual: list[int], target: list[int], allow_output_permutation: bool) -> bool:
    if allow_output_permutation:
        return sorted(actual) == sorted(target)
    return actual == target


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--seq", type=Path)
    parser.add_argument("--layers", type=Path)
    parser.add_argument(
        "--allow-output-permutation",
        action="store_true",
        help="accept row permutation, matching the convention used by the paper's output mapping",
    )
    args = parser.parse_args()

    target = read_bp_matrix(args.matrix)
    n = len(target)

    if args.seq:
        ops = read_seq(args.seq)
        actual = apply_ops(n, ops)
        print(f"seq={args.seq}")
        print(f"CNOT={len(ops)}")
        print(f"matrix_ok={same_matrix(actual, target, args.allow_output_permutation)}")

    if args.layers:
        layers = read_layers(args.layers)
        ops = flatten_layers(layers)
        actual = apply_ops(n, ops)
        print(f"layers={args.layers}")
        print(f"depth={len(layers)}")
        print(f"CNOT={len(ops)}")
        print(f"layer_conflict={has_layer_conflict(layers)}")
        print(f"matrix_ok={same_matrix(actual, target, args.allow_output_permutation)}")


if __name__ == "__main__":
    main()
