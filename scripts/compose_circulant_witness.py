#!/usr/bin/env python3
"""Lift a residual witness through a circulant prefix/suffix decomposition.

SF24 and the SAT encoder may return the residual target up to a free output
permutation.  The fixed suffix must therefore be conjugated by that
permutation before it is appended.  This tool performs that relabeling and
independently verifies the complete circuit against the original matrix.
"""

from __future__ import annotations

import argparse
from collections import defaultdict, deque
from pathlib import Path

from cnot_depth_cnf import read_bp_matrix


Layer = list[tuple[int, int]]


def read_layers(path: Path) -> list[Layer]:
    layers: list[Layer] = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("CNOT:"):
            continue
        values = list(map(int, line.split()))
        if len(values) % 2:
            raise ValueError(f"{path}:{number}: odd number of wire indices")
        layers.append([(values[i], values[i + 1]) for i in range(0, len(values), 2)])
    return layers


def apply_layers(n: int, layers: list[Layer]) -> list[int]:
    state = [1 << i for i in range(n)]
    for layer in layers:
        used: set[int] = set()
        for src, dst in layer:
            if src == dst or src in used or dst in used:
                raise ValueError(f"not a matching: {layer}")
            used.update((src, dst))
            state[dst] ^= state[src]
    return state


def row_permutation(actual: list[int], target: list[int]) -> list[int]:
    positions: dict[int, deque[int]] = defaultdict(deque)
    for index, row in enumerate(target):
        positions[row].append(index)
    permutation = []
    for row in actual:
        if not positions[row]:
            raise ValueError("residual witness is not a row permutation of residual target")
        permutation.append(positions[row].popleft())
    return permutation


def write_layers(path: Path, layers: list[Layer]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    gates = sum(map(len, layers))
    with path.open("w", encoding="utf-8", newline="\n") as out:
        for layer in layers:
            out.write(" ".join(str(x) for gate in layer for x in gate) + "\n")
        out.write(f"CNOT: {gates} depth: {len(layers)}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", type=Path, required=True, help="original target")
    parser.add_argument("--residual-matrix", type=Path, required=True)
    parser.add_argument("--prefix-layers", type=Path, required=True)
    parser.add_argument("--residual-layers", type=Path, required=True)
    parser.add_argument("--suffix-layers", type=Path, required=True)
    parser.add_argument("--out-layers", type=Path, required=True)
    args = parser.parse_args()

    target = read_bp_matrix(args.matrix)
    residual_target = read_bp_matrix(args.residual_matrix)
    n = len(target)
    if len(residual_target) != n:
        raise SystemExit("matrix-size mismatch")

    prefix = read_layers(args.prefix_layers)
    residual = read_layers(args.residual_layers)
    suffix = read_layers(args.suffix_layers)
    permutation = row_permutation(apply_layers(n, residual), residual_target)
    inverse_permutation = [0] * n
    for physical, target_row in enumerate(permutation):
        inverse_permutation[target_row] = physical
    mapped_suffix = [
        [(inverse_permutation[src], inverse_permutation[dst]) for src, dst in layer]
        for layer in suffix
    ]

    complete = prefix + residual + mapped_suffix
    actual = apply_layers(n, complete)
    if sorted(actual) != sorted(target):
        raise SystemExit("FAIL: lifted witness does not implement the original target")
    write_layers(args.out_layers, complete)
    print(f"residual depth={len(residual)} CNOT={sum(map(len, residual))}")
    print(
        f"structural overhead depth={len(prefix) + len(suffix)} "
        f"CNOT={sum(map(len, prefix + suffix))}"
    )
    print(f"complete depth={len(complete)} CNOT={sum(map(len, complete))}")
    print(f"output permutation (physical -> target)={permutation}")
    print("matrix_ok=True")
    print(f"wrote {args.out_layers}")


if __name__ == "__main__":
    main()
