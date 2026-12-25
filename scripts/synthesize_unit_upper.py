#!/usr/bin/env python3
"""Synthesize a unit upper-triangular GF(2) matrix using Xu--Sun Algorithm 3.

The algorithm eliminates the input matrix to identity in parallel CNOT layers.
The emitted implementation reverses those layers so that applying it to the
identity realizes the original matrix.
"""

from __future__ import annotations

import argparse
import random
from pathlib import Path

from decode_model import apply_layers, check_layered_circuit, read_bp_matrix


def is_identity(rows: list[int]) -> bool:
    return all(row == 1 << index for index, row in enumerate(rows))


def is_unit_upper_triangular(rows: list[int]) -> bool:
    n = len(rows)
    for row_index, row in enumerate(rows):
        if not ((row >> row_index) & 1):
            return False
        if row & ((1 << row_index) - 1):
            return False
    return True


def maximum_layer_matching(
    current: list[int],
    sources: list[int],
    targets: list[int],
    rng: random.Random | None = None,
) -> list[tuple[int, int]]:
    """Find a maximum matching between settled sources and unsettled targets."""
    target_order = targets[:]
    if rng is not None:
        rng.shuffle(target_order)
    adjacency: dict[int, list[int]] = {}
    for target in targets:
        candidates = [
            source
            for source in sources
            if source != target and ((current[target] >> source) & 1)
        ]
        if rng is not None:
            rng.shuffle(candidates)
        adjacency[target] = candidates
    source_to_target: dict[int, int] = {}

    def augment(target: int, seen_sources: set[int]) -> bool:
        for source in adjacency[target]:
            if source in seen_sources:
                continue
            seen_sources.add(source)
            previous_target = source_to_target.get(source)
            if previous_target is None or augment(previous_target, seen_sources):
                source_to_target[source] = target
                return True
        return False

    for target in target_order:
        augment(target, set())
    return sorted((source, target) for source, target in source_to_target.items())


def synthesize(
    rows: list[int],
    strategy: str = "maximum",
    rng: random.Random | None = None,
) -> list[list[tuple[int, int]]]:
    """Return chronological matching layers implementing ``rows``."""
    if not is_unit_upper_triangular(rows):
        raise ValueError("matrix is not unit upper triangular")

    current = rows[:]
    n = len(current)
    elimination_layers: list[list[tuple[int, int]]] = []

    while not is_identity(current):
        sources = [index for index, row in enumerate(current) if row == 1 << index]
        targets = [
            row_index
            for row_index, row in enumerate(current)
            if any(
                source != row_index and ((row >> source) & 1)
                for source in sources
            )
        ]

        if strategy in ("maximum", "random-maximum"):
            layer = maximum_layer_matching(
                current,
                sources,
                targets,
                rng if strategy == "random-maximum" else None,
            )
        elif strategy == "greedy":
            touched: set[int] = set()
            layer = []
            for target in targets:
                for source in sources:
                    if (
                        source != target
                        and ((current[target] >> source) & 1)
                        and source not in touched
                        and target not in touched
                    ):
                        layer.append((source, target))
                        touched.add(source)
                        touched.add(target)
        else:
            raise ValueError(f"unknown matching strategy: {strategy}")

        for source, target in layer:
            current[target] ^= current[source]

        if not layer:
            raise RuntimeError("Algorithm 3 made no progress before reaching identity")
        elimination_layers.append(layer)

    # If L_d ... L_1 M = I, then M = L_1 ... L_d.  Chronological CNOT
    # execution therefore uses L_d, ..., L_1 so the final product is M.
    implementation = list(reversed(elimination_layers))
    check_layered_circuit(implementation, n, "Algorithm 3")
    actual = apply_layers([1 << index for index in range(n)], implementation)
    if actual != rows:
        raise AssertionError("reversed elimination layers do not implement the input")
    return implementation


def synthesize_best(
    rows: list[int], trials: int, seed: int
) -> list[list[tuple[int, int]]]:
    """Try randomized maximum matchings and retain the shallowest circuit."""
    rng = random.Random(seed)
    best = synthesize(rows, strategy="maximum")
    for _ in range(trials):
        candidate = synthesize(rows, strategy="random-maximum", rng=rng)
        if len(candidate) < len(best):
            best = candidate
    return best


def write_layers(path: Path, layers: list[list[tuple[int, int]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        " ".join(str(wire) for gate in layer for wire in gate)
        for layer in layers
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--strategy",
        choices=("maximum", "greedy", "random-maximum"),
        default="maximum",
    )
    parser.add_argument(
        "--trials",
        type=int,
        default=0,
        help="randomized maximum-matching trials; overrides --strategy when >0",
    )
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()

    target = read_bp_matrix(args.matrix)
    if args.trials > 0:
        layers = synthesize_best(target, trials=args.trials, seed=args.seed)
    else:
        rng = random.Random(args.seed) if args.strategy == "random-maximum" else None
        layers = synthesize(target, strategy=args.strategy, rng=rng)
    write_layers(args.out, layers)
    print(f"depth={len(layers)}")
    print(f"CNOT={sum(map(len, layers))}")
    print(f"verified={apply_layers([1 << i for i in range(len(target))], layers) == target}")


if __name__ == "__main__":
    main()
