#!/usr/bin/env python3
"""Generate SAT-ready residuals using the circulant decomposition of Xu--Sun.

The script implements the structural part of ``ProcessCirculant`` from
"Utilizing Circulant Structure to Optimize the Implementations of Linear
Layers".  For every selected block size it writes

* the transformed residual matrix M',
* the fixed prefix and suffix CNOT layers satisfying M = suffix * M' * prefix,
* a TSV manifest with density and SF24-style cost features.

The residual matrices can be fed directly to ``cnot_depth_cnf.py``.  Keeping
the structural layers outside the SAT instance is the important part: SAT
searches only the hard middle map instead of rediscovering the circulant
butterfly on every branch.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


Layer = list[tuple[int, int]]


def read_bp_matrix(path: Path) -> list[int]:
    tokens = path.read_text(encoding="utf-8").split()
    if len(tokens) < 3:
        raise ValueError(f"{path} is not a bp-format matrix")
    _, rows, cols = map(int, tokens[:3])
    if rows != cols:
        raise ValueError("only square matrices are supported")
    values = list(map(int, tokens[3:]))
    if len(values) != rows * cols:
        raise ValueError(f"expected {rows * cols} entries, got {len(values)}")
    return [
        sum(values[r * cols + c] << c for c in range(cols))
        for r in range(rows)
    ]


def write_bp_matrix(path: Path, matrix: list[int]) -> None:
    n = len(matrix)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as out:
        out.write(f"1 {n} {n}\n")
        for row in matrix:
            out.write(" ".join(str((row >> col) & 1) for col in range(n)))
            out.write("\n")


def write_layers(path: Path, layers: list[Layer]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as out:
        for layer in layers:
            out.write(" ".join(str(x) for gate in layer for x in gate))
            out.write("\n")


def apply_layers(matrix: list[int], layers: list[Layer]) -> list[int]:
    result = matrix[:]
    for layer in layers:
        used: set[int] = set()
        for src, dst in layer:
            if src == dst or src in used or dst in used:
                raise ValueError(f"invalid matching layer: {layer}")
            used.update((src, dst))
            result[dst] ^= result[src]
    return result


def multiply(left: list[int], right: list[int]) -> list[int]:
    """Return left*right for row-packed GF(2) matrices."""
    product: list[int] = []
    for selector in left:
        row = 0
        while selector:
            lsb = selector & -selector
            row ^= right[lsb.bit_length() - 1]
            selector ^= lsb
        product.append(row)
    return product


def inverse(matrix: list[int]) -> list[int]:
    n = len(matrix)
    left = matrix[:]
    right = [1 << i for i in range(n)]
    for col in range(n):
        pivot = next((r for r in range(col, n) if (left[r] >> col) & 1), None)
        if pivot is None:
            raise ValueError("matrix is singular")
        left[col], left[pivot] = left[pivot], left[col]
        right[col], right[pivot] = right[pivot], right[col]
        for row in range(n):
            if row != col and ((left[row] >> col) & 1):
                left[row] ^= left[col]
                right[row] ^= right[col]
    return right


def transpose(matrix: list[int]) -> list[int]:
    n = len(matrix)
    return [sum(((matrix[r] >> c) & 1) << r for r in range(n)) for c in range(n)]


def hsq(matrix: list[int]) -> int:
    return sum(row.bit_count() ** 2 for row in matrix)


def hprod(matrix: list[int]) -> int:
    # Integer product is used only for deterministic ranking; unlike the
    # logarithmic paper cost it avoids floating-point platform differences.
    result = 1
    for row in matrix:
        result *= max(1, row.bit_count())
    return result


def smallest_circulant_block(matrix: list[int]) -> int | None:
    n = len(matrix)
    for block in (1 << k for k in range(n.bit_length())):
        if block >= n or n % block:
            continue
        ok = True
        blocks = n // block
        for i in range(blocks):
            for j in range(blocks):
                for ii in range(block):
                    for jj in range(block):
                        a = matrix[i * block + ii]
                        b = matrix[((i - 1) % blocks) * block + ii]
                        if ((a >> (j * block + jj)) & 1) != (
                            (b >> (((j - 1) % blocks) * block + jj)) & 1
                        ):
                            ok = False
                            break
                    if not ok:
                        break
                if not ok:
                    break
            if not ok:
                break
        if ok:
            return block
    return None


@dataclass(frozen=True)
class Transform:
    matrix: list[int]
    row_layers: list[Layer]
    column_layers: list[Layer]
    choices: tuple[int, ...]


def apply_stage(transform: Transform, step: int, choice: int) -> Transform:
    n = len(transform.matrix)
    width = n // step
    bits = f"{choice:0{width}b}"
    half = width // 2
    matrix = transform.matrix[:]
    row_layer: Layer = []
    column_layer: Layer = []

    for pair in range(half):
        for offset in range(step):
            first = pair * 2 * step + offset
            second = first + step
            src, dst = (first, second) if bits[pair] == "1" else (second, first)
            matrix[dst] ^= matrix[src]
            row_layer.append((src, dst))

    for pair in range(half):
        for offset in range(step):
            first = pair * 2 * step + offset
            second = first + step
            src, dst = (
                (first, second) if bits[half + pair] == "1" else (second, first)
            )
            # Column dst ^= column src.
            for row in range(n):
                if (matrix[row] >> src) & 1:
                    matrix[row] ^= 1 << dst
            column_layer.append((src, dst))

    return Transform(
        matrix,
        transform.row_layers + [row_layer],
        transform.column_layers + [column_layer],
        transform.choices + (choice,),
    )


def official_transforms(matrix: list[int], block_size: int) -> list[Transform]:
    """Match the branching policy used by the authors' released C++ code."""
    n = len(matrix)
    initial = Transform(matrix[:], [], [], ())
    if block_size >= n:
        return [initial]

    steps = []
    step = n // 2
    while step >= block_size:
        steps.append(step)
        step //= 2

    # The implementation enumerates all choices only for one or two levels.
    if n // block_size <= 4:
        frontier = [initial]
        for step in steps:
            next_frontier: list[Transform] = []
            for item in frontier:
                for choice in range(1 << (n // step)):
                    next_frontier.append(apply_stage(item, step, choice))
            frontier = next_frontier
        return frontier

    # For deeper recursion, use the deterministic butterfly from the release:
    # row second ^= first and column first ^= second at every stage.
    item = initial
    for step in steps:
        half = n // (2 * step)
        choice = ((1 << half) - 1) << half
        item = apply_stage(item, step, choice)
    return [item]


def structural_layers(item: Transform) -> tuple[list[Layer], list[Layer]]:
    # col(src->dst) is right multiplication by CNOT(dst->src).  Applying these
    # reversed-direction gates in chronological order realizes C^{-1}.
    prefix = [[(dst, src) for src, dst in layer] for layer in item.column_layers]
    # Row operations left-multiply the target; undo them in reverse order.
    suffix = list(reversed(item.row_layers))
    return prefix, suffix


def candidate_id(choices: tuple[int, ...]) -> str:
    return "0" if not choices else "_".join(f"{choice:X}" for choice in choices)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument(
        "--block-sizes",
        help="comma-separated powers of two; default: all from the native block to n",
    )
    parser.add_argument(
        "--top",
        type=int,
        default=0,
        help="keep only the TOP lowest-cost candidates per block (0 keeps all)",
    )
    args = parser.parse_args()

    matrix = read_bp_matrix(args.matrix)
    n = len(matrix)
    if n == 0 or n & (n - 1):
        raise SystemExit("matrix size must be a power of two")
    native = smallest_circulant_block(matrix)
    if native is None:
        raise SystemExit("matrix is not generalized circulant at a power-of-two block size")
    if args.block_sizes:
        blocks = [int(value) for value in args.block_sizes.split(",")]
    else:
        blocks = []
        block = native
        while block <= n:
            blocks.append(block)
            block *= 2
    for block in blocks:
        if block < native or block > n or n % block or block & (block - 1):
            raise SystemExit(f"invalid block size {block}; native block is {native}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    manifest = args.outdir / "candidates.tsv"
    rows: list[dict[str, object]] = []
    identity = [1 << i for i in range(n)]

    for block in blocks:
        candidates = official_transforms(matrix, block)
        scored: list[tuple[tuple[int, int, int], Transform]] = []
        for item in candidates:
            inv = inverse(item.matrix)
            sf_hsq = min(
                hsq(item.matrix) + hsq(transpose(inv)),
                hsq(transpose(item.matrix)) + hsq(inv),
            )
            score = (sf_hsq, sum(row.bit_count() for row in item.matrix), hprod(item.matrix))
            scored.append((score, item))
        scored.sort(key=lambda pair: (pair[0], pair[1].choices))
        if args.top:
            scored = scored[: args.top]

        for rank, (score, item) in enumerate(scored):
            cid = candidate_id(item.choices)
            stem = f"b{block}_r{rank:03d}_id{cid}"
            prefix, suffix = structural_layers(item)

            # Independent algebraic check of M = suffix * M' * prefix.
            prefix_matrix = apply_layers(identity, prefix)
            composed = multiply(item.matrix, prefix_matrix)
            composed = apply_layers(composed, suffix)
            if composed != matrix:
                raise AssertionError(f"structural composition failed for {stem}")

            write_bp_matrix(args.outdir / f"{stem}.matrix.txt", item.matrix)
            write_layers(args.outdir / f"{stem}.prefix.layers", prefix)
            write_layers(args.outdir / f"{stem}.suffix.layers", suffix)
            rows.append(
                {
                    "stem": stem,
                    "block_size": block,
                    "rank": rank,
                    "choices": cid,
                    "overhead_depth": len(prefix) + len(suffix),
                    "overhead_cnot": sum(map(len, prefix + suffix)),
                    "ones": score[1],
                    "density": f"{score[1] / (n * n):.6f}",
                    "sf24_hsq": score[0],
                    "max_row_weight": max(row.bit_count() for row in item.matrix),
                    "max_col_weight": max(row.bit_count() for row in transpose(item.matrix)),
                    "matrix": f"{stem}.matrix.txt",
                    "prefix": f"{stem}.prefix.layers",
                    "suffix": f"{stem}.suffix.layers",
                    "relation_ok": True,
                }
            )

    fieldnames = list(rows[0])
    with manifest.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    print(f"matrix={args.matrix} n={n} native_block={native}")
    print(f"wrote {len(rows)} verified candidates to {args.outdir}")
    print(f"manifest={manifest}")


if __name__ == "__main__":
    main()
