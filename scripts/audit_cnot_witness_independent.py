#!/usr/bin/env python3
"""Independent audit of a layered ancilla-free CNOT witness.

This checker deliberately imports no synthesis or decoding code.  It verifies a
witness by two separate simulations: row-operation matrix propagation and
basis-vector circuit execution.  It also checks layer legality, wire ranges,
metadata, invertibility, reverse execution, and the declared output model.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import re
import sys
from dataclasses import dataclass
from pathlib import Path


Gate = tuple[int, int]
Layer = list[Gate]


@dataclass(frozen=True)
class LayerBlock:
    layers: list[Layer]
    declared_cnot: int | None
    declared_depth: int | None


FOOTER_RE = re.compile(r"^CNOT:\s*(\d+)\s+depth:\s*(\d+)\s*$")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows_sha256(rows: list[int], n: int) -> str:
    """Hash a binary matrix in a representation-independent row-major form."""
    width = (n + 7) // 8
    digest = hashlib.sha256()
    digest.update(n.to_bytes(4, "little"))
    for row in rows:
        digest.update(row.to_bytes(width, "little"))
    return digest.hexdigest()


def read_bp_matrix(path: Path) -> list[int]:
    tokens = path.read_text(encoding="utf-8").split()
    if len(tokens) < 3:
        raise ValueError("matrix file has fewer than three header tokens")
    try:
        _, rows, cols = map(int, tokens[:3])
        values = list(map(int, tokens[3:]))
    except ValueError as exc:
        raise ValueError("matrix file contains a non-integer token") from exc
    if rows <= 0 or rows != cols:
        raise ValueError(f"expected a positive square matrix, got {rows}x{cols}")
    if len(values) != rows * cols:
        raise ValueError(
            f"expected {rows * cols} matrix entries, got {len(values)}"
        )
    if any(value not in (0, 1) for value in values):
        raise ValueError("matrix entries must be exactly 0 or 1")
    result: list[int] = []
    for row in range(rows):
        word = 0
        for col in range(cols):
            word |= values[row * cols + col] << col
        result.append(word)
    return result


def read_layer_blocks(path: Path) -> list[LayerBlock]:
    blocks: list[LayerBlock] = []
    current: list[Layer] = []
    for line_number, raw in enumerate(
        path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        footer = FOOTER_RE.fullmatch(line)
        if footer:
            if not current:
                raise ValueError(f"footer at line {line_number} has no circuit block")
            blocks.append(
                LayerBlock(current, int(footer.group(1)), int(footer.group(2)))
            )
            current = []
            continue
        try:
            values = list(map(int, line.split()))
        except ValueError as exc:
            raise ValueError(f"non-integer layer token at line {line_number}") from exc
        if len(values) % 2:
            raise ValueError(f"odd number of layer tokens at line {line_number}")
        current.append(
            [(values[i], values[i + 1]) for i in range(0, len(values), 2)]
        )
    if current:
        blocks.append(LayerBlock(current, None, None))
    if not blocks:
        raise ValueError("no circuit block found")
    return blocks


def select_block(blocks: list[LayerBlock], selector: str) -> tuple[int, LayerBlock]:
    if selector == "last":
        return len(blocks) - 1, blocks[-1]
    try:
        index = int(selector)
    except ValueError as exc:
        raise ValueError("--block must be 'last' or a zero-based integer") from exc
    if not 0 <= index < len(blocks):
        raise ValueError(f"block index {index} outside 0..{len(blocks) - 1}")
    return index, blocks[index]


def gf2_rank(rows: list[int], n: int) -> int:
    work = rows[:]
    rank = 0
    for col in range(n - 1, -1, -1):
        pivot = next((r for r in range(rank, n) if (work[r] >> col) & 1), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for row in range(n):
            if row != rank and ((work[row] >> col) & 1):
                work[row] ^= work[rank]
        rank += 1
    return rank


def validate_layers(layers: list[Layer], n: int) -> list[str]:
    errors: list[str] = []
    for layer_index, layer in enumerate(layers):
        used: set[int] = set()
        seen: set[Gate] = set()
        for gate_index, (src, dst) in enumerate(layer):
            label = f"layer {layer_index}, gate {gate_index} ({src}->{dst})"
            if not (0 <= src < n and 0 <= dst < n):
                errors.append(f"{label}: wire index outside 0..{n - 1}")
            if src == dst:
                errors.append(f"{label}: self-CNOT is illegal")
            if (src, dst) in seen:
                errors.append(f"{label}: duplicate gate")
            seen.add((src, dst))
            if src in used or dst in used:
                errors.append(f"{label}: endpoint conflict inside layer")
            used.add(src)
            used.add(dst)
    return errors


def propagate_rows(n: int, layers: list[Layer]) -> list[int]:
    rows = [1 << index for index in range(n)]
    for layer in layers:
        for src, dst in layer:
            rows[dst] ^= rows[src]
    return rows


def execute_bits(state: int, layers: list[Layer]) -> int:
    for layer in layers:
        for src, dst in layer:
            if (state >> src) & 1:
                state ^= 1 << dst
    return state


def execute_bits_reverse(state: int, layers: list[Layer]) -> int:
    for layer in reversed(layers):
        for src, dst in reversed(layer):
            if (state >> src) & 1:
                state ^= 1 << dst
    return state


def rows_from_basis_execution(n: int, layers: list[Layer]) -> list[int]:
    rows = [0] * n
    for input_wire in range(n):
        output = execute_bits(1 << input_wire, layers)
        for output_wire in range(n):
            if (output >> output_wire) & 1:
                rows[output_wire] |= 1 << input_wire
    return rows


def output_mapping(
    actual: list[int], target: list[int], mode: str
) -> tuple[list[int] | None, str | None]:
    n = len(target)
    if mode == "fixed":
        if actual != target:
            return None, "circuit matrix differs from the fixed-output target"
        return list(range(n)), None
    if len(set(target)) != n:
        return None, "target rows are not distinct; permutation is ambiguous"
    target_index = {row: index for index, row in enumerate(target)}
    try:
        mapping = [target_index[row] for row in actual]
    except KeyError:
        return None, "at least one circuit row does not occur in the target"
    if sorted(mapping) != list(range(n)):
        return None, "circuit rows do not form a permutation of target rows"
    return mapping, None


def expected_output(state: int, target: list[int], mapping: list[int]) -> int:
    output = 0
    for physical_row, target_row in enumerate(mapping):
        if (target[target_row] & state).bit_count() & 1:
            output |= 1 << physical_row
    return output


def parse_expected_mapping(value: str | None, n: int) -> list[int] | None:
    if value is None:
        return None
    try:
        mapping = [int(item) for item in value.split(",")]
    except ValueError as exc:
        raise ValueError("--expected-output-mapping must contain comma-separated integers") from exc
    if len(mapping) != n or sorted(mapping) != list(range(n)):
        raise ValueError(f"--expected-output-mapping must be a permutation of 0..{n - 1}")
    return mapping


def write_json_report(path: Path, report: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--layers", required=True, type=Path)
    parser.add_argument("--output-mode", choices=("fixed", "permuted"), required=True)
    parser.add_argument("--block", default="last")
    parser.add_argument("--expected-depth", type=int)
    parser.add_argument("--expected-cnot", type=int)
    parser.add_argument(
        "--expected-output-mapping",
        help="optional comma-separated physical-to-target row permutation",
    )
    parser.add_argument("--exhaustive-limit", type=int, default=16)
    parser.add_argument(
        "--random-vectors",
        type=int,
        default=4096,
        help="deterministic extra vector checks (mainly useful above exhaustive limit)",
    )
    parser.add_argument("--random-seed", type=int, default=0x5347455353)
    parser.add_argument("--json-out", type=Path)
    args = parser.parse_args()

    errors: list[str] = []
    try:
        target = read_bp_matrix(args.matrix)
        blocks = read_layer_blocks(args.layers)
        block_index, block = select_block(blocks, args.block)
    except (OSError, ValueError) as exc:
        print("AUDIT_STATUS=FAILED")
        print(f"error={exc}")
        if args.json_out:
            write_json_report(
                args.json_out,
                {
                    "status": "FAILED",
                    "matrix": str(args.matrix),
                    "layers": str(args.layers),
                    "errors": [str(exc)],
                },
            )
        return 1

    n = len(target)
    layers = block.layers
    depth = len(layers)
    cnot = sum(len(layer) for layer in layers)
    errors.extend(validate_layers(layers, n))

    if block.declared_depth is not None and block.declared_depth != depth:
        errors.append(
            f"footer depth {block.declared_depth} differs from parsed depth {depth}"
        )
    if block.declared_cnot is not None and block.declared_cnot != cnot:
        errors.append(
            f"footer CNOT {block.declared_cnot} differs from parsed CNOT {cnot}"
        )
    if args.expected_depth is not None and args.expected_depth != depth:
        errors.append(f"expected depth {args.expected_depth}, parsed {depth}")
    if args.expected_cnot is not None and args.expected_cnot != cnot:
        errors.append(f"expected CNOT {args.expected_cnot}, parsed {cnot}")

    target_rank = gf2_rank(target, n)
    if target_rank != n:
        errors.append(f"target matrix is singular: rank {target_rank} < {n}")

    if errors:
        actual = []
        basis_actual = []
        mapping = None
    else:
        actual = propagate_rows(n, layers)
        basis_actual = rows_from_basis_execution(n, layers)
        if actual != basis_actual:
            errors.append("row propagation and basis-vector simulation disagree")
        actual_rank = gf2_rank(actual, n)
        if actual_rank != n:
            errors.append(f"circuit matrix is singular: rank {actual_rank} < {n}")
        mapping, mapping_error = output_mapping(actual, target, args.output_mode)
        if mapping_error:
            errors.append(mapping_error)

    try:
        expected_mapping = parse_expected_mapping(args.expected_output_mapping, n)
    except ValueError as exc:
        expected_mapping = None
        errors.append(str(exc))
    if (
        not errors
        and expected_mapping is not None
        and mapping is not None
        and expected_mapping != mapping
    ):
        errors.append(
            "computed physical-to-target row mapping differs from the declared mapping"
        )

    if not errors and mapping is not None:
        for wire in range(n):
            basis = 1 << wire
            output = execute_bits(basis, layers)
            if output != expected_output(basis, target, mapping):
                errors.append(f"basis-vector mismatch for input wire {wire}")
                break
            if execute_bits_reverse(output, layers) != basis:
                errors.append(f"reverse execution failed for input wire {wire}")
                break

    exhaustive_vectors = 0
    if not errors and mapping is not None and n <= args.exhaustive_limit:
        exhaustive_vectors = 1 << n
        for state in range(exhaustive_vectors):
            if execute_bits(state, layers) != expected_output(state, target, mapping):
                errors.append(f"exhaustive mismatch for input {state}")
                break

    random_vectors = 0
    if (
        not errors
        and mapping is not None
        and n > args.exhaustive_limit
        and args.random_vectors > 0
    ):
        rng = random.Random(args.random_seed)
        for index in range(args.random_vectors):
            state = rng.getrandbits(n)
            output = execute_bits(state, layers)
            if output != expected_output(state, target, mapping):
                errors.append(f"deterministic random-vector mismatch at sample {index}")
                break
            if execute_bits_reverse(output, layers) != state:
                errors.append(f"reverse random-vector mismatch at sample {index}")
                break
            random_vectors += 1

    # CNOT circuits and target maps are linear.  Equality on all n standard
    # basis vectors therefore proves equality on every one of the 2^n inputs.
    linear_basis_proof = not errors and mapping is not None

    report: dict[str, object] = {
        "status": "FAILED" if errors else "VERIFIED",
        "matrix": str(args.matrix),
        "matrix_sha256": sha256(args.matrix),
        "layers": str(args.layers),
        "layers_sha256": sha256(args.layers),
        "blocks": len(blocks),
        "selected_block": block_index,
        "n": n,
        "depth": depth,
        "cnot": cnot,
        "output_mode": args.output_mode,
        "target_rank": target_rank,
        "target_matrix_sha256": rows_sha256(target, n),
        "circuit_matrix_sha256": rows_sha256(actual, n) if actual else None,
        "metadata_present": block.declared_depth is not None,
        "basis_matrix_agreement": bool(actual) and actual == basis_actual,
        "linear_basis_proof_vectors": n if linear_basis_proof else 0,
        "all_inputs_proved": linear_basis_proof,
        "exhaustive_vectors": exhaustive_vectors,
        "random_vectors": random_vectors,
        "random_seed": args.random_seed,
        "physical_to_target_rows": mapping,
        "errors": errors,
    }

    print(f"AUDIT_STATUS={'FAILED' if errors else 'VERIFIED'}")
    print(f"matrix={args.matrix}")
    print(f"matrix_sha256={sha256(args.matrix)}")
    print(f"layers={args.layers}")
    print(f"layers_sha256={sha256(args.layers)}")
    print(f"blocks={len(blocks)}")
    print(f"selected_block={block_index}")
    print(f"n={n}")
    print(f"depth={depth}")
    print(f"CNOT={cnot}")
    print(f"output_mode={args.output_mode}")
    print(f"target_rank={target_rank}")
    print(f"metadata_present={block.declared_depth is not None}")
    print(f"basis_matrix_agreement={bool(actual) and actual == basis_actual}")
    print(f"linear_basis_proof_vectors={n if linear_basis_proof else 0}")
    print(f"all_inputs_proved={linear_basis_proof}")
    print(f"exhaustive_vectors={exhaustive_vectors}")
    print(f"random_vectors={random_vectors}")
    print(f"target_matrix_sha256={rows_sha256(target, n)}")
    if actual:
        print(f"circuit_matrix_sha256={rows_sha256(actual, n)}")
    if mapping is not None:
        print("physical_to_target_rows=" + ",".join(map(str, mapping)))
    for error in errors:
        print(f"ERROR={error}")
    if args.json_out:
        write_json_report(args.json_out, report)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
