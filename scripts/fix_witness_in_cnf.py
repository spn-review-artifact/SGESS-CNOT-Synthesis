#!/usr/bin/env python3
"""Fix every CNOT-choice variable in an existing CNF to a layered witness.

This is a diagnostic tool: it preserves the original matrix-transition CNF and
adds one unit clause for every gate variable.  A SAT result therefore checks
that the encoder accepts the independently verified witness without asking the
solver to rediscover it in a highly symmetric search space.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path


GATE_RE = re.compile(r"^g_(\d+)_(\d+)_(\d+)$")


def read_gate_map(path: Path) -> dict[tuple[int, int, int], int]:
    gates: dict[tuple[int, int, int], int] = {}
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        fields = line.split(maxsplit=1)
        if len(fields) != 2:
            raise ValueError(f"{path}:{line_number}: malformed map line")
        variable = int(fields[0])
        match = GATE_RE.fullmatch(fields[1])
        if match:
            key = tuple(map(int, match.groups()))
            if key in gates:
                raise ValueError(f"duplicate gate variable {key}")
            gates[key] = variable
    if not gates:
        raise ValueError(f"{path}: no g_LAYER_SRC_DST variables found")
    return gates


def read_layers(path: Path) -> list[set[tuple[int, int]]]:
    layers: list[set[tuple[int, int]]] = []
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        fields = [int(token) for token in line.split()]
        if len(fields) % 2:
            raise ValueError(f"{path}:{line_number}: expected SRC DST pairs")
        layer = set(zip(fields[0::2], fields[1::2]))
        if len(layer) * 2 != len(fields):
            raise ValueError(f"{path}:{line_number}: duplicate CNOT")
        used: set[int] = set()
        for src, dst in layer:
            if src == dst:
                raise ValueError(f"{path}:{line_number}: self-CNOT {src}->{dst}")
            if src in used or dst in used:
                raise ValueError(f"{path}:{line_number}: layer is not a matching")
            used.update((src, dst))
        layers.append(layer)
    if not layers:
        raise ValueError(f"{path}: no layers found")
    return layers


def fixed_gate_units(
    gates: dict[tuple[int, int, int], int],
    layers: list[set[tuple[int, int]]],
) -> list[int]:
    encoded_depth = max(layer for layer, _, _ in gates) + 1
    if len(layers) != encoded_depth:
        raise ValueError(
            f"witness has {len(layers)} layers but CNF gate map has depth {encoded_depth}"
        )
    selected = {
        (layer, src, dst)
        for layer, cnot_layer in enumerate(layers)
        for src, dst in cnot_layer
    }
    unknown = selected.difference(gates)
    if unknown:
        raise ValueError(f"witness contains gates absent from map: {sorted(unknown)}")
    return [variable if key in selected else -variable for key, variable in gates.items()]


def write_fixed_cnf(source: Path, destination: Path, units: list[int]) -> tuple[int, int]:
    with source.open("r", encoding="utf-8") as src:
        header = src.readline().split()
        if len(header) != 4 or header[:2] != ["p", "cnf"]:
            raise ValueError(f"{source}: invalid DIMACS header")
        variables, clauses = map(int, header[2:])
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("w", encoding="utf-8", newline="\n") as dst:
            dst.write(f"p cnf {variables} {clauses + len(units)}\n")
            for line in src:
                dst.write(line)
            for literal in units:
                dst.write(f"{literal} 0\n")
    return variables, clauses + len(units)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cnf", type=Path, required=True)
    parser.add_argument("--map", type=Path, required=True)
    parser.add_argument("--layers", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    gates = read_gate_map(args.map)
    layers = read_layers(args.layers)
    units = fixed_gate_units(gates, layers)
    variables, clauses = write_fixed_cnf(args.cnf, args.out, units)
    selected = sum(literal > 0 for literal in units)
    print(f"wrote {args.out}")
    print(
        f"vars={variables} clauses={clauses} fixed_gate_vars={len(units)} "
        f"selected_CNOTs={selected} depth={len(layers)}"
    )


if __name__ == "__main__":
    main()
