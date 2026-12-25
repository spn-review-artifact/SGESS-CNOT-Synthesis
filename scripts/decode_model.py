#!/usr/bin/env python3
"""Decode a SAT model (solver 'v' lines) into a layered CNOT circuit and verify it.

Usage:
    decode_model.py --map inst.map --model solver.log --matrix M.txt
    decode_model.py --map inst.map --model solver.log --matrix RESIDUAL.txt \
        --prefix-layers fixed.layers --suffix-layers fixed.layers \
        --composed-matrix AES.txt

- Reads positive g_{layer}_{src}_{dst} literals from the model.
- Groups them by layer, checks each layer is a directed matching (<=1 gate/wire).
- Recomputes the 32x32 GF(2) product and checks it equals the target matrix.
- Optional prefix/suffix layer files lift a residual witness to a complete circuit.
- --composed-matrix independently verifies the lifted circuit's final matrix.

Exit code 0 iff the decoded circuit is a valid implementation of the target.
"""
from __future__ import annotations
import argparse, re, sys
from pathlib import Path


def read_bp_matrix(path: Path) -> list[int]:
    t = path.read_text(encoding="utf-8").split()
    _, r, c = map(int, t[:3]); v = list(map(int, t[3:]))
    M = []
    for i in range(r):
        row = 0
        for j in range(c):
            if v[i * c + j]:
                row |= 1 << j
        M.append(row)
    return M


def read_map(path: Path) -> dict[int, str]:
    d = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) == 2:
            d[int(parts[0])] = parts[1]
    return d


def read_model(path: Path) -> set[int]:
    """Collect the set of variables assigned true from DIMACS 'v' lines."""
    true_vars: set[int] = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s.startswith("v "):
            for tok in s[2:].split():
                x = int(tok)
                if x > 0:
                    true_vars.add(x)
    return true_vars


def read_layers(path: Path) -> list[list[tuple[int, int]]]:
    """Read one CNOT layer per line as ``src dst src dst ...``."""
    layers: list[list[tuple[int, int]]] = []
    for line_number, line in enumerate(
        path.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = line.strip()
        if not line or line.startswith("#") or line.startswith("CNOT:"):
            continue
        values = list(map(int, line.split()))
        if len(values) % 2:
            raise ValueError(f"{path}:{line_number}: odd number of wire indices")
        layers.append(
            [(values[i], values[i + 1]) for i in range(0, len(values), 2)]
        )
    return layers


def format_layers(layers: list[list[tuple[int, int]]]) -> str:
    """Serialize non-empty matching layers as ``src dst ...`` lines."""
    if any(not layer for layer in layers):
        raise ValueError("layer-file format cannot preserve an empty layer")
    return "".join(
        " ".join(str(wire) for gate in sorted(layer) for wire in gate) + "\n"
        for layer in layers
    )


def write_layers(path: Path, layers: list[list[tuple[int, int]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(format_layers(layers), encoding="utf-8", newline="\n")


def check_layered_circuit(
    layers: list[list[tuple[int, int]]], n: int, label: str
) -> None:
    """Reject invalid wires, self-CNOTs, and wire reuse inside a layer."""
    for layer_number, gates in enumerate(layers, start=1):
        touched: set[int] = set()
        for src, dst in gates:
            if not (0 <= src < n and 0 <= dst < n):
                raise ValueError(
                    f"{label} layer {layer_number}: wire outside [0,{n - 1}]: "
                    f"{src}->{dst}"
                )
            if src == dst:
                raise ValueError(
                    f"{label} layer {layer_number}: self-CNOT {src}->{dst}"
                )
            if src in touched or dst in touched:
                raise ValueError(
                    f"{label} layer {layer_number}: wire reused in {gates}"
                )
            touched.add(src)
            touched.add(dst)


def apply_layers(
    state: list[int], layers: list[list[tuple[int, int]]]
) -> list[int]:
    """Apply chronological CNOT layers to a row-represented GF(2) matrix."""
    state = state[:]
    for gates in layers:
        for src, dst in gates:
            state[dst] ^= state[src]
    return state


def same_matrix(
    actual: list[int], target: list[int], allow_output_permutation: bool
) -> bool:
    if allow_output_permutation:
        return sorted(actual) == sorted(target)
    return actual == target


def output_permutation(actual: list[int], target: list[int]) -> list[int]:
    """Return target-row indices selected by actual physical output rows."""
    remaining: dict[int, list[int]] = {}
    for target_row, value in enumerate(target):
        remaining.setdefault(value, []).append(target_row)
    permutation: list[int] = []
    for value in actual:
        candidates = remaining.get(value)
        if not candidates:
            raise ValueError("actual rows are not a permutation of target rows")
        permutation.append(candidates.pop(0))
    return permutation


def decode_model_layers(
    names: dict[int, str], true_vars: set[int]
) -> list[list[tuple[int, int]]]:
    """Decode all encoded layers, retaining empty leading/trailing layers."""
    gate_re = re.compile(r"^g_(\d+)_(\d+)_(\d+)$")
    encoded_layers = [
        int(match.group(1))
        for name in names.values()
        if (match := gate_re.match(name)) is not None
    ]
    if not encoded_layers:
        return []

    layers: list[list[tuple[int, int]]] = [
        [] for _ in range(max(encoded_layers) + 1)
    ]
    for var in true_vars:
        name = names.get(var)
        if not name:
            continue
        match = gate_re.match(name)
        if match:
            layer, src, dst = map(int, match.groups())
            layers[layer].append((src, dst))
    return layers


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--map", type=Path, required=True)
    ap.add_argument("--model", type=Path, required=True, help="solver stdout with 'v' lines")
    ap.add_argument("--matrix", type=Path, required=True, help="target matrix (bp format)")
    ap.add_argument(
        "--allow-output-permutation",
        action="store_true",
        help="accept a row permutation of the target (free output-wire relabeling)",
    )
    ap.add_argument(
        "--prefix-layers",
        type=Path,
        help="fixed layers executed before the decoded SAT witness",
    )
    ap.add_argument(
        "--suffix-layers",
        type=Path,
        help="fixed layers executed after the decoded SAT witness",
    )
    ap.add_argument(
        "--composed-matrix",
        type=Path,
        help="target matrix for prefix + decoded witness + suffix",
    )
    ap.add_argument(
        "--out-layers",
        type=Path,
        help="write the verified decoded witness as one CNOT layer per line",
    )
    ap.add_argument(
        "--out-composed-layers",
        type=Path,
        help="write the verified prefix + decoded + suffix circuit",
    )
    args = ap.parse_args()

    if args.composed_matrix and not (args.prefix_layers or args.suffix_layers):
        ap.error("--composed-matrix requires --prefix-layers and/or --suffix-layers")
    if args.out_composed_layers and not args.composed_matrix:
        ap.error("--out-composed-layers requires --composed-matrix")

    names = read_map(args.map)
    true_vars = read_model(args.model)
    target = read_bp_matrix(args.matrix)
    n = len(target)

    decoded_layers = decode_model_layers(names, true_vars)
    try:
        check_layered_circuit(decoded_layers, n, "decoded")
    except ValueError as error:
        print(f"FAIL: {error}")
        return 1

    for layer_number, gates in enumerate(decoded_layers, start=1):
        print(f"  depth {layer_number}: {len(gates)} CNOT  {sorted(gates)}")

    decoded_state = apply_layers([1 << i for i in range(n)], decoded_layers)
    decoded_total = sum(map(len, decoded_layers))
    decoded_ok = same_matrix(
        decoded_state, target, args.allow_output_permutation
    )
    print(
        f"\n#CNOT = {decoded_total} | encoded depth = {len(decoded_layers)} "
        f"| matrix == target : {decoded_ok}"
    )
    if not decoded_ok:
        return 1
    if args.allow_output_permutation:
        print(
            "output permutation (physical row -> target row) = "
            f"{output_permutation(decoded_state, target)}"
        )

    prefix = read_layers(args.prefix_layers) if args.prefix_layers else []
    suffix = read_layers(args.suffix_layers) if args.suffix_layers else []
    all_layers: list[list[tuple[int, int]]] | None = None
    if prefix or suffix:
        try:
            check_layered_circuit(prefix, n, "prefix")
            check_layered_circuit(suffix, n, "suffix")
        except ValueError as error:
            print(f"FAIL: {error}")
            return 1

        # Chronological composition: prefix, decoded witness, then suffix.
        all_layers = prefix + decoded_layers + suffix
        composed_state = apply_layers([1 << i for i in range(n)], all_layers)
        composed_target = (
            read_bp_matrix(args.composed_matrix)
            if args.composed_matrix
            else composed_state
        )
        composed_ok = same_matrix(
            composed_state, composed_target, args.allow_output_permutation
        )
        composed_total = sum(map(len, all_layers))
        print(
            f"lifted #CNOT = {composed_total} | lifted depth = {len(all_layers)} "
            f"| matrix == composed target : {composed_ok}"
        )
        if not composed_ok:
            return 1

    try:
        if args.out_layers:
            write_layers(args.out_layers, decoded_layers)
            print(f"wrote decoded layers: {args.out_layers}")
        if args.out_composed_layers:
            assert all_layers is not None
            write_layers(args.out_composed_layers, all_layers)
            print(f"wrote composed layers: {args.out_composed_layers}")
    except ValueError as error:
        print(f"FAIL: {error}")
        return 1

    return 0


if __name__ == "__main__":
    sys.exit(main())
