#!/usr/bin/env python3
"""Search for a wire-rotation-symmetric depth-d CNOT circuit for a target matrix.

AES MixColumns is byte-circulant: conjugating by the wire rotation
sigma(i) = (i + 8) mod 32 maps the matrix to itself. This script restricts the
depth-bounded exact SAT encoding to circuits whose every layer is invariant
under that rotation (g[L][s][d] <-> g[L][sigma(s)][sigma(d)]), which shrinks
the search space by roughly the orbit factor. Outcomes:

  SAT   -> an explicit symmetric depth-d circuit (decoded, verified, written);
  UNSAT -> no rotation-symmetric depth-d circuit exists (reportable partial
           negative result; does NOT rule out asymmetric circuits).

Typical use for the d=9 probe:

  python3 scripts/sym_search.py \
      --matrix witnesses/depth10_cnot131/AES.txt --depth 9 --shift 8 \
      --solver ~/kissat_src/build/kissat --timeout 172800 \
      --outdir results/sym_d9

Use --generate-only to just write the CNF (e.g. for cube-and-conquer).
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from cnot_depth_cnf import build_cnot_depth_cnf, read_bp_matrix, bit  # noqa: E402
from window_resynth import (  # noqa: E402
    apply_layers,
    decode_layers,
    run_solver,
    write_layers_file,
)


def check_target_symmetry(target: List[int], shift: int) -> None:
    n = len(target)
    for r in range(n):
        for c in range(n):
            if bit(target[r], c) != bit(target[(r + shift) % n], (c + shift) % n):
                raise SystemExit(
                    f"target does not commute with rotation by {shift} "
                    f"(mismatch at row {r}, col {c}); a symmetric circuit "
                    f"cannot realize it exactly"
                )


def add_symmetry_clauses(cnf, depth: int, n: int, shift: int) -> int:
    """Force every layer to be invariant under the wire rotation."""
    added = 0
    for layer in range(depth):
        for src in range(n):
            for dst in range(n):
                if src == dst:
                    continue
                a = cnf.names[f"g_{layer}_{src}_{dst}"]
                b = cnf.names[f"g_{layer}_{(src + shift) % n}_{(dst + shift) % n}"]
                # link every g -> sigma(g) edge so each rotation orbit (a
                # 4-cycle for shift 8 on 32 wires) is fully chained
                cnf.equiv(a, b)
                added += 2
    return added


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--depth", type=int, required=True)
    parser.add_argument("--shift", type=int, default=8,
                        help="wire rotation amount (8 = AES byte rotation)")
    parser.add_argument("--solver", default="/usr/local/bin/cryptominisat5")
    parser.add_argument("--timeout", type=float, default=172800.0)
    parser.add_argument("--outdir", type=Path, default=Path("results/sym_search"))
    parser.add_argument("--amo", choices=["pairwise", "sequential"], default="sequential")
    parser.add_argument("--no-strengthen", action="store_true")
    parser.add_argument("--drat", action="store_true",
                        help="ask the solver to emit a DRAT proof (UNSAT case)")
    parser.add_argument("--generate-only", action="store_true",
                        help="write the CNF and exit without solving")
    args = parser.parse_args()

    target = read_bp_matrix(args.matrix)
    n = len(target)
    check_target_symmetry(target, args.shift)
    print(f"target: n={n}, commutes with rotation by {args.shift}")

    cnf = build_cnot_depth_cnf(
        target,
        args.depth,
        amo_encoding=args.amo,
        strengthen_activity=not args.no_strengthen,
    )
    sym_clauses = add_symmetry_clauses(cnf, args.depth, n, args.shift)
    tag = f"sym{args.shift}_d{args.depth}"
    print(f"{tag}: vars={cnf.next_var - 1} clauses={len(cnf.clauses)} "
          f"(+{sym_clauses} symmetry clauses)")

    args.outdir.mkdir(parents=True, exist_ok=True)
    cnf_path = args.outdir / f"{tag}.cnf"
    cnf.write_dimacs(cnf_path)
    print(f"wrote {cnf_path}")
    if args.generate_only:
        return

    drat_path = (args.outdir / f"{tag}.drat") if args.drat else None
    print(f"solving with {args.solver} (timeout {args.timeout:.0f}s) ...", flush=True)
    status, seconds, model = run_solver(args.solver, cnf_path, args.timeout, drat_path)
    print(f"result: {status} in {seconds:.1f}s")

    if status == "SAT":
        layers = decode_layers(cnf, model, args.depth, n)
        if apply_layers(n, layers) != target:
            raise SystemExit("decoded circuit FAILS verification against target")
        out_path = args.outdir / f"circuit_{tag}_depth{len(layers)}.txt"
        write_layers_file(out_path, layers)
        gates = sum(len(layer) for layer in layers)
        print(f"*** SYMMETRIC DEPTH-{len(layers)} CIRCUIT FOUND ({gates} CNOTs) ***")
        print(f"*** verified against target and written to {out_path} ***")
    elif status == "UNSAT":
        print(f"no rotation-{args.shift}-symmetric depth-{args.depth} circuit exists "
              f"for this target (partial negative result)")
        if drat_path is not None and drat_path.exists():
            print(f"DRAT proof at {drat_path} — verify with drat-trim")


if __name__ == "__main__":
    main()
