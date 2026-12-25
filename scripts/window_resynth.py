#!/usr/bin/env python3
"""Window resynthesis for a layered ancilla-free CNOT circuit.

Slides a width-k window over a verified depth-D layered circuit and asks the
exact SAT encoder whether the window's linear map can be realized in k-1
layers. A single SAT window immediately yields a depth-(D-1) circuit for the
same overall target (the spliced circuit computes the identical matrix); if
every window of every tried width is UNSAT, the circuit is certified
window-wise depth-optimal, which is itself a reportable negative result.

Typical use on the server (from the experiment root):

  python3 scripts/window_resynth.py \
      --layers witnesses/depth10_cnot131/layers_19____AES.txt --block last \
      --widths 3,4,5 --solver /usr/bin/cadical --timeout 7200 \
      --outdir results/window_resynth --matrix matrices_bp_format/AES.txt

Use --dry-run first to sanity-check parsing and window extraction.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from pathlib import Path
from typing import List, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

from cnot_depth_cnf import build_cnot_depth_cnf, read_bp_matrix  # noqa: E402

Layer = List[Tuple[int, int]]  # typing form keeps Python 3.8 compatibility


# ---------------------------------------------------------------------------
# circuit I/O
# ---------------------------------------------------------------------------

def read_layer_blocks(path: Path) -> list[list[Layer]]:
    """Parse a layers file that may contain several circuits.

    Each circuit is a run of layer lines ("src dst src dst ...") terminated by
    a "CNOT: <g> depth: <d>" line. Returns one list of layers per circuit.
    """
    blocks: list[list[Layer]] = []
    current: list[Layer] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("CNOT:"):
            if current:
                blocks.append(current)
                current = []
            continue
        nums = list(map(int, line.split()))
        if len(nums) % 2:
            raise ValueError(f"layer line with odd number of entries: {line}")
        current.append([(nums[i], nums[i + 1]) for i in range(0, len(nums), 2)])
    if current:
        blocks.append(current)
    return blocks


def check_matching(layer: Layer, n: int) -> None:
    used: set[int] = set()
    for src, dst in layer:
        if src == dst or not (0 <= src < n and 0 <= dst < n):
            raise ValueError(f"invalid CNOT {src}->{dst}")
        if src in used or dst in used:
            raise ValueError(f"layer is not a matching at CNOT {src}->{dst}")
        used.add(src)
        used.add(dst)


def apply_layers(n: int, layers: list[Layer], start: list[int] | None = None) -> list[int]:
    matrix = list(start) if start is not None else [1 << i for i in range(n)]
    for layer in layers:
        check_matching(layer, n)
        for src, dst in layer:
            matrix[dst] ^= matrix[src]
    return matrix


def write_layers_file(path: Path, layers: list[Layer]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    gates = sum(len(layer) for layer in layers)
    with path.open("w", encoding="utf-8", newline="\n") as f:
        for layer in layers:
            f.write(" ".join(f"{s} {d}" for s, d in layer) + "\n")
        f.write(f"CNOT: {gates} depth: {len(layers)}\n")


def rows_are_permutation(actual: list[int], target: list[int]) -> bool:
    return sorted(actual) == sorted(target)


# ---------------------------------------------------------------------------
# SAT plumbing
# ---------------------------------------------------------------------------

def run_solver(
    solver: str,
    cnf_path: Path,
    timeout: float,
    drat_path: Path | None,
) -> tuple[str, float, list[int]]:
    """Run a DIMACS solver. Returns (status, seconds, true_literals)."""
    cmd = [solver, str(cnf_path)]
    if drat_path is not None:
        cmd.append(str(drat_path))
    start = time.time()
    try:
        proc = subprocess.run(
            cmd, capture_output=True, text=True, timeout=timeout
        )
    except subprocess.TimeoutExpired:
        return "TIMEOUT", time.time() - start, []
    elapsed = time.time() - start

    if proc.returncode == 10:
        status = "SAT"
    elif proc.returncode == 20:
        status = "UNSAT"
    else:
        status = f"UNKNOWN(rc={proc.returncode})"

    model: list[int] = []
    if status == "SAT":
        for line in proc.stdout.splitlines():
            if line.startswith("v ") or line.startswith("v\t"):
                model.extend(int(tok) for tok in line[1:].split() if tok != "0")
    return status, elapsed, model


def decode_layers(cnf, model: list[int], depth: int, n: int) -> list[Layer]:
    true_vars = {lit for lit in model if lit > 0}
    layers: list[Layer] = []
    for layer in range(depth):
        gates: Layer = []
        for src in range(n):
            for dst in range(n):
                if src != dst:
                    name = f"g_{layer}_{src}_{dst}"
                    var = cnf.names.get(name)
                    if var is not None and var in true_vars:
                        gates.append((src, dst))
        if gates:
            layers.append(gates)
    return layers


# ---------------------------------------------------------------------------
# main driver
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--layers", required=True, type=Path,
                        help="layers file (may contain several circuits)")
    parser.add_argument("--block", default="last",
                        help="which circuit block to use: 'last' or 0-based index")
    parser.add_argument("--widths", default="3,4,5",
                        help="comma-separated window widths to try, in order")
    parser.add_argument(
        "--same-depth",
        action="store_true",
        help=(
            "resynthesize each width-k window in k layers instead of k-1; "
            "with --count-bound witness this is guaranteed feasible and is "
            "useful for fast SAT-backed baseline reconstruction"
        ),
    )
    parser.add_argument(
        "--count-bound",
        choices=["none", "witness", "witness-minus-one"],
        default="none",
        help=(
            "optional CNOT bound for each window: no bound, at most the "
            "original window count, or one fewer than the original count"
        ),
    )
    parser.add_argument(
        "--window-order",
        choices=["chronological", "fewest-gates"],
        default="chronological",
        help="order candidate windows chronologically or by increasing gate count",
    )
    parser.add_argument("--solver", default="/usr/bin/cadical")
    parser.add_argument("--timeout", type=float, default=7200.0,
                        help="per-window solver timeout in seconds")
    parser.add_argument("--outdir", type=Path, default=Path("results/window_resynth"))
    parser.add_argument("--matrix", type=Path,
                        help="optional bp-format target for final permutation check")
    parser.add_argument("--amo", choices=["pairwise", "sequential"], default="sequential")
    parser.add_argument("--no-strengthen", action="store_true",
                        help="disable the redundant activity strengthening")
    parser.add_argument("--drat", action="store_true",
                        help="ask the solver to emit a DRAT proof per UNSAT window")
    parser.add_argument("--stop-on-sat", action="store_true", default=True)
    parser.add_argument("--dry-run", action="store_true",
                        help="only list windows and instance sizes; no solving")
    args = parser.parse_args()

    blocks = read_layer_blocks(args.layers)
    if args.block == "last":
        layers = blocks[-1]
    else:
        layers = blocks[int(args.block)]
    depth = len(layers)
    n = 1 + max(max(max(s, d) for s, d in layer) for layer in layers)
    gates = sum(len(layer) for layer in layers)
    print(f"circuit: depth={depth} gates={gates} n={n} "
          f"(block {'last' if args.block == 'last' else args.block} of {len(blocks)})")

    full_matrix = apply_layers(n, layers)
    if args.matrix:
        target = read_bp_matrix(args.matrix)
        if not rows_are_permutation(full_matrix, target):
            raise SystemExit("circuit output is NOT a row permutation of --matrix; aborting")
        print("circuit verified: output rows are a permutation of the target matrix")

    args.outdir.mkdir(parents=True, exist_ok=True)
    summary_path = args.outdir / "summary.tsv"
    new_file = not summary_path.exists()
    summary = summary_path.open("a", encoding="utf-8", newline="\n")
    if new_file:
        summary.write(
            "width\tstart\ttarget_depth\twindow_gates\tcount_bound\t"
            "vars\tclauses\tstatus\tseconds\n"
        )

    widths = [int(w) for w in args.widths.split(",")]
    found: tuple[int, int, list[Layer]] | None = None

    for width in widths:
        if found:
            break
        starts = list(range(depth - width + 1))
        if args.window_order == "fewest-gates":
            starts.sort(
                key=lambda start: (
                    sum(len(layer) for layer in layers[start:start + width]),
                    start,
                )
            )
        for start in starts:
            window = layers[start:start + width]
            window_matrix = apply_layers(n, window)
            window_gates = sum(len(layer) for layer in window)
            target_depth = width if args.same_depth else width - 1
            if args.count_bound == "none":
                count_bound = None
            elif args.count_bound == "witness":
                count_bound = window_gates
            else:
                count_bound = window_gates - 1
                if count_bound < 0:
                    raise SystemExit("negative window count bound")

            cnf = build_cnot_depth_cnf(
                window_matrix,
                target_depth,
                amo_encoding=args.amo,
                require_nonempty_layers=args.same_depth,
                strengthen_activity=not args.no_strengthen,
                max_count=count_bound,
            )
            tag = f"w{width}_s{start}_d{target_depth}"
            n_vars, n_clauses = cnf.next_var - 1, len(cnf.clauses)

            if args.dry_run:
                print(f"[dry] {tag}: window_gates={window_gates} "
                      f"count_bound={count_bound} "
                      f"vars={n_vars} clauses={n_clauses}")
                continue

            cnf_path = args.outdir / f"{tag}.cnf"
            cnf.write_dimacs(cnf_path)
            drat_path = (args.outdir / f"{tag}.drat") if args.drat else None

            print(f"[run] {tag}: window_gates={window_gates} "
                  f"count_bound={count_bound} "
                  f"vars={n_vars} clauses={n_clauses} ...", flush=True)
            status, seconds, model = run_solver(
                args.solver, cnf_path, args.timeout, drat_path
            )
            print(f"[res] {tag}: {status} in {seconds:.1f}s", flush=True)
            summary.write(
                f"{width}\t{start}\t{target_depth}\t{window_gates}\t"
                f"{count_bound if count_bound is not None else '-'}\t"
                f"{n_vars}\t{n_clauses}\t{status}\t{seconds:.1f}\n"
            )
            summary.flush()
            if status != "UNSAT" and drat_path is not None and drat_path.exists():
                drat_path.unlink()  # only keep proofs of UNSAT windows

            if status == "SAT":
                new_window = decode_layers(cnf, model, target_depth, n)
                # verify the decoded window realizes the window matrix
                if apply_layers(n, new_window) != window_matrix:
                    raise SystemExit(f"{tag}: decoded window FAILS verification")
                spliced = layers[:start] + new_window + layers[start + width:]
                if apply_layers(n, spliced) != full_matrix:
                    raise SystemExit(f"{tag}: spliced circuit FAILS verification")
                prefix = "resynthesized" if len(spliced) == depth else "improved"
                out_path = args.outdir / f"{prefix}_depth{len(spliced)}_{tag}.txt"
                write_layers_file(out_path, spliced)
                if len(spliced) < depth:
                    print(f"*** DEPTH REDUCED: {depth} -> {len(spliced)} ***")
                else:
                    new_gates = sum(len(layer) for layer in spliced)
                    print(
                        f"*** SAT RESYNTHESIS: depth={len(spliced)} "
                        f"gates={gates}->{new_gates} ***"
                    )
                print(f"*** spliced circuit verified and written to {out_path} ***")
                found = (width, start, spliced)
                if args.stop_on_sat:
                    break

    summary.close()
    if not args.dry_run and not found:
        print(
            "all tried windows UNSAT/TIMEOUT under the selected depth/count "
            f"settings for widths {widths} (see {summary_path})"
        )


if __name__ == "__main__":
    main()
