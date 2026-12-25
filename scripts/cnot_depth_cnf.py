#!/usr/bin/env python3
"""Generate DIMACS CNF for depth-bounded ancilla-free CNOT synthesis.

The default model fixes the exact output order.  The optional
``--allow-output-permutation`` mode instead accepts any permutation of the
target rows, matching papers that treat final wire relabeling as free.
"""

from __future__ import annotations

import argparse
from pathlib import Path


class Cnf:
    def __init__(self) -> None:
        self.next_var = 1
        self.clauses: list[list[int]] = []
        self.names: dict[str, int] = {}

    def var(self, name: str) -> int:
        if name not in self.names:
            self.names[name] = self.next_var
            self.next_var += 1
        return self.names[name]

    def add(self, *lits: int) -> None:
        self.clauses.append(list(lits))

    def unit(self, var: int, value: bool) -> None:
        self.add(var if value else -var)

    def equiv(self, a: int, b: int) -> None:
        self.add(-a, b)
        self.add(a, -b)

    def gated_xor(self, gate: int, out: int, a: int, b: int) -> None:
        """Add gate -> (out == a XOR b)."""
        self.add(-gate, -a, -b, -out)
        self.add(-gate, -a, b, out)
        self.add(-gate, a, -b, out)
        self.add(-gate, a, b, -out)

    def at_most_one(self, vars_: list[int], prefix: str, encoding: str) -> None:
        if encoding == "pairwise":
            for i in range(len(vars_)):
                for j in range(i + 1, len(vars_)):
                    self.add(-vars_[i], -vars_[j])
            return

        if encoding != "sequential":
            raise ValueError(f"unknown at-most-one encoding: {encoding}")
        if len(vars_) <= 1:
            return

        # Sinz sequential counter for at-most-one. It trades auxiliary
        # variables for substantially fewer clauses on the 62 gate literals
        # touching each qubit of a 32-wire layer.
        aux = [self.var(f"{prefix}_s_{i}") for i in range(len(vars_) - 1)]
        self.add(-vars_[0], aux[0])
        for i in range(1, len(vars_) - 1):
            self.add(-vars_[i], aux[i])
            self.add(-aux[i - 1], aux[i])
            self.add(-vars_[i], -aux[i - 1])
        self.add(-vars_[-1], -aux[-1])

    def exactly_k(self, vars_: list[int], k: int, prefix: str) -> None:
        """Encode exactly k true literals with an exact unary DP counter."""
        n = len(vars_)
        if not 0 <= k <= n:
            self.add()
            return

        # count_i_j means at least j of the first i literals are true.
        def count(i: int, j: int) -> int:
            return self.var(f"{prefix}_count_{i}_{j}")

        for i in range(n + 1):
            self.unit(count(i, 0), True)
        for j in range(1, n + 1):
            self.unit(count(0, j), False)

        for i in range(1, n + 1):
            x = vars_[i - 1]
            for j in range(1, n + 1):
                out = count(i, j)
                same = count(i - 1, j)
                lower = count(i - 1, j - 1)
                # out <-> same OR (lower AND x)
                self.add(-same, out)
                self.add(-lower, -x, out)
                self.add(-out, same, lower)
                self.add(-out, same, x)

        self.unit(count(n, k), True)
        if k < n:
            self.unit(count(n, k + 1), False)

    def at_most_k(self, vars_: list[int], k: int, prefix: str) -> None:
        """Sinz sequential-counter at-most-k. Sound; register capped at k.

        Encodes ``sum(vars_) <= k`` with O(len*k) aux vars/clauses. Used by the
        global CNOT-count budget (--max-count) and the light-cone caps.
        """
        n = len(vars_)
        if k >= n:
            return
        if k < 0:
            self.add()  # empty clause -> UNSAT
            return
        if k == 0:
            for v in vars_:
                self.add(-v)
            return

        def s(i: int, j: int) -> int:
            return self.var(f"{prefix}_r_{i}_{j}")

        # First literal.
        self.add(-vars_[0], s(0, 1))
        for j in range(2, k + 1):
            self.add(-s(0, j))
        # Remaining literals.
        for i in range(1, n):
            self.add(-vars_[i], s(i, 1))
            self.add(-s(i - 1, 1), s(i, 1))
            for j in range(2, k + 1):
                self.add(-vars_[i], -s(i - 1, j - 1), s(i, j))
                self.add(-s(i - 1, j), s(i, j))
            self.add(-vars_[i], -s(i - 1, k))  # overflow: would make k+1

    def lex_le(self, left: list[int], right: list[int], prefix: str) -> None:
        """Enforce (left) <=_lex (right) over equal-length variable lists.

        Sound lex-leader building block. With `right` an image of `left` under a
        symmetry, adding this for every generator keeps the lex-min orbit rep.
        """
        if len(left) != len(right):
            raise ValueError("lex_le needs equal-length lists")
        eq_prev: int | None = None  # None == "prefix all-equal so far" (true)
        last = len(left) - 1
        for idx, (p, q) in enumerate(zip(left, right)):
            # If equal so far, force p <= q (i.e. p -> q).
            if eq_prev is None:
                self.add(-p, q)
            else:
                self.add(-eq_prev, -p, q)
            if idx == last:
                break
            eq_cur = self.var(f"{prefix}_eq_{idx}")
            if eq_prev is None:
                # eq_cur <-> (p == q)
                self.add(-eq_cur, -p, q)
                self.add(-eq_cur, p, -q)
                self.add(eq_cur, -p, -q)
                self.add(eq_cur, p, q)
            else:
                # eq_cur <-> eq_prev AND (p == q)
                self.add(-eq_cur, eq_prev)
                self.add(-eq_cur, -p, q)
                self.add(-eq_cur, p, -q)
                self.add(-eq_prev, -p, -q, eq_cur)
                self.add(-eq_prev, p, q, eq_cur)
            eq_prev = eq_cur

    def write_dimacs(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline="\n") as f:
            f.write(f"p cnf {self.next_var - 1} {len(self.clauses)}\n")
            for clause in self.clauses:
                f.write(" ".join(map(str, clause)) + " 0\n")

    def write_map(self, path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", encoding="utf-8", newline="\n") as f:
            for name, var in sorted(self.names.items(), key=lambda item: item[1]):
                f.write(f"{var} {name}\n")


def identity(n: int) -> list[int]:
    return [1 << i for i in range(n)]


def cnot_target(n: int, src: int, dst: int) -> list[int]:
    rows = identity(n)
    rows[dst] ^= rows[src]
    return rows


def prefix4() -> list[int]:
    return [0b0001, 0b0011, 0b0111, 0b1111]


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


def bit(row: int, idx: int) -> bool:
    return bool((row >> idx) & 1)


def build_cnot_depth_cnf(
    target: list[int],
    depth: int,
    amo_encoding: str = "pairwise",
    require_nonempty_layers: bool = False,
    strengthen_activity: bool = False,
    split_layer_count: tuple[int, int] | None = None,
    split_layer_target_pattern: tuple[int, str] | None = None,
    split_layer_gate: tuple[int, int, int] | None = None,
    max_count: int | None = None,
    symbreak_rot4: bool = False,
    lightcone: bool = False,
    allow_output_permutation: bool = False,
) -> Cnf:
    n = len(target)
    cnf = Cnf()
    activity_layers = set(range(depth)) if strengthen_activity else set()
    # A global gate-count bound only needs one Boolean per potential target
    # wire, not one Boolean per directed CNOT.  Since every layer is a
    # matching, ``active(layer, dst)`` is true iff exactly one gate targets
    # ``dst`` and hence the number of active targets is exactly the number of
    # CNOTs.  Materializing activity variables for count-bounded instances
    # makes the cardinality network O(depth*n*bound) instead of
    # O(depth*n*(n-1)*bound), without changing the solution set.
    if max_count is not None:
        activity_layers.update(range(depth))
    if split_layer_count is not None:
        split_layer, split_count = split_layer_count
        if not 0 <= split_layer < depth:
            raise ValueError(f"split layer {split_layer} is outside depth {depth}")
        if not 0 <= split_count <= n // 2:
            raise ValueError(f"split count must be between 0 and {n // 2}")
        activity_layers.add(split_layer)
    if split_layer_target_pattern is not None:
        split_layer, pattern = split_layer_target_pattern
        if not 0 <= split_layer < depth:
            raise ValueError(f"split layer {split_layer} is outside depth {depth}")
        if len(pattern) != n:
            raise ValueError(f"target pattern must have length {n}, got {len(pattern)}")
        bad_chars = set(pattern) - {"0", "1", "x", "X", "?"}
        if bad_chars:
            raise ValueError(f"target pattern contains invalid characters: {sorted(bad_chars)}")
        activity_layers.add(split_layer)
    if split_layer_gate is not None:
        split_layer, src, dst = split_layer_gate
        if not 0 <= split_layer < depth:
            raise ValueError(f"split layer {split_layer} is outside depth {depth}")
        if not (0 <= src < n and 0 <= dst < n and src != dst):
            raise ValueError(f"invalid CNOT gate {src}->{dst} for n={n}")

    def g(layer: int, src: int, dst: int) -> int:
        return cnf.var(f"g_{layer}_{src}_{dst}")

    def m(layer: int, row: int, col: int) -> int:
        return cnf.var(f"m_{layer}_{row}_{col}")

    def active(layer: int, row: int) -> int:
        return cnf.var(f"active_{layer}_{row}")

    def output_row(row: int, target_row: int) -> int:
        return cnf.var(f"output_row_{row}_{target_row}")

    # Allocate all variables deterministically. This keeps map files stable.
    for layer in range(depth):
        for src in range(n):
            for dst in range(n):
                if src != dst:
                    g(layer, src, dst)
    for layer in range(depth + 1):
        for row in range(n):
            for col in range(n):
                m(layer, row, col)
    if activity_layers:
        for layer in sorted(activity_layers):
            for row in range(n):
                active(layer, row)
    if allow_output_permutation:
        for row in range(n):
            for target_row in range(n):
                output_row(row, target_row)

    # Initial matrix is identity.
    for row in range(n):
        for col in range(n):
            cnf.unit(m(0, row, col), bit(1 << row, col))

    # Every layer is a directed matching.
    for layer in range(depth):
        layer_gates = []
        for q in range(n):
            touching = []
            for src in range(n):
                for dst in range(n):
                    if src != dst and (src == q or dst == q):
                        touching.append(g(layer, src, dst))
            cnf.at_most_one(touching, f"amo_{layer}_{q}", amo_encoding)
        if require_nonempty_layers:
            if layer in activity_layers:
                layer_gates = [active(layer, row) for row in range(n)]
            else:
                for src in range(n):
                    for dst in range(n):
                        if src != dst:
                            layer_gates.append(g(layer, src, dst))
            cnf.add(*layer_gates)

    if activity_layers:
        # active(layer, row) is true exactly when the row is targeted in that
        # layer. Matching constraints already guarantee at most one incoming
        # CNOT, so this compact variable also strengthens propagation.
        for layer in sorted(activity_layers):
            for row in range(n):
                incoming = [g(layer, src, row) for src in range(n) if src != row]
                for gate in incoming:
                    cnf.add(-gate, active(layer, row))
                cnf.add(-active(layer, row), *incoming)

    if strengthen_activity:
        # A row that differs from its initial basis row has to be targeted at
        # least once. If an input bit occurs in multiple final rows, its
        # original wire has to be used as a source at least once to spread it.
        target_row_set = set(target)
        for row, target_row in enumerate(target):
            # With free output permutation, physical row ``row`` may finish as
            # any target row.  Requiring activity is sound only when its
            # initial basis row is absent from the complete target row set.
            must_change = (
                (1 << row) not in target_row_set
                if allow_output_permutation
                else target_row != 1 << row
            )
            if must_change:
                cnf.add(*(active(layer, row) for layer in range(depth)))
        for col in range(n):
            column_weight = sum(bit(target_row, col) for target_row in target)
            if column_weight > 1:
                cnf.add(
                    *(
                        g(layer, col, dst)
                        for layer in range(depth)
                        for dst in range(n)
                        if dst != col
                    )
                )

    if split_layer_count is not None:
        split_layer, split_count = split_layer_count
        cnf.exactly_k(
            [active(split_layer, row) for row in range(n)],
            split_count,
            f"split_{split_layer}_{split_count}",
        )
    if split_layer_target_pattern is not None:
        split_layer, pattern = split_layer_target_pattern
        for row, value in enumerate(pattern):
            if value == "1":
                cnf.unit(active(split_layer, row), True)
            elif value == "0":
                cnf.unit(active(split_layer, row), False)
    if split_layer_gate is not None:
        split_layer, src, dst = split_layer_gate
        cnf.unit(g(split_layer, src, dst), True)

    # Layer transitions.
    for layer in range(depth):
        for row in range(n):
            incoming = [g(layer, src, row) for src in range(n) if src != row]
            for col in range(n):
                cur = m(layer, row, col)
                nxt = m(layer + 1, row, col)

                # If row is not targeted by any CNOT, it remains unchanged.
                if layer in activity_layers:
                    cnf.add(active(layer, row), -cur, nxt)
                    cnf.add(active(layer, row), cur, -nxt)
                else:
                    cnf.add(*incoming, -cur, nxt)
                    cnf.add(*incoming, cur, -nxt)

                # If CNOT(src -> row) is chosen, row ^= src.
                for src in range(n):
                    if src == row:
                        continue
                    cnf.gated_xor(g(layer, src, row), nxt, cur, m(layer, src, col))

    # Final target matrix.  In permutation mode, output_row(r, t) selects the
    # target row implemented by physical row r.  Row/column exactly-one
    # constraints make this selection a bijection, and the gated bit clauses
    # connect it to the propagated matrix state.
    if allow_output_permutation:
        for row in range(n):
            choices = [output_row(row, target_row) for target_row in range(n)]
            cnf.add(*choices)
            cnf.at_most_one(choices, f"output_row_amo_{row}", amo_encoding)
        for target_row in range(n):
            choices = [output_row(row, target_row) for row in range(n)]
            cnf.add(*choices)
            cnf.at_most_one(
                choices, f"output_target_amo_{target_row}", amo_encoding
            )
        for row in range(n):
            for target_row, target_bits in enumerate(target):
                selected = output_row(row, target_row)
                for col in range(n):
                    value = m(depth, row, col)
                    cnf.add(-selected, value if bit(target_bits, col) else -value)
    else:
        for row, target_row in enumerate(target):
            for col in range(n):
                cnf.unit(m(depth, row, col), bit(target_row, col))

    # --- Optional accelerators (all sound: preserve SAT/UNSAT) ---

    # Global CNOT-count budget.  Count active target wires rather than all
    # directed gate literals.  The activity equivalence above plus the layer
    # matching constraint makes this exactly the same cardinality.
    if max_count is not None:
        all_gates = [
            active(layer, dst)
            for layer in range(depth)
            for dst in range(n)
        ]
        cnf.at_most_k(all_gates, max_count, "maxcount")

    # Light-cone caps: row support of the layer-l matrix is <= 2**l (each layer
    # at most doubles any wire's support). Only bites while 2**l < n.
    if lightcone:
        for layer in range(1, depth):
            cap = 1 << layer
            if cap >= n:
                break
            for row in range(n):
                cnf.at_most_k(
                    [m(layer, row, col) for col in range(n)], cap, f"lc_{layer}_{row}"
                )

    # Z4 block-rotation symmetry breaking (only sound when the target is fixed
    # by the wire permutation pi: w -> (w+8) mod 32, i.e. block-circulant MC).
    if symbreak_rot4:
        if n != 32:
            raise ValueError("--symbreak-rot4 requires n=32 (4 byte-blocks of 8)")

        def rot(w: int, k: int) -> int:
            return (w + 8 * k) % n

        for i in range(n):
            for j in range(n):
                if bit(target[i], j) != bit(target[rot(i, 1)], rot(j, 1)):
                    raise ValueError(
                        "--symbreak-rot4: target is NOT invariant under the block "
                        "rotation; using it would be unsound (risk of false UNSAT)."
                    )
        gate_order = [
            (layer, src, dst)
            for layer in range(depth)
            for src in range(n)
            for dst in range(n)
            if src != dst
        ]
        left = [g(l, s, d) for (l, s, d) in gate_order]
        for k in (1, 2, 3):
            right = [g(l, rot(s, k), rot(d, k)) for (l, s, d) in gate_order]
            cnf.lex_le(left, right, f"symrot_{k}")

    return cnf


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--depth", type=int, required=True)
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--target", choices=["identity", "cnot01", "prefix4"], default="prefix4")
    parser.add_argument("--matrix", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="output DIMACS CNF file")
    parser.add_argument("--map", type=Path, help="optional variable map file")
    parser.add_argument(
        "--amo",
        choices=["pairwise", "sequential"],
        default="pairwise",
        help="at-most-one encoding for gates touching a qubit",
    )
    parser.add_argument(
        "--require-nonempty-layers",
        action="store_true",
        help="require at least one CNOT in every layer",
    )
    parser.add_argument(
        "--strengthen-activity",
        action="store_true",
        help="add target-activity variables and redundant wire-activity constraints",
    )
    parser.add_argument(
        "--split-layer-count",
        metavar="LAYER:COUNT",
        help="restrict one layer to exactly COUNT CNOTs for complete case splitting",
    )
    parser.add_argument(
        "--split-layer-target-pattern",
        metavar="LAYER:PATTERN",
        help=(
            "fix target activity in one layer; PATTERN is a 0/1/? string "
            "with one character per wire"
        ),
    )
    parser.add_argument(
        "--split-layer-gate",
        metavar="LAYER:SRC:DST",
        help="force one concrete CNOT gate in one layer for case splitting",
    )
    parser.add_argument(
        "--max-count",
        type=int,
        metavar="B",
        help="upper-bound the total number of CNOT gates by B (count-optimality)",
    )
    parser.add_argument(
        "--symbreak-rot4",
        action="store_true",
        help=(
            "add Z4 block-rotation lex-leader symmetry breaking; only valid when "
            "the target is block-circulant (e.g. AES MC, not the residual)"
        ),
    )
    parser.add_argument(
        "--allow-output-permutation",
        action="store_true",
        help=(
            "accept any permutation of target rows, treating final output-wire "
            "relabeling as free"
        ),
    )
    parser.add_argument(
        "--lightcone",
        action="store_true",
        help="cap layer-l row support at 2**l (sound support-doubling pruning)",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    split_layer_count = None
    if args.split_layer_count:
        try:
            layer_text, count_text = args.split_layer_count.split(":", 1)
            split_layer_count = (int(layer_text), int(count_text))
        except ValueError as exc:
            raise SystemExit("--split-layer-count must have form LAYER:COUNT") from exc
    split_layer_target_pattern = None
    if args.split_layer_target_pattern:
        try:
            layer_text, pattern = args.split_layer_target_pattern.split(":", 1)
            split_layer_target_pattern = (int(layer_text), pattern)
        except ValueError as exc:
            raise SystemExit("--split-layer-target-pattern must have form LAYER:PATTERN") from exc
    split_layer_gate = None
    if args.split_layer_gate:
        try:
            layer_text, src_text, dst_text = args.split_layer_gate.split(":", 2)
            split_layer_gate = (int(layer_text), int(src_text), int(dst_text))
        except ValueError as exc:
            raise SystemExit("--split-layer-gate must have form LAYER:SRC:DST") from exc
    if args.matrix:
        target = read_bp_matrix(args.matrix)
    elif args.target == "identity":
        target = identity(args.n)
    elif args.target == "cnot01":
        target = cnot_target(args.n, 0, 1)
    elif args.target == "prefix4":
        if args.n != 4:
            raise SystemExit("--target prefix4 requires --n 4")
        target = prefix4()
    else:  # pragma: no cover
        raise AssertionError(args.target)

    cnf = build_cnot_depth_cnf(
        target,
        args.depth,
        amo_encoding=args.amo,
        require_nonempty_layers=args.require_nonempty_layers,
        strengthen_activity=args.strengthen_activity,
        split_layer_count=split_layer_count,
        split_layer_target_pattern=split_layer_target_pattern,
        split_layer_gate=split_layer_gate,
        max_count=args.max_count,
        symbreak_rot4=args.symbreak_rot4,
        lightcone=args.lightcone,
        allow_output_permutation=args.allow_output_permutation,
    )
    cnf.write_dimacs(args.out)
    if args.map:
        cnf.write_map(args.map)
    print(f"wrote {args.out}")
    print(
        f"n={len(target)} depth={args.depth} amo={args.amo} "
        f"nonempty={args.require_nonempty_layers} "
        f"activity={args.strengthen_activity} "
        f"split={split_layer_count} "
        f"pattern={split_layer_target_pattern} "
        f"gate={split_layer_gate} "
        f"max_count={args.max_count} "
        f"symbreak_rot4={args.symbreak_rot4} "
        f"lightcone={args.lightcone} "
        f"output_permutation={args.allow_output_permutation} "
        f"vars={cnf.next_var - 1} clauses={len(cnf.clauses)}"
    )


if __name__ == "__main__":
    main()
