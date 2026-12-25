#!/usr/bin/env python3
"""Produce a small lower-bound certificate for direct residual elimination.

The restricted class contains exactly one CNOT ``i -> j`` for every
off-diagonal one T[j,i] of the unit-upper-triangular residual.  A source row
may be used only after all of its own off-diagonal entries have been cleared,
which induces the natural elimination precedence relation.
"""

from __future__ import annotations

import argparse
from pathlib import Path

from decode_model import read_bp_matrix


def off_diagonal_edges(rows: list[int]) -> set[tuple[int, int]]:
    return {
        (source, target)
        for target, row in enumerate(rows)
        for source in range(len(rows))
        if source != target and ((row >> source) & 1)
    }


def direct_depth_five_certificate(rows: list[int]) -> dict[str, object]:
    """Return the explicit wire-15 precedence/resource contradiction."""
    edges = off_diagonal_edges(rows)
    bottleneck = 15
    incoming = sorted(edge for edge in edges if edge[1] == bottleneck)
    outgoing = sorted(edge for edge in edges if edge[0] == bottleneck)
    incident = incoming + outgoing

    if incoming != [(22, 15)]:
        raise ValueError(f"unexpected incoming edges at wire 15: {incoming}")
    if outgoing != [(15, 0), (15, 1), (15, 3), (15, 4)]:
        raise ValueError(f"unexpected outgoing edges at wire 15: {outgoing}")
    predecessor = (29, 22)
    if predecessor not in edges:
        raise ValueError("expected predecessor edge 29->22 is absent")

    return {
        "edge_count": len(edges),
        "bottleneck_wire": bottleneck,
        "incident_edges": incident,
        "predecessor": predecessor,
        "middle": (22, 15),
        "outgoing": outgoing,
        "lower_bound": 6,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", type=Path, required=True)
    args = parser.parse_args()

    certificate = direct_depth_five_certificate(read_bp_matrix(args.matrix))
    print(f"direct off-diagonal CNOTs = {certificate['edge_count']}")
    print("wire 15 has five incident operations:")
    print(" ", certificate["incident_edges"])
    print("required precedence chain:")
    print("  29->22  <  22->15  <  each of 15->{0,1,3,4}")
    print(
        "In five matching layers, wire 15 must be used in every layer; "
        "22->15 must therefore be layer 1, leaving no earlier layer for 29->22."
    )
    print("restricted direct-elimination depth >= 6")


if __name__ == "__main__":
    main()
