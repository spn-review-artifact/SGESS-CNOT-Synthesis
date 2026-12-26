# SGESS CNOT Synthesis

Source code, benchmark matrices, and circuit witnesses for structure-guided SAT synthesis of low-depth CNOT circuits.

## Contents

- `scripts/` contains synthesis, SAT encoding, decoding, and verification programs.
- `matrices/` contains benchmark target matrices.
- `circuits/` contains 31 final circuit witnesses.
- `seeds/` contains retained initial circuits for window refinement.
- `proofs/` records the proof case definitions and hashes.
- `third_party/` contains third-party source and its license.
- `results_manifest.tsv` maps each result to its target matrix and circuit.

## Verify the circuit witnesses

With Python 3.10 or newer, run from the repository root:

```sh
python scripts/verify_results.py
```

The independent auditor checks the hashes, circuit legality, depth, CNOT count, output convention, and matrix action of each retained witness. Verification reports are written to `results/verification/`.

## Evidence scope

The retained circuit witnesses demonstrate feasible circuits. The CNF instances and DRAT proof files needed to independently replay the recorded optimality certificates are not included. Historical search logs and some original seed circuits are also omitted.

## License

Third-party source retains its original license. A license has not yet been assigned to the authors' own project code. See `LICENSE-NOTICE.md`.

Circuit and matrix hashes are checked against their original bytes, allowing LF and CRLF line-ending variants. The repository disables automatic line-ending conversion so that SHA256SUMS.txt remains stable across Git checkouts.
