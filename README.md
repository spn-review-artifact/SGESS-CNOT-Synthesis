# SGESS: structure-guided exact SAT synthesis

Minimal source and witness artifact for the SGESS manuscript. It contains 31 final resource endpoints,
their target matrices, essential synthesis/verification code and compact evidence records.
Python verification uses only the standard library. See [artifact scope](docs/ARTIFACT_SCOPE.md)
and [environment](docs/ENVIRONMENT.md) for the exact evidence boundaries.

## 1. Verify all published positive witnesses

From this directory, with Python 3.10 or later:

```sh
python scripts/verify_results.py
```

The checker validates matrix/circuit SHA-256, wire indices, parallel-layer legality, resource counts,
and the complete linear map on all basis vectors. For linear CNOT circuits this proves equality on every input.
Reports are written to `results/verification/`. Add `--deep` for exhaustive 16-bit enumeration and extra random vectors.

`results_manifest.tsv` maps every displayed endpoint to its matrix, circuit, output convention and hashes.
F means fixed outputs; P permits only final output relabeling, recorded by the auditor as physical-to-target row indices.

## 2. Run an exact window refinement

Install Kissat separately and make `kissat` available on PATH:

```sh
python scripts/window_resynth.py --matrix matrices/C_BeiKraLea16_4x4_4.txt --layers seeds/table2_16_bkl16.layers --widths 3,4,5 --same-depth --count-bound witness-minus-one --window-order fewest-gates --amo sequential --solver kissat --timeout 3600 --outdir results/bkl16-window
```

The chosen example uses a retained 10/52 seed. Accepted output is checked by the synthesis code against
the original full map. A window UNSAT/timeout is not a global lower bound.

To generate structural residual candidates:

```sh
python scripts/circulant_sat_candidates.py --matrix matrices/C_BeiKraLea16_4x4_4.txt --outdir results/candidates --top 2
```

Build the original structural seed helper on Linux with a C++20/libstdc++ compiler:

```sh
mkdir -p build results
g++ -std=c++20 -O3 -I third_party/circulant_synth/code scripts/sf24_seed_cli.cpp third_party/circulant_synth/code/greedy.cpp third_party/circulant_synth/code/matrix.cpp -o build/sf24_seed_cli
build/sf24_seed_cli matrices/C_BeiKraLea16_4x4_4.txt results/new-seed.layers 5000 51001 100 600 120
```

Create `results/` first if you have not run the preceding commands. Candidate generation and randomized
search are separate from checking the retained manuscript witnesses. Exact historical random trajectories are not guaranteed.

The [AES 9/108 residual-and-lifting example](examples/aes_9_108/README.md) also retains the historical encoder, residual witness and fixed lifting layers.

## 3. Independently check the optimality certificates

The 14 CNFs and DRAT proofs are provided as the separate GitHub Release asset
`sgess-optimality-proofs.zip`. Extract it in this directory; the extracted folder is `proof-data/`.
Install drat-trim separately, then run:

```sh
python scripts/proof_tools.py check --drat-trim /path/to/drat-trim
```

This verifies every CNF/proof hash and requires `s VERIFIED` from the checker.
To reconstruct the exact proof CNFs from the matrices without downloading the proof asset:

```sh
python scripts/proof_tools.py generate
```

The generator must reproduce the archived CNF hashes. Reconstructed CNFs alone are not UNSAT certificates;
the DRAT files must also be checked. Scope and bounds are listed in `proofs/cases.tsv`.
Archived solver/checker logs are in `evidence/proof_checks/`.

## Repository contents

| Path | Purpose |
|---|---|
| `scripts/` | Core synthesis and portable audit/proof entry points |
| `matrices/` | Targets used by the paper |
| `circuits/` | 31 final resource endpoints |
| `seeds/`, `evidence/chains/` | Compact retained refinement inputs and accepted outputs |
| `evidence/accepted_steps.tsv` | Window indices and circuit links for accepted replacements |
| `proofs/cases.tsv` | 14 full-target proof definitions and hashes |
| `third_party/` | Structural code, version, license and compatibility patch |
| `SHA256SUMS.txt` | Checksums of this source artifact |

## Attribution and licensing

Keep the original [third-party license](third_party/circulant_synth/LICENSE) and notices.
Author-owned project code has not been assigned a new license by this packaging step;
see [license notice](LICENSE-NOTICE.md) before publishing a licensed open-source release.
