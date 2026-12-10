# Exact Cover Blitz — SWAR SIMD Solver

[![make.fun Competition](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Rank](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/rank.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Reward](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/reward.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)

Pure Python 3.13 standard-library solver for the [Exact Cover Blitz: Fastest 64-Board Solver Wins](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b) competition on [make.fun](https://make.fun).

## Algorithm Overview

Solves batches of up to 64 exact-cover instances (`1 <= R <= 64` rows, `1 <= C <= 30` columns), finding the numerically lexicographically smallest exact cover (or `-1` if none exists) using only Python 3.13 built-ins and `os`:

1. **C-Speed Parsing & Order-Preserving Row Deduplication**: Parses each row into a 30-bit column mask via `sum(map(bit_get, line.split()))`, immediately returns `"0"` if row 0 covers all `C` columns, and deduplicates identical row masks via `dict.fromkeys` keeping the smallest original row index (collapsing billion-cover degenerate instances in O(R)).
2. **32×32 SWAR Bit-Matrix Transpose**: Builds all `C` 64-bit column bitmasks in 5 closed-form delta-swap stages without inner per-element Python loops, then packs all columns into a single 65-bit-lane SIMD integer (`M`, up to `1950` bits: 64 row bits + 1 guard bit per lane).
3. **Single-Addition 65-Bit SWAR Parallel Detection**: Exploits the identity `(x | 2^64) - 1 == x + (2^64 - 1)` for all `0 <= x < 2^64` so a single arbitrary-precision integer addition `M + lane_sub` checks **all 30 columns simultaneously** in C for dead columns (0 candidates), forced unit columns (1 candidate), and exact global MRV columns (`k = 2, 3, ...` candidates) via O(1) MSB extraction (`bit_length() - 65`).
4. **Witness-Guided Lexicographic Fixing + Monotonic `dead` Set**: Combines node-budgeted speculative prefix tries with an iterative `LOAD_FAST` tuple-freelist DFS feasibility solver and instant outer-loop SWAR unit propagation upon every row lock or permanent ban. Because minimum allowed row indices increase monotonically, failed column masks recorded in `dead` remain valid for the entire instance without clearing.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also respects `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` for local testing):

```bash
python3.13 main.py
```

## License

[MIT](LICENSE)
