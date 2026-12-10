# Exact Cover Blitz — SWAR SIMD Solver

[![make.fun Competition](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Rank](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/rank.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Reward](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/reward.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)

Pure Python 3.13 standard-library solver for the [Exact Cover Blitz: Fastest 64-Board Solver Wins](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b) competition on [make.fun](https://make.fun).

## Algorithm Overview

Solves batches of up to 64 exact-cover instances (`1 <= R <= 64` rows, `1 <= C <= 30` columns), finding the numerically lexicographically smallest exact cover (or `-1` if none exists) using only Python 3.13 built-ins and `os`:

1. **Direct 65-Bit Lane Parsing & Lazy Index Recovery**: Parses each row directly into a 65-bit-lane top-bit mask (`1 << (65 * c + 64)`) via `sum(map(bit_get, line.split()))`, returns `"0"` in O(1) when row 0 covers all `C` columns, deduplicates identical rows via 1-based `[0, *dict.fromkeys(raw_top)]` (collapsing billion-cover degenerate instances in O(R)), and resolves original indices lazily only for winning cover rows.
2. **Zero-Copy Shift-OR Packing & 5-Step SWAR Conflict Folding**: Packs all deduplicated rows directly into the 65-bit-lane SIMD matrix `M` (`col_pack = (col_pack << 1) | m` over `reversed(row_top)`, then `>>= 65`, with zero cross-lane carry for `R <= 64`) and computes each row's 64-bit conflict mask lazily in 5 parallel SWAR fold shifts (`>> 1040, 520, 260, 130, 65`) with 1-based `bit_length()` indexing.
3. **Single-Addition 65-Bit SWAR Parallel Detection**: Exploits `(x | 2^64) - 1 == x + (2^64 - 1)` for all `0 <= x < 2^64` so a single arbitrary-precision addition `M + l_sub` checks **all `C <= 30` columns simultaneously** in C for dead columns (0 candidates), forced unit columns (1 candidate), and exact global MRV columns (`k = 2, 3, ...` candidates) via O(1) MSB extraction (`bit_length() - 65`).
4. **Unified Witness-Guided Lex-First Search + Delayed `dead` Cache**: Merges outer unit propagation and witness row lock-in into one flat loop, uses a negative-return shortcut when root unit propagation uniquely completes the remaining board, activates the monotonic `dead`-state cache after 40 backtracks (zero hashing overhead on standard boards while protecting hard/adversarial tilings), and exits cleanly via `os._exit(0)` after closing the output file.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also respects `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` for local testing):

```bash
python3.13 main.py
```

## License

[MIT](LICENSE)
