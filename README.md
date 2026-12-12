# Exact Cover Blitz — SWAR SIMD Solver

[![make.fun Competition](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Rank](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/rank.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)
[![Entry Reward](https://make.fun/badge/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b/Past-Tang/algo-exact-cover-blitz/reward.svg)](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b)

Pure Python 3.13 standard-library solver for the [Exact Cover Blitz: Fastest 64-Board Solver Wins](https://make.fun/c/u-bryanphan-exact-cover-blitz-fastest-64-board-solver-8304666b) competition on [make.fun](https://make.fun).

## Algorithm Overview

Solves batches of up to 64 exact-cover instances (`1 <= R <= 64` rows, `1 <= C <= 30` columns), finding the numerically lexicographically smallest exact cover (or `-1` if none exists) using only Python 3.13 built-ins and `os`:

1. **Single-Pass Bitwise-OR 65-Bit Parsing & Direct Dict Dedup**: Parses each row in one pass into a 65-bit-lane top-bit mask (`1 << (65 * c + 64)`) via bitwise OR while simultaneously deduplicating identical rows in a single insertion-ordered `dict` (`dedup[mask] = toks`), returning `"0"` in O(1) when row 0 covers all `C` columns and collapsing billion-cover degenerate instances in O(R).
2. **Zero-Copy Shift-OR Packing & Column-Map Conflict Masks**: Packs all deduplicated rows directly into the 65-bit-lane SIMD matrix `M` (`cp = (cp << 1) | m` over `reversed(row_top)`, then `>> 65`, with zero cross-lane carry for `R <= 64`), extracts 64-bit column bitmasks into `_col_map`, and computes each touched row's 64-bit conflict mask lazily via direct 64-bit OR over its `~3–5` column tokens (eliminating per-row 1,950-bit 5-step shift-OR folds) before broadcasting by `* _l_one`.
3. **Top-Level PEP-659 Global SWAR Search & Closed-Form Lane Mask**: Computes `_l_one` in closed form (`((1 << 65 * C) - 1) // 0x1FFFFFFFFFFFFFFFF`, zero module-startup loop), hosts `_find` and `_ensure` as top-level functions (zero per-board closure allocation or `LOAD_DEREF` indirection, leveraging CPython 3.13 PEP-659 `LOAD_GLOBAL_MODULE` and `LOAD_CONST` 64-bit masks), and uses single-addition `M + _l_sub` SWAR checks to detect dead, unit, and MRV columns across all `C <= 30` columns simultaneously in C.
4. **Unified Witness-Guided Lex-First Search + Exact-Size Raw FD I/O**: Combines outer unit propagation, speculative smallest-row probing, witness lock-in, a negative-return unique-completion shortcut, and a delayed monotonic `dead` cache (`bt > 40`). Uses exact-size `os.open` / `os.fstat` / `os.read` / `os.write` / `os.close` (avoiding `_io` buffered wrappers and oversized `mmap` allocations) followed by `os._exit(0)`.

## Usage

Reads `/input/<id>.in` and writes `/output/<id>.out` (also respects `MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` for local testing):

```bash
python3.13 main.py
```

## License

[MIT](LICENSE)
