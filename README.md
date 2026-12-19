# Lights Out Blitz — minimum-press solver

![Lights Out Blitz](docs/intro.png)

Exact solver for the make.fun brief "Lights Out Blitz: Fastest
Minimum-Press Solver", built locally for reuse. It was not submitted to
the competition (the bounty charges a $1.75 entry fee).

## Format

Input: `T` (1–32 boards), then per board `H W` (each 1–12) and `H`
rows of `W` characters, `1` lit / `0` dark. Pressing a cell toggles it
and its orthogonal neighbours (no wrap). Output: one integer per
board — the fewest presses that turn every light off, `0` for an
already-dark board, `-1` when impossible.

In grading the batch is read from the file in `MAKEFUN_INPUT_DIR`
(default `/input`) and answers written to `MAKEFUN_OUTPUT_DIR`
(default `/output`); with no input file it reads stdin and writes
stdout.

## Algorithm

Light chasing reduced to the boundary. With press rows `x[i]` and
board rows `b[i]` as bitmasks, `x[0]` determines every later row
(`x[1] = b[0] ^ spread(x[0])`,
`x[i+1] = b[i] ^ spread(x[i]) ^ x[i-1]`), and the last row leaves a
`W`-equation GF(2) system `F x[0] = d`. Per board shape (cached across
the batch), Gauss–Jordan elimination on `F` precomputes:

- a linear map from `d` to a particular `x[0]`, with syndrome bits
  whose non-zero value proves the board unsolvable;
- the full press pattern of each basis first row;
- the press-pattern delta of each nullspace vector of `F`.

A board then costs one chase, XORs over the set bits of `d` and of
`x[0]`, and a Gray-code walk over the nullspace (dimension at most 8
for boards up to 12×12, at 9×9) keeping the lightest press pattern —
the exact minimum. `solve_pattern(h, w, rows)` also returns one
optimal press pattern for reuse.

Optimisation pass (2026-12-19): the Gray-code delta sequence is
precomputed lazily on first use instead of deriving the toggled delta
from the step index each iteration; 4-bit chunk tables replace the
set-bit XOR loops once a shape has been used eight times (solvable
uses for the basis table), so one-off shapes in a cold batch never
pay for tables they cannot amortise; `solve_batch` caches repeated
boards (keyed by exact row tokens, only once a first row repeats, so
all-unique batches pay only a set lookup) and answers all-dark boards
without parsing their rows. Dimension/answer lookup tables and
half-token row parsing were measured and rejected (import/build cost
and slicing overhead exceed the per-batch saving).

## Verification

- Public examples (ex1, ex2, ex3-edges, p1-practice) match the
  reference outputs byte for byte; grade-local score 100 (4/4).
- Differential tests (`../lights-out-blitz-notes/difftest.py`):
  21,878 boards, 0 mismatches — exhaustive boards vs brute force on
  small shapes, exhaustive vs an independent full-matrix GF(2)
  reference on medium shapes, and random / press-generated / sparse /
  structured boards of every shape 1×1…12×12 vs that reference,
  including 811 unsolvable boards. Returned press patterns were
  checked to actually turn each board off at the returned weight.
  The batch path is also checked with repeated boards, all-dark
  boards and a first-row collision against per-board answers.

## Speed (local, Python 3.12, CPU, best of reps)

Interleaved A/B against the previous version, same batches:

| batch (32 boards) | before hot | after hot | before cold-shape | after cold-shape |
|---|---:|---:|---:|---:|
| p1-practice (10–12) | 0.28 ms | 0.24 ms | 0.86 ms | 0.86 ms |
| 12×12 random | 0.28 ms | 0.24 ms | 0.37 ms | 0.35 ms |
| 9×9 solvable (nullity 8) | 1.38 ms | 0.83 ms | 1.45 ms | 0.93 ms |
| mixed shapes | 0.18 ms | 0.16 ms | 1.09 ms | 1.12 ms |
| same board ×32 | 0.29 ms | 0.06 ms | 0.37 ms | 0.15 ms |
| all dark 12×12 | 0.09 ms | 0.04 ms | 0.09 ms | 0.04 ms |

Cold-shape = shape cache cleared before the batch (the grading
regime, one batch per process); hot = repeated batches in one
process. Cold mixed-shape batches are ~3% slower (cache/set
overheads, no table amortisation); everything else is faster, the
nullspace-heavy and repeated/dark cases much faster. End-to-end cold
process (file mode, child CPU, heavily loaded machine): practice
~31→~32 ms (larger source compiles slower, offsetting the solve
gain), 9×9 solvable ~31→~30 ms; interpreter start-up dominates
either way, far under the 2-second per-test cap.
