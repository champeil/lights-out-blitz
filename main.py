"""Exact minimum-press Lights Out solver (local reuse build).

Built to the make.fun "Lights Out Blitz" brief; not submitted.
Input: T, then per board "H W" and H rows of W '1'/'0' characters
(1 <= T <= 32, 1 <= H, W <= 12), from a file in MAKEFUN_INPUT_DIR
(default /input) or stdin.  Output: one integer per board -- the
fewest presses turning every light off (a press toggles the cell and
its orthogonal neighbours, no wrap), or -1 when impossible.

Method: light chasing reduced to the boundary.  The first press row
x[0] determines every later row; the last row leaves a w-equation
GF(2) system F x[0] = d.  Per shape (cached) Gauss-Jordan on F gives
a map from d to a particular x[0] plus syndrome bits (nonzero =
unsolvable), each basis first row's press pattern, and each nullspace
vector's pattern delta.  A board then costs one chase, XORs over the
set bits of d and x[0] (4-bit chunk tables once a shape is used 8+
times), and a Gray-code walk over the nullspace (dimension <= 8 up
to 12x12; sequence built lazily) keeping the lightest pattern.
solve_batch also caches repeated boards and shortcuts all-dark ones.
"""

import os
import sys

# Shape list: [sol_basis, basis_patterns, deltas, gray, mask,
# sol_chunks, basis_chunks, uses, solvable_uses].  sol_basis[p] is
# bit p of d's contribution to (x0 | syndrome << w); basis_patterns[j] is the press
# pattern for x0 = 1 << j, b = 0; deltas are nullspace pattern toggles;
# gray and the chunk tables are built lazily (None until then).
_SHAPES = {}

_ZERO_ROWS = (b"", b"0", b"00", b"000", b"0000", b"00000", b"000000",
              b"0000000", b"00000000", b"000000000", b"0000000000",
              b"00000000000", b"000000000000")


def _shape_key(h, w):
    return (h << 4) | w if h <= 15 and w <= 15 else (h, w)


def _shape(h, w):
    """Precompute the boundary factorisation for an h x w board."""
    mask = (1 << w) - 1
    basis_patterns = []
    cols = []  # cols[j] = F(e_j), the last-row residual
    append_pattern = basis_patterns.append
    append_col = cols.append
    if h == 1:
        for j in range(w):
            x0 = 1 << j
            append_pattern(x0)
            append_col((x0 ^ (x0 << 1) ^ (x0 >> 1)) & mask)
    else:
        for j in range(w):
            x0 = 1 << j
            x_prev = x0
            x_cur = (x0 ^ (x0 << 1) ^ (x0 >> 1)) & mask
            pattern = x0 | (x_cur << w)
            for shift in range(2 * w, h * w, w):
                x_next = ((x_cur ^ (x_cur << 1) ^ (x_cur >> 1)) & mask) \
                    ^ x_prev
                pattern |= x_next << shift
                x_prev, x_cur = x_cur, x_next
            append_pattern(pattern)
            append_col(((x_cur ^ (x_cur << 1) ^ (x_cur >> 1)) & mask)
                       ^ x_prev)

    # Packed F x0 = d rows: x0 coefficients low, d transform above.
    rows = []
    for i in range(w):
        coeff = 0
        bit = 1 << i
        for j in range(w):
            if cols[j] & bit:
                coeff |= 1 << j
        rows.append(coeff | (bit << w))

    where = [-1] * w  # pivot row of each variable, -1 if free
    r = 0
    for col in range(w):
        bit = 1 << col
        piv = -1
        for i in range(r, w):
            if rows[i] & bit:
                piv = i
                break
        if piv < 0:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        prow = rows[r]
        for i in range(r):
            if rows[i] & bit:
                rows[i] ^= prow
        for i in range(r + 1, w):
            if rows[i] & bit:
                rows[i] ^= prow
        where[col] = r
        r += 1

    inv_where = [-1] * w  # pivot variable of each row, -1 if none
    for col, row in enumerate(where):
        if row >= 0:
            inv_where[row] = col

    sol_basis = [0] * w
    syndrome = 0
    for i in range(w):
        row = rows[i]
        if row & mask:
            out_bit = 1 << inv_where[i]
        else:
            out_bit = 1 << (w + syndrome)
            syndrome += 1
        trans = row >> w
        while trans:
            lsb = trans & -trans
            sol_basis[lsb.bit_length() - 1] |= out_bit
            trans ^= lsb

    deltas = []
    for f in range(w):
        if where[f] >= 0:
            continue
        # Nullspace vector for free variable f, from the RREF rows.
        vec = 1 << f
        bit = 1 << f
        for col in range(w):
            row = where[col]
            if row >= 0 and rows[row] & bit:
                vec |= 1 << col
        delta = 0
        while vec:
            lsb = vec & -vec
            delta ^= basis_patterns[lsb.bit_length() - 1]
            vec ^= lsb
        deltas.append(delta)

    shape = [tuple(sol_basis), tuple(basis_patterns), tuple(deltas),
             None, mask, None, None, 0, 0]
    _SHAPES[_shape_key(h, w)] = shape
    return shape


def _chunk_tables(basis, w):
    """Three 16-entry tables; reduction over v (w <= 12) is
    t[0][v & 15] ^ t[1][(v >> 4) & 15] ^ t[2][v >> 8]."""
    padded = basis + (0,) * (12 - w) if w < 12 else basis
    tables = []
    for start in (0, 4, 8):
        table = [0, padded[start]]
        table += [x ^ padded[start + 1] for x in table]
        table += [x ^ padded[start + 2] for x in table]
        table += [x ^ padded[start + 3] for x in table]
        tables.append(tuple(table))
    return tuple(tables)


def _core(shape, h, w, board_rows):
    """(minimum presses, one optimal pattern); (-1, 0) if unsolvable.
    board_rows are h row masks, bit j = column j from the right."""
    if not any(board_rows):
        return 0, 0
    sol_basis, basis_patterns, deltas, gray, mask, \
        sol_chunks, basis_chunks, uses, solvable_uses = shape
    if sol_chunks is None:
        uses += 1
        shape[7] = uses
        if uses >= 8:
            if w <= 12:
                sol_chunks = _chunk_tables(sol_basis, w)
                shape[5] = sol_chunks
            else:
                shape[5] = False

    # Chase with x0 = 0, leaving residual d for F x0 to cancel.
    if h == 1:
        c_pattern = 0
        d = board_rows[0]
    else:
        c_prev = 0
        c_cur = board_rows[0]
        c_pattern = c_cur << w
        shift = 2 * w
        for i in range(1, h - 1):
            c_next = board_rows[i] ^ (
                (c_cur ^ (c_cur << 1) ^ (c_cur >> 1)) & mask
            ) ^ c_prev
            c_pattern |= c_next << shift
            shift += w
            c_prev, c_cur = c_cur, c_next
        d = board_rows[h - 1] ^ (
            (c_cur ^ (c_cur << 1) ^ (c_cur >> 1)) & mask
        ) ^ c_prev

    if sol_chunks:
        acc = sol_chunks[0][d & 15] ^ sol_chunks[1][(d >> 4) & 15] \
            ^ sol_chunks[2][d >> 8]
    else:
        # Particular first row (plus syndrome) from the set bits of d.
        acc = 0
        while d:
            lsb = d & -d
            acc ^= sol_basis[lsb.bit_length() - 1]
            d ^= lsb
    if acc >> w:
        return -1, 0
    x0 = acc & mask
    if basis_chunks is None and w <= 12:
        solvable_uses += 1
        shape[8] = solvable_uses
        if solvable_uses >= 8:
            basis_chunks = _chunk_tables(basis_patterns, w)
            shape[6] = basis_chunks
    if basis_chunks:
        pattern = c_pattern ^ basis_chunks[0][x0 & 15] \
            ^ basis_chunks[1][(x0 >> 4) & 15] ^ basis_chunks[2][x0 >> 8]
    else:
        pattern = c_pattern
        while x0:
            lsb = x0 & -x0
            pattern ^= basis_patterns[lsb.bit_length() - 1]
            x0 ^= lsb

    # Lightest pattern in the affine space: Gray-code walk over the
    # nullspace deltas (sequence built on first use, then cached).
    best = pattern.bit_count()
    best_pattern = pattern
    if deltas:
        if gray is None:
            gray = []
            for delta in deltas:
                gray = gray + [delta] + gray
            shape[3] = gray
        cur = pattern
        for delta in gray:
            cur ^= delta
            weight = cur.bit_count()
            if weight < best:
                best = weight
                best_pattern = cur
    return best, best_pattern


def solve_pattern(h, w, board_rows):
    """Solve one board: (minimum presses, one optimal pattern with
    bit i*w + j = press row i, column j), or (-1, 0) if unsolvable."""
    shape = _SHAPES.get(_shape_key(h, w))
    if shape is None:
        shape = _shape(h, w)
    return _core(shape, h, w, board_rows)


def solve_board(h, w, board_rows):
    """Minimum presses for one board, or -1 if unsolvable."""
    return solve_pattern(h, w, board_rows)[0]


def solve_batch(data):
    """Solve a whole batch; data is bytes, returns bytes."""
    tokens = data.split()
    if not tokens:
        return b""
    answers = []
    append = answers.append
    pos = 1
    seen_first_rows = set()
    board_cache = {}
    shapes_get = _SHAPES.get
    for _ in range(int(tokens[0])):
        h = int(tokens[pos])
        w = int(tokens[pos + 1])
        pos += 2
        first = tokens[pos]
        if w <= 12 and first == _ZERO_ROWS[w] \
                and tokens[pos:pos + h].count(first) == h:
            pos += h
            append("0")
            continue
        key = None
        ans = None
        if first in seen_first_rows:
            # Repeated first row: may be a repeated board, cache it.
            key = (h, w, tuple(tokens[pos:pos + h]))
            pos += h
            ans = board_cache.get(key)
            row_tokens = key[2]
        else:
            seen_first_rows.add(first)
            row_tokens = tokens[pos:pos + h]
            pos += h
        if ans is None:
            rows = [int(tok, 2) for tok in row_tokens]
            shape = shapes_get(_shape_key(h, w))
            if shape is None:
                shape = _shape(h, w)
            ans = _core(shape, h, w, rows)[0]
            if key is not None:
                board_cache[key] = ans
        append(str(ans))
    return ("\n".join(answers) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [n for n in sorted(os.listdir(in_dir))
                 if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            with open(os.path.join(out_dir, name[:-3] + ".out"),
                      "wb") as fh:
                fh.write(solve_batch(data))
    else:
        sys.stdout.buffer.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
