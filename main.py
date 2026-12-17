#!/usr/bin/env python3
"""Futoshiki Blitz: fastest inequality-grid solver.

Reads a batch of Futoshiki puzzles from /input/<id>.in (the only file in
/input) and writes the solved grids to /output/<id>.out. When run by hand
with no /input file, reads the batch from stdin and prints the grids.

Method: constraint propagation over bitmask domains (one bit per value),
driven by a work queue - a singleton leaves its row and column, and each
inequality trims the bounds of its two cells - then depth-first search
branching on the cell with the fewest values left (MRV). Row-permutation
caching tightens domains at the root: for a row with few empty cells, the
valid row permutations for its givens and horizontal inequalities are
enumerated once per pattern and cached, and each cell keeps only the values
that appear in some valid permutation.
"""

import itertools
import os
import sys

# Cache of valid row permutations, keyed by
# (N, givens tuple of the row, horizontal inequalities of the row).
# Only rows with few empty cells are cached, so lists stay small.
_ROWPERM_CACHE = {}


def _row_union_masks(N, givens_row, horiz):
    """Per-cell value masks from the valid permutations of one row.

    Returns None when the row has too many empty cells to enumerate.
    """
    free = [c for c in range(N) if givens_row[c] == 0]
    if len(free) > 5:
        return None
    key = (N, tuple(givens_row), tuple(horiz))
    hit = _ROWPERM_CACHE.get(key)
    if hit is not None:
        return hit
    used = {v for v in givens_row if v}
    free_vals = [v for v in range(1, N + 1) if v not in used]
    masks = [0] * N
    for c in range(N):
        if givens_row[c]:
            masks[c] = 1 << (givens_row[c] - 1)
    count = 0
    for perm in itertools.permutations(free_vals):
        ok = True
        for (a, b) in horiz:
            va = perm[free.index(a)] if givens_row[a] == 0 else givens_row[a]
            vb = perm[free.index(b)] if givens_row[b] == 0 else givens_row[b]
            if not va < vb:
                ok = False
                break
        if not ok:
            continue
        count += 1
        for pos, c in enumerate(free):
            masks[c] |= 1 << (perm[pos] - 1)
    result = tuple(masks) if count else False
    _ROWPERM_CACHE[key] = result
    return result


def solve_puzzle(N, givens, ineqs):
    """Solve one puzzle; givens is a flat list of N*N ints, ineqs a list of
    (r1, c1, r2, c2) meaning grid[r1][c1] < grid[r2][c2]. Returns the flat
    solved grid, or None when unsolvable."""
    n2 = N * N
    full = (1 << N) - 1
    dom = [full] * n2
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)

    # Peers: same row or same column.
    peers = []
    for r in range(N):
        for c in range(N):
            ps = []
            for cc in range(N):
                if cc != c:
                    ps.append(r * N + cc)
            for rr in range(N):
                if rr != r:
                    ps.append(rr * N + c)
            peers.append(ps)

    # Inequality adjacency: (other cell, True when this cell < other).
    ineq_adj = [[] for _ in range(n2)]
    horiz = [[] for _ in range(N)]
    for (r1, c1, r2, c2) in ineqs:
        a = r1 * N + c1
        b = r2 * N + c2
        ineq_adj[a].append((b, True))
        ineq_adj[b].append((a, False))
        if r1 == r2:
            horiz[r1].append((c1, c2))

    # Row-permutation tightening at the root (bounded, cached).
    # masks is None when the row has too many empty cells to enumerate
    # (skip: propagation covers it), False when the row has no valid
    # permutation at all (the puzzle is unsolvable).
    for r in range(N):
        row = givens[r * N:(r + 1) * N]
        masks = _row_union_masks(N, row, horiz[r])
        if masks is False:
            return None
        if masks is None:
            continue
        for c in range(N):
            dom[r * N + c] &= masks[c]
            if dom[r * N + c] == 0:
                return None

    def propagate(dom, queue):
        while queue:
            i = queue.pop()
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:
                bit = d
                for p in peers[i]:
                    if dom[p] & bit:
                        dom[p] &= ~bit
                        if dom[p] == 0:
                            return False
                        queue.append(p)
            for (j, lo) in ineq_adj[i]:
                dj = dom[j]
                if lo:
                    # cell i < cell j: j must exceed i's smallest value,
                    # i must stay below j's largest value.
                    mn = (d & -d).bit_length()
                    keep = full ^ ((1 << mn) - 1)
                    nj = dj & keep
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        queue.append(j)
                    mx = dom[j].bit_length()
                    keepi = (1 << (mx - 1)) - 1
                    ni = d & keepi
                    if ni != d:
                        if ni == 0:
                            return False
                        dom[i] = ni
                        queue.append(i)
                else:
                    # cell j < cell i: mirror the trims (j stays below
                    # i's largest value, i stays above j's smallest).
                    mx = d.bit_length()
                    keep = (1 << (mx - 1)) - 1
                    nj = dj & keep
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        queue.append(j)
                    mn = (dom[j] & -dom[j]).bit_length()
                    keepi = full ^ ((1 << mn) - 1)
                    ni = d & keepi
                    if ni != d:
                        if ni == 0:
                            return False
                        dom[i] = ni
                        queue.append(i)
        return True

    if not propagate(dom, list(range(n2))):
        return None

    def search(dom):
        best = -1
        bestcount = 99
        for i in range(n2):
            cnt = dom[i].bit_count()
            if cnt == 0:
                return None
            if 1 < cnt < bestcount:
                bestcount = cnt
                best = i
        if best == -1:
            return dom
        m = dom[best]
        while m:
            bit = m & -m
            m ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best]):
                r = search(nd)
                if r is not None:
                    return r
        return None

    solved = search(dom)
    if solved is None:
        return None
    return [d.bit_length() for d in solved]


def solve_batch(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    pos = 1
    out_lines = []
    for _ in range(t):
        N, K = nums[pos], nums[pos + 1]
        pos += 2
        givens = nums[pos:pos + N * N]
        pos += N * N
        ineqs = []
        for _ in range(K):
            ineqs.append(tuple(nums[pos:pos + 4]))
            pos += 4
        solved = solve_puzzle(N, givens, ineqs)
        if solved is None:
            raise ValueError("no solution for a puzzle")
        for r in range(N):
            out_lines.append(" ".join(str(solved[r * N + c]) for c in range(N)))
    return "\n".join(out_lines) + "\n"


def main():
    in_path = None
    out_path = None
    try:
        names = sorted(os.listdir("/input"))
        if names:
            in_path = os.path.join("/input", names[0])
            base = names[0]
            if base.endswith(".in"):
                base = base[:-3] + ".out"
            else:
                base = base + ".out"
            out_path = os.path.join("/output", base)
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read().decode()
        result = solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open(out_path, "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read().decode()
        sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
