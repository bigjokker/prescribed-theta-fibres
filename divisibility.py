"""Finite checks of Theorem 7. Independent of the lattice constructor.

    python -I -B divisibility.py

All calculations are over the integers, with binary vectors represented
by bit masks. No file input, external modules or long-running jobs.
"""
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations_with_replacement, product
from math import comb, prod
from operator import xor


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def valuation(n):
    check(n > 0, "expected positive count")
    return (n & -n).bit_length() - 1


def general(r, k, b):
    return min(comb(j, 2) + max(0, b-j*k) for j in range(r+1))


def sharp(r, k, h):
    check(1 <= r <= k and 0 <= h <= r*k, "parameters outside the theorem")
    m, s = divmod(r*k - h, k)
    lower = comb(m, 2) + min(s, m)
    if h == r:
        check(lower == comb(r, 2) - max(0, 2*h-k-1), "common endpoint")
    if h < r:
        return comb(r, 2) - max(0, 2*h-k-1)
    return lower


def all_spaces(r):
    """Generate the full list by adjoining generators, then translations."""
    points = range(1 << r)
    linear = {(0,)}
    for _ in range(r):
        new = set()
        for U in linear:
            for x in points:
                if x not in U:
                    new.add(tuple(sorted((*U, *(v ^ x for v in U)))))
        linear.update(new)
    affine = {}
    for U in linear:
        for x in points:
            A = tuple(sorted(v ^ x for v in U))
            affine[A] = U
    check(len(affine) == {1: 3, 2: 11, 3: 51}[r], "affine inventory")
    return affine


def power_set_span(columns):
    seen = {0}
    for x in columns:
        seen |= {v ^ x for v in seen}
    return seen


def finite(r, g):
    """One sorted list per multiset of spaces. Keep all labelled tuples."""
    k = g-1
    affine = all_spaces(r)

    @lru_cache(maxsize=None)
    def spanning(values):
        return len(power_set_span(values)) == 1 << r

    @lru_cache(maxsize=None)
    def final_point(prefix):
        # The first k entries have to span. Their sum is the only possible
        # last entry. Multiplicities here are counts of ordered tuples.
        hist = Counter()
        for row in product(*prefix):
            if spanning(tuple(sorted(set(row)))):
                hist[reduce(xor, row, 0)] += 1
        return hist

    # Mark each nonzero linear functional hit by at least one direction.
    allowed = {A: sum(1 << i for i in range(1, 1 << r)
                      if any((i & y).bit_count() % 2 for y in U))
               for A, U in affine.items()}
    target = (1 << (1 << r)) - 2
    best = {}
    total = valid = nonempty = 0
    for row in combinations_with_replacement(sorted(affine, key=len), g):
        total += 1
        hit = 0
        for A in row:
            hit |= allowed[A]
        if hit != target:
            continue
        valid += 1
        hist = final_point(row[:-1])
        count = sum(hist[x] for x in row[-1])
        if not count:
            continue
        nonempty += 1
        b = sum(len(A).bit_length()-1 for A in row) - r
        h = r*k - b
        v = valuation(count)
        check(count <= (1 << b) and v >= general(r, k, b),
              ("general bound", r, g, row, count))
        best[h] = min(best.get(h, v), v)
    for h in range(r*k+1):
        check(best[h] == sharp(r, k, h), ("minimum", r, g, h))
    final_point.cache_clear()
    spanning.cache_clear()
    return total, valid, nonempty


def attaining(r, k, h):
    """Literal affine spaces in the two constructions, last space full."""
    V = list(range(1 << r))
    if r == k == h == 1:
        return [(1,), V]
    return [tuple(x for x in V if x & (1 << (j if 2*h > k+1 else 0)) == 0)
            for j in range(h)] + [V]*(k+1-h)


def direct(r, k, h):
    spaces = attaining(r, k, h)
    count = 0
    for row in product(*spaces):
        if reduce(xor, row, 0) == 0 and len(power_set_span(row)) == 1 << r:
            count += 1
    return count


def formula(r, k, h):
    """Group equation choices by their ranks in the two constructions."""
    def signed(t):
        return (-1)**t * prod(2**(k-j)-1 for j in range(t, r))

    if k == h == 1:
        s = signed(0) - signed(1)
    elif 2*h <= k+1:
        s = signed(0) + (2**h-1)*signed(1)
    else:
        s = sum(comb(h, t)*signed(t) for t in range(h+1))
    n, remainder = divmod(s * 2**comb(r, 2), 2**h)
    check(remainder == 0 and n > 0, ("nonintegral or empty", r, k, h))
    return n


def patterns(r, m, k):
    """The r cyclic intervals, with repetitions to reach k spaces."""
    rows = []
    for i in range(k):
        basis = [1 << ((i+j) % r) for j in range(m)]
        rows.append(frozenset(power_set_span(basis)))
    return rows


@lru_cache(maxsize=None)
def weights(r):
    """Möbius weights indexed by the subspaces U = D^perp in V."""
    spaces = {frozenset((0,))}
    for dim in range(r):
        new = set()
        for U in spaces:
            if len(U) == 1 << dim:
                for x in range(1 << r):
                    if x not in U:
                        new.add(U.union(x ^ v for v in U))
        spaces.update(new)
    table = []
    for U in spaces:
        j = r - (len(U).bit_length()-1)
        table.append((U, (-1)**j * 2**comb(j, 2)))
    return table


def mobius_count(rows, r):
    return sum(weight*prod(len(U & A) for A in rows) for U, weight in weights(r))


def by_spans(rows, r):
    """Count independently, maintaining the actual span after each choice."""
    spans = {frozenset((0,)): 1}
    for A in rows:
        onward = Counter()
        for U, n in spans.items():
            for x in A:
                W = U if x in U else U.union(v ^ x for v in U)
                onward[W] += n
        spans = onward
    return spans.get(frozenset(range(1 << r)), 0)


def construct(r, k, h):
    """Proof of attainment when h >= r. Last space full and omitted."""
    m, s = divmod(r*k-h, k)
    goal = sharp(r, k, h)
    if s >= m:
        rows = patterns(r, m+1, k)
        for i in range(k-s):
            old = rows[i]
            for parity in (0, 1):
                rows[i] = frozenset(x for x in old if x >> (i % r) & 1 == parity)
                n = mobius_count(rows, r)
                if n and valuation(n) == goal:
                    break
            else:
                raise ArithmeticError(("slice", r, k, h, i))
    elif r-m == 1:
        V = frozenset(range(1 << r))
        rows = [frozenset(x for x in V if x >> (i % r) & 1 == 0) for i in range(h)]
        rows.extend([V]*s)
    else:
        rows = patterns(r, m, k)
        for i in range(s):
            A = rows[i]
            x = 1 << ((i+m) % r)
            y = 1 << ((i+m+1) % r)
            for v in (x, y, x ^ y):
                rows[i] = A.union(a ^ v for a in A)
                n = mobius_count(rows, r)
                if n and valuation(n) == comb(m, 2)+i+1:
                    break
            else:
                raise ArithmeticError(("enlargement", r, k, h, i))
    return rows


def verify_extended():
    tested = []
    for r in range(1, 6):
        for k in range(r, r+3):
            for h in range(r, r*k+1):
                rows = construct(r, k, h)
                check(len(rows) == k and prod(map(len, rows)) == 1 << (r*k-h),
                      ("size", r, k, h))
                for A in rows:
                    a = min(A)
                    check(power_set_span(x ^ a for x in A) == {x ^ a for x in A},
                          ("affine", r, k, h))
                n = mobius_count(rows, r)
                check(n == by_spans(rows, r) and valuation(n) == sharp(r, k, h),
                      ("direct span", r, k, h))
                tested.append((r, k, h, n))
    return tested


def main():
    panels = [(r, g) for r, end in [(1, 8), (2, 5), (3, 4)]
              for g in range(r+1, end+1)]
    checks = [finite(r, g) for r, g in panels]
    totals = tuple(map(sum, zip(*checks)))
    check(totals == (320702, 247500, 170443), ("inventory", totals))
    print("Multisets, admissible, nonempty", *totals)
    for r, g in panels:
        for h in range(r+1):
            check(direct(r, g-1, h) == formula(r, g-1, h),
                  ("construction", r, g, h))
    values = [direct(3, 3, h) for h in range(4)]
    check(values == [168, 72, 24, 14], "example table")
    print("Attaining sizes for k = r = 3", *values)
    ncheck = 0
    for r in range(1, 41):
        for k in range(r, 2*r+4):
            for h in range(r+1):
                n = formula(r, k, h)
                v = valuation(n)
                check(v == sharp(r, k, h) and v >= general(r, k, k*r-h),
                      ("formula", r, k, h))
                ncheck += 1
    print("Character formula checks", ncheck)
    print("Extended constructions", len(verify_extended()))
    example = [mobius_count(construct(4, 4, h), 4) for h in (8, 7)]
    check(example == [30, 76], "cyclic example")
    direct4 = Counter()
    for a, b, c, d, e, f, u, v, x in product((0, 1), repeat=9):
        rows = [a+2*b+12*x, 2*c+4*d, 4*e+8*f, u+8*v]
        full = len(power_set_span(rows)) == 16
        check(full == ((a*c*e*v+b*d*f*u+x*c*u*(e+f)) % 2), "determinant")
        direct4[x] += full
    check(direct4 == {0: 30, 1: 46}, "split choices")
    print("Cyclic example, fixed zero, fixed one, total", 30, 46, 76)
    print("PASS")


if __name__ == "__main__":
    main()
