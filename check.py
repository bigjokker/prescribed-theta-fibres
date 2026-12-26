"""Optional independent checks of the examples. Python 3.10+, standard library."""
from collections import Counter
from itertools import product
import json
from math import isqrt, prod
from pathlib import Path
import sys


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


# First solve the nine-dimensional example from its congruences alone.
# Write (p,q), (a,b), (x,y) for the pairs, c,d,e for the final block.
def in_k(z):
    p, q, a, b, x, y, c, d, e = z
    if (q-p) % 2 or (b-a) % 2 or (y-x) % 2 or (d-c) % 2 or (e-c) % 2:
        return False
    return not ((d-c - 2*p - (q-p) - (b-a) - (y-x)) % 4
                or (e-c - 2*a - (b-a) - (y-x)) % 4)


def added(u, v):
    return tuple((a + b) % 8 for a, b in zip(u, v))


def acted(signs, v):
    return tuple((s * x) % 8 for s, x in zip(signs, v))


def five():
    k4 = [z for z in product(range(4), repeat=9) if in_k(z)]
    even = {tuple(2*t for t in z) for z in k4}
    check(len(even) == 2048, "size of E mod 8")
    group = [s for s in product((1, -1), repeat=9)
             if all(acted(s, z) in even for z in even)]
    check(len(group) == 16, "signs preserving E")

    # Every all-odd residue a satisfying 2a in E gives an index-two extension.
    todo = {a for a in product((1, 3, 5, 7), repeat=9) if in_k(a)}
    check(len(todo) == 65536, "eligible odd residues")
    classes = {}
    n_cosets = 0
    while todo:
        a = next(iter(todo))
        coset = {added(a, e) for e in even}
        check(coset <= todo, "odd cosets partition the candidates")
        todo.difference_update(coset)
        n_cosets += 1
        # Folding by independent signs leaves 2^9 possible odd profiles.
        hist = Counter(tuple(min(t, 8-t) for t in z) for z in coset)
        if len(hist) == 512 and set(hist.values()) == {4}:
            orbit = [acted(s, a) for s in group]
            check(sum(v in coset for v in orbit) == 4, "sign stabilizer")
            if a not in classes:
                label = len(classes)
                for v in orbit:
                    for e in even:
                        classes[added(v, e)] = label
    check(n_cosets == 32, "number of odd cosets")
    check(len(classes) == 20 * len(even), "number of matching cosets")
    check(len(set(classes.values())) == 5, "five sign classes")
    print("N=5 from residues   32 odd cosets, 20 matches, 5 classes of 4")
    return even, classes


def det_abs(A):
    """Integer row elimination by Euclidean division."""
    a = [list(row) for row in A]
    for i in range(len(a)):
        for j in range(i+1, len(a)):
            while a[j][i]:
                t = a[i][i] // a[j][i]
                a[i] = [x-t*y for x, y in zip(a[i], a[j])]
                a[i], a[j] = a[j], a[i]
    return abs(prod(row[j] for j, row in enumerate(a)))


def exact_list(v, n):
    return type(v) is list and len(v) == n and all(type(a) is int for a in v)


def expected_weights(n):
    # Equation (2), expanded in base 161. The common offset is n times 161^n.
    return [n * 161**n + 161**i for i in range(n)]


def check_matrix(member, n, index):
    label = "member " + str(index) + " "
    w = expected_weights(n)
    check(exact_list(member["weights"], n) and member["weights"] == w,
          label + "weights must satisfy equation (2)")
    b = member["basis_columns"]
    g = member["gram"]
    for table in [b, g]:
        check(type(table) is list and len(table) == n and
              all(exact_list(row, n) for row in table), label + "matrix shape or type")
    check(exact_list(member["lift"], n) and b[0] == member["lift"]
          and all(a % 2 for a in b[0]), label + "expected an all-odd first column")
    check(all(a % 2 == 0 for col in b[1:] for a in col),
          label + "remaining columns should be even")
    check(g == [[sum(w[j]*r[j]*s[j] for j in range(n)) for s in b] for r in b],
          label + "Gram matrix disagrees with the columns and weights")
    check(all(g[i][i] % 2 == 0 for i in range(n)), label + "evenness")
    return b


def five_matrices(ex, even, classes):
    seen = set()
    bank = Path(__file__).resolve().parent / "examples" / "five.json"
    records = json.loads(bank.read_bytes())
    check(type(records) is list and len(records) == 5, "bank length")
    w = expected_weights(9)
    for i, record in enumerate(records):
        b = check_matrix(record, 9, i)
        a = tuple(b[0])
        check(a in classes, "the lift does not occur in the five reconstructed classes")
        seen.add(classes[a])
        check(all(tuple(t % 8 for t in z) in even for z in b[1:]),
              "basis containment in the intended lattice")
        check(det_abs(b) == 8**9 // (2*len(even)), "index in the integer lattice")
        check(det_abs(record["gram"]) == (2**15)**2 * prod(w), "Gram determinant")
        produced = ex.make("compact", 5, i)
        check_matrix(produced, 9, i)
        check(json.dumps(record, sort_keys=True) == json.dumps(produced, sort_keys=True),
              "archived and generated examples differ at member " + str(i))
    check(len(seen) == 5, "member selection")
    print("N=5 from matrices   all five bases, even Grams and determinants agree")


def paper_blocks(n, rigid):
    """Return rank and ordered pairs of choices from Sections 4.1 and 4.2."""
    m, s = n, 0
    while m % 2 == 0:
        m //= 2
        s += 1
    if m == 1 and not rigid:
        return 1, [(0, 1)]*s + [(1,)]
    eps = [int(t) for t in format(m-1, "0" + str(m.bit_length()) + "b")[::-1]]
    k = len(eps)
    eps.append(0)
    rows = []
    if rigid:
        r = k
        for j in range(k):
            rhs = (1 << (j+1) if j+1 < k else 0) + (eps[j]+eps[j+1]) % 2
            rows.append((rhs ^ (1 << j), rhs))
    else:
        F = [i for i in range(k) if eps[i] == 0]
        r = len(F)
        for j in range(k):
            cols = [sum(int((i == j) != (bit and i <= j)) << h
                        for h, i in enumerate(F)) for bit in (False, True)]
            rows.append(tuple(cols))
    rows.extend((1 << i, (1 << i) + 1) for i in range(r, r+s))
    return r+s, rows


def check_blocks(n, rigid, design):
    r, rows = paper_blocks(n, rigid)
    check(r == design.rank and len(rows) == len(design.blocks),
          "wrong rank or block count in the binary recipe")
    for (a, dirs), expected in zip(design.blocks, rows):
        actual = (a,) if not dirs else (a, a ^ dirs[0])
        check(len(dirs) == len(expected)-1 and actual == expected,
              "affine line disagrees with Section 4")
    expected_dimension = 1 + r + sum(len(row) for row in rows)
    check(design.dimension == expected_dimension and
          design.aut_order == (1 << (1 + len(rows) - r)), "binary parameters")


def spans(entries, r):
    # A rank test by annihilators, without column operations.
    return all(any((a & x).bit_count() % 2 for x in entries) for a in range(1, 1 << r))


def choices(space):
    a, dirs = space
    S = {a}
    for b in dirs:
        T = {x ^ b for x in S}
        check(S.isdisjoint(T), "block directions must be independent")
        S.update(T)
    return sorted(S)


def complete(ex, design, expected, select):
    k = design.rank
    rows = [choices(block) for block in design.blocks]
    check(all(0 <= c < 1 << k for row in rows for c in row), "ambient binary space")
    good = {xs for xs in product(*rows) if spans(xs, k)}
    check(len(good) == expected == design.count, "count by direct enumeration")
    for i in range(expected):
        y = ex.full_tuple(design, select(i))
        t = 0
        for a in y:
            t ^= a
        check(t == 0, "zero sum")
        choice = tuple(y[:-1])
        check(choice in good, "duplicated, nonspanning or unknown tuple")
        good.remove(choice)
    check(not good, "missing tuple")


def digits_and_frames(ex):
    for n in range(1, 128):
        k = n.bit_length()
        for rigid in (False, True):
            d = ex.prescribed(n, rigid)
            check_blocks(n, rigid, d)
            if rigid:
                check(d.dimension == 3*k + 1 and d.aut_order == 2, "rigid size")
            else:
                check(d.dimension <= 3*k, "compact size")
            complete(ex, d, n, lambda i: ex.coefficients(n, i, d, rigid))
        padded = ex.prescribed(n, False, 3*k+1)
        check(padded.dimension == 3*k+1, "padding")
        for j in {0, n-1}:
            a = ex.make("compact", n, j, 3*k+1)
            check_matrix(a, padded.dimension, j)
            power = 2*a["dimension"] - len(padded.blocks) + padded.rank - 2
            check(det_abs(a["basis_columns"]) == 1 << power, "padded index")
    print("Binary recipes       both designs for N=1..127, including every member")
    for n in range(3, 21):
        r = isqrt(n-1)
        h = (r+1)**2 - n
        forced = int(h > 0) + int(h > r)
        expected = (1 << (r*forced-h)) * prod((1 << r)-(1 << j)
                                               for j in range(forced, r))
        design = ex.large(n)
        check_matrix(ex.make('large', n, expected-1), n, expected-1)
        check(design.dimension == n and design.aut_order == 2, "large design")
        complete(ex, design, expected, lambda i: ex.large_coefficients(design, i))
    print("Large families       all tuples in dimensions 3..20")


def two_squares():
    for a in range(5):
        for step in (0, 8):
            v = 2 * (a*a + step*step)
            answers = [(i, j) for i in range(isqrt(v)+1)
                       for j in range(i, isqrt(v)+1) if i*i + j*j == v]
            if step == 0:
                check(answers == [(a, a)], "off-axis squares")
            else:
                check(min(j*j-i*i for i, j in answers) == 32*a, "axis squares")
    print("Finite recovery      the ten two-square tests agree")


def main():
    even, classes = five()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import example as ex
    five_matrices(ex, even, classes)
    digits_and_frames(ex)
    two_squares()
    print("PASS")


if __name__ == "__main__":
    main()
