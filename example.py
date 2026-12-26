"""Build one member without generating the others. Python 3.10+, standard library.

    python -I -B example.py 5 0
    python -I -B example.py 5 4 --dimension 12 --json
    python -I -B example.py 5 0 --design rigid
    python -I -B example.py 16 167 --design large

For the last form the first number is the dimension. Indices start at zero.
All vectors over F_2 are integer masks. Bit 0 is the first basis vector.
"""
import argparse
import json
from math import isqrt
from typing import NamedTuple


class Space(NamedTuple):
    """A point plus independent directions, in the specified order."""
    offset: int
    directions: tuple


class Design(NamedTuple):
    """List all blocks except the last, which is the whole binary space."""
    rank: int
    blocks: tuple
    count: int

    @property
    def dimension(self):
        return 1 + self.rank + sum(1 + len(b.directions) for b in self.blocks)

    @property
    def aut_order(self):
        return 1 << (1 + len(self.blocks) - self.rank)


def prescribed(count, rigid=False, dimension=None):
    """The two recipes in Section 4. Padding adds zero singletons."""
    if count < 1:
        raise ValueError("The count must be positive.")
    s = (count & -count).bit_length() - 1
    odd = count >> s
    k = odd.bit_length()
    blocks = []

    def line(a, b):
        if b == 0:
            raise ArithmeticError("A line must have a nonzero direction.")
        blocks.append(Space(a, (b,)))

    if rigid:
        eps = odd - 1
        rank = k + s
        for j in range(k):
            jump = ((eps >> j) ^ (eps >> (j+1))) & 1
            nxt = (1 << (j+1)) if j+1 < k else 0
            line(nxt ^ jump ^ (1 << j), 1 << j)
        for i in range(s):
            line(1 << (k+i), 1)
    elif odd == 1:
        rank = 1
        for _ in range(s):
            line(0, 1)
        blocks.append(Space(1, ()))
    else:
        zeros = [j for j in range(k) if ((odd-1) >> j) & 1 == 0]
        row = {j: 1 << i for i, j in enumerate(zeros)}
        rank = len(zeros) + s
        prefix = 0
        for j in range(k):
            prefix |= row.get(j, 0)
            line(row.get(j, 0), prefix)
        for i in range(s):
            line(1 << (len(zeros)+i), 1)
    base = Design(rank, tuple(blocks), count)
    if dimension is None:
        return base
    if dimension < base.dimension:
        raise ValueError(f"This recipe needs dimension at least {base.dimension}.")
    padding = (Space(0, ()),) * (dimension - base.dimension)
    return Design(rank, base.blocks + padding, count)


def select(count, index):
    """Rank the accepted strings by increasing highest bit, free bits fastest."""
    if not 0 <= index < count:
        raise ValueError(f"Choose a member index from 0 through {count-1}.")
    s = (count & -count).bit_length() - 1
    odd = count >> s
    x = 0
    block = (index >> s) - 1
    if block >= 0:
        for j in range(odd.bit_length()):
            if (odd-1) >> j & 1:
                if block < 1 << j:
                    x = (1 << j) + block
                    break
                block -= 1 << j
        if x == 0:
            raise ArithmeticError("Missing leading bit.")
    return x, index % (1 << s)


def coefficients(count, index, design, rigid=False):
    x, free = select(count, index)
    odd = count // (count & -count)
    step = odd.bit_length() if rigid or odd > 1 else 0
    tag = x | (free << step)
    return [(tag >> i) & 1 for i in range(len(design.blocks))]


def large(dimension):
    """The all-dimensions construction of Section 5."""
    if dimension < 3:
        raise ValueError("Use dimension at least three.")
    r = isqrt(dimension - 1)
    h = (r+1)**2 - dimension
    units = tuple(1 << i for i in range(r))
    blocks = [Space(0, units)] * r
    if 0 < h <= r:
        blocks[0] = Space(1, units[1:r-h+1])
    elif h > r:
        blocks[0] = Space(1, ())
        blocks[1] = Space(2, (units[:1] + units[2:])[:2*r-h])
    a = int(h > 0) + int(h > r)
    count = 1 << (r*r - h)
    for j in range(1, r-a+1):
        count = count * ((1 << j) - 1) // (1 << j)
    return Design(r, tuple(blocks), count)


def combination(vectors, mask):
    y = 0
    for j, b in enumerate(vectors):
        if (mask >> j) & 1:
            y ^= b
    return y


def extend(columns, r):
    """Retain the input vectors, then greedily append coordinate units."""
    pivots, basis = {}, []
    for c in columns + [1 << j for j in range(r)]:
        x = c
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                basis.append(c)
                break
            x ^= pivots[k]
    return basis


def large_coefficients(design, index):
    if not 0 <= index < design.count:
        raise ValueError(f"Choose a member index from 0 through {design.count-1}.")
    r = design.rank
    assigned, result = [], []
    for i, (offset, dirs) in enumerate(design.blocks):
        if offset != 0:
            index, mask = divmod(index, 1 << len(dirs))
            new = offset ^ combination(dirs, mask)
        else:
            # The first 2^i combinations of this basis are in the previous span.
            index, digit = divmod(index, (1 << r) - (1 << i))
            new = combination(extend(assigned, r), (1 << i) + digit)
            mask = new  # The directions of a full block are the coordinate units.
        result.append(mask)
        assigned.append(new)
    return result


def full_tuple(design, masks):
    entries = []
    last = 0
    for mask, (a, dirs) in zip(masks, design.blocks, strict=True):
        if mask < 0 or mask >= 1 << len(dirs):
            raise ValueError("Outside the affine coordinates of the block.")
        y = a ^ combination(dirs, mask)
        entries.append(y)
        last ^= y
    return entries + [last]


def bits(t, d):
    return [(t >> i) & 1 for i in range(d)]


def coset(design, masks):
    ys = full_tuple(design, masks)
    a = []
    for c, space in zip(masks, design.blocks):
        a.extend([1] + [1 + 2*t for t in bits(c, len(space.directions))])
    a.extend([1] + [1 + 2*t for t in bits(ys[-1], design.rank)])
    return a

def k_basis(design):
    """Columns for K. The last block carries the equation for the zero sum."""
    n, r = design.dimension, design.rank
    basis = []
    start = 0
    for offset, dirs in design.blocks:
        for j, c in enumerate((offset,) + dirs):
            col = [0] * n
            if j == 0:
                col[start:start+len(dirs)+1] = [1] * (len(dirs)+1)
            else:
                col[start+j] = 2
            col[-r:] = [2*t for t in bits(c, r)]
            basis.append(col)
        start += len(dirs)+1
    basis.append([0] * start + [1] * (r+1))
    for j in range(r):
        col = [0] * n
        col[start+j+1] = 4
        basis.append(col)
    return basis


def weights(n):
    C = n * 161**n
    return [C + 161**i for i in range(n)]


def member(design, masks, matrices=True):
    """One representative and its diagonal metric. Vector lists are columns."""
    n = design.dimension
    y = full_tuple(design, masks)
    a = coset(design, masks)
    if not matrices:
        return dict(dimension=n, count=design.count, aut_order=design.aut_order,
                    binary_rank=design.rank, tuple_masks=y, lift=a)
    w = weights(n)
    b = [a] + [[2*x for x in col] for col in k_basis(design)[1:]]
    gram = [[0]*n for _ in range(n)]
    for i, col in enumerate(b):
        for j in range(i+1):
            value = sum(t*x*z for t, x, z in zip(w, col, b[j]))
            gram[j][i] = gram[i][j] = value
    return dict(dimension=n, count=design.count, aut_order=design.aut_order,
                binary_rank=design.rank, tuple_masks=y, lift=a, weights=w,
                basis_columns=b, gram=gram)


def make(design, number, index, dimension=None, matrices=True):
    if design == "large":
        if dimension is not None:
            raise ValueError("With large, the first argument already gives the dimension.")
        data = large(number)
        masks = large_coefficients(data, index)
    else:
        if design not in ("compact", "rigid"):
            raise ValueError("Unknown design.")
        rigid = design == "rigid"
        data = prescribed(number, rigid, dimension)
        masks = coefficients(number, index, data, rigid)
    return dict(design=design, index=index, **member(data, masks, matrices))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("number", type=int, help="fibre size (dimension for large)")
    parser.add_argument("index", type=int, help="member index, starting at zero")
    parser.add_argument("--design", choices=["compact", "rigid", "large"], default="compact")
    parser.add_argument("--dimension", type=int,
                        help="pad with zero singletons, each doubling the automorphism order")
    parser.add_argument("--json", action="store_true", help="include the basis and Gram matrix")
    args = parser.parse_args()
    try:
        data = make(args.design, args.number, args.index, args.dimension, matrices=args.json)
    except ValueError as exc:
        parser.error(str(exc))
    if args.json:
        try:
            print(json.dumps(data, indent=2))
        except ValueError as exc:
            parser.error(f"Cannot format the full matrices. Try the summary instead. {exc}")
    else:
        print(f"Member {data['index']} of {data['count']} (indices start at zero)")
        print("Dimension", data["dimension"])
        print("Automorphism order", data["aut_order"])
        print("Binary tuple as masks", *data["tuple_masks"])
        print("Odd representative", *data["lift"])
        print("Use --json for the integral Gram matrix, diagonal weights and basis columns.")


if __name__ == "__main__":
    main()
