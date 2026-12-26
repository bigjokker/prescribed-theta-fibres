# Verifying the examples

[Paper](paper.pdf) · [Contents](README.md) · [Construction](example.py) · [Checks](check.py)

## One command

With Python 3.10 or later, open the directory containing `check.py` and run

```text
python -I -B check.py
```

The programs use the Python standard library. They do not download anything or write to the package. A complete run ends with

```text
N=5 from residues   32 odd cosets, 20 matches, 5 classes of 4
N=5 from matrices   all five bases, even Grams and determinants agree
Binary recipes       both designs for N=1..127, including every member
Large families       all tuples in dimensions 3..20
Finite recovery      the ten two-square tests agree
PASS
```

## What is independent

The first stage runs before importing the construction. In the coordinates of Example 4, [the reader](check.py) implements the two congruences defining K directly. It enumerates K modulo four and doubles it to obtain all 2,048 residues of E modulo eight. It tests all 512 coordinate signs, retaining the 16 preserving E.

An odd coset representative a must satisfy 2a in E. There are 65,536 eligible residues in total. Partition them by addition of E. Fold each coordinate modulo eight by negation, so that an odd coordinate becomes either 1 or 3. The desired distribution has four hits at each of the 512 resulting profiles. Twenty cosets have that distribution. The sign action partitions these into five orbits of size four. The even part is the same for all candidates.

Now compare [the five archived examples](examples/five.json) against those five classes. For each member the reader checks containment of the basis columns in the intended lattice. It proves equality by the index, which is 32,768. It independently multiplies out the Gram matrix and checks its determinant and its even diagonal.

For both binary recipes the reader constructs the lines directly from Sections 4.1 and 4.2 and checks their order and both choices. For the large-family tests it takes the affine spaces from the producer. In all three cases it enumerates the points by subset sums, tests spanning against all nonzero linear functionals and compares every successful tuple with the index selector. Omissions and repeated selections fail the test.

In addition to the five archived examples, the reader rebuilds the Gram matrix from its columns and formula (2) for the first and last member of every padded test and the last member in each large-family test. It checks column parity and the even diagonal, and tests the padded bases by determinant. The last stage checks the two-square calculations for the five possible absolute coordinates, with and without the contribution of the distinguished axis.

The arithmetic tests do not prove a claim about every real competitor. For that step read [Lemma 2](paper.pdf#page=2) and the recovery of K in [Theorem 3](paper.pdf#page=5). A finite implementation of the sign test alone would leave those two issues open.

## Choose an example

Indices run from zero through one less than the fibre size. A command without `--json` prints a short summary. For example,

```text
python -I -B example.py 5 0
```

gives dimension 9, automorphism order 4, binary tuple 1 2 0 3 and odd representative 1 1 1 1 1 1 1 3 3. The binary vectors are encoded as integers. Bit zero is the first coordinate, so 3 represents the sum of the first two basis vectors. Try the following variations.

| Command after `python -I -B example.py` | Result |
|---|---|
| `5 4 --dimension 12` | A padded five-class example with automorphism order 32 |
| `5 4 --design rigid` | Dimension 10 and two automorphisms |
| `208 207` | A new construction of that count in dimension 23, unrelated to the rank-nine certificate |
| `16 167 --design large` | Member 167 of 168 in dimension 16 |

For `--design large` the first argument is the **dimension**. For the other two recipes it is the requested **count**. A zero singleton adds one coordinate and doubles the automorphism order, including when applied to the rigid recipe. The dimension shown by the program is the size of the chosen construction. It does not assert a global minimum.

The JSON form includes the diagonal metric `weights`, a list `basis_columns` in which each inner list is one column, and the symmetric integer matrix `gram`. For the matrix B with those columns, the matrix is Bᵀ diag(weights) B. Our squared length has no factor of one half. Use `--json` only when the full matrices are needed. They have a quadratic number of entries and their integers grow with the dimension.

## A separate check of Theorem 7

Run [divisibility.py](divisibility.py) on its own. It does not read the example generator or data file.

```text
python -I -B divisibility.py
```

The expected output is

```text
Multisets, admissible, nonempty 320702 247500 170443
Attaining sizes for k = r = 3 168 72 24 14
Character formula checks 26400
Extended constructions 180
Cyclic example, fixed zero, fixed one, total 30 46 76
PASS
```

For binary rank 1 it tries 2 to 8 spaces, for rank 2 it tries 3 to 5, and for rank 3 it tries 4. Reordering a fixed list of spaces gives a bijection of tuples. The reader therefore needs only one ordering of each multiset of spaces. Within each list it counts the **labelled** tuples of sum zero and full span. Admissibility means that the directions together span the ambient space. A nonempty example has at least one qualifying tuple. These numbers count tests of affine data, not distinct spectra.

The minimum observed exponent of two must agree with formula (10) for **all 66** parameter triples in this census. The reader also evaluates the character sums for ranks 1 through 40, with k from the rank through twice the rank plus three, and total codimension h from zero to the rank. These 26,400 checks concern the first part of the formula.

The 180 constructions concern the other range of formula (10). For ranks 1 through 5, k equal to the rank or one or two higher, and h from the rank through kr, the program constructs an attaining example. The last space is full. The first count sums over subspaces as in (11). The second counts the tuples by accumulating the number with each possible span, one row at a time. When expanding a space, two independent unused coordinates and their sum suffice for the three trials. At least one is in the kernel of the parity functional on page 12.

The example on page 12 is also tested directly. The program compares the printed determinant with spanning for all 512 assignments to the nine bits. The proofs in Section 6 cover the parameters beyond these finite checks.

## File checks and typesetting

[SHA256SUMS](SHA256SUMS) covers every file except itself. On a system with `sha256sum`, run `sha256sum -c SHA256SUMS` from the package directory to check the bytes. The checksums test file identity only.

The supplied PDF was produced from [paper.tex](paper.tex) with Tectonic 0.17.0. Run `tectonic paper.tex` in a copy of the directory to rebuild it. The proof and the example checks do not require TeX. Fonts, build dates and TeX installations can affect PDF bytes.
