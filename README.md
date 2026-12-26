# Prescribing the number of lattices with a common theta series

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25651574.svg)](https://doi.org/10.5281/zenodo.25651574)

**bigjokker · Version 1.0.0 · 26 December 2026**

[Read the paper](paper.pdf) · [TeX source](paper.tex) · [Verify the examples](VERIFY.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

Choose a positive integer **N**. Can a single list of vector lengths, with repetitions, describe exactly that many different lattices? The paper gives a construction for every N and proves that an arbitrary real lattice with that list is one of the stated classes.

If N has ℓ binary digits, the construction works in every dimension from 3ℓ on. These dimensions are sufficient; the paper does not claim that a smaller dimension is impossible. At dimension 3ℓ + 1 a second construction gives each lattice only two symmetries fixing the origin, identity and central inversion. All members are even integral and indecomposable. They contain the same sublattice of index two. Taking dual lattices gives the corresponding exact count for the function spectrum of a flat torus.

## Start with five

In dimension nine, three binary choices give eight possible strings. The five accepted strings in order are `000`, `001`, `101`, `011`, `111`, with the first bit printed on the left. The last four all have third bit one. [Example 4](paper.pdf#page=7) explains why this list is complete.

Run these commands in the extracted directory with Python 3.10 or newer. No third-party packages are needed.

```text
python -I -B check.py
python -I -B example.py 5 0
python -I -B example.py 5 4 --json
```

The first command starts from congruences modulo eight. It finds 32 possible odd cosets over the recovered even part, 20 with the required counts, and five classes of four cosets. The other commands build the first and last representatives. All five sets of basis columns and Gram matrices are in [five.json](examples/five.json).

## What the proofs establish

| Question | Where to look |
|---|---|
| How does a finite length test constrain competitors with real coordinates? | [Lemma 2, pp. 2–3](paper.pdf#page=2) |
| When do two binary choices give genuinely different classes? | [Theorem 3, pp. 4–5](paper.pdf#page=4) |
| How do the digits of N specify the lattice? | [Section 4, pp. 6–7](paper.pdf#page=6) |
| Which dimension lower bound depends on this particular construction? | [Proposition 5, p. 7](paper.pdf#page=7) |
| How large can a fibre with a common index-two sublattice be? | [Theorem 6, p. 8](paper.pdf#page=8) |
| How large a power of two must divide the count in the affine construction? | [Theorem 7, pp. 9–12](paper.pdf#page=9) |

Theorem 6 determines the exponential growth rate for the class of fibres defined in Section 5. It leaves open the unrestricted maximum in a given dimension. For the divisibility result, [divisibility.py](divisibility.py) counts the tuples directly for small affine spaces. At the parameters on page 9 it recovers examples with 168, 72, 24 and 14 classes. Theorem 7 gives the exact minimum for every total codimension, among the examples of the affine construction with the given parameters. The worked enlargement on page 12 gives exact fibres of 30 and 76 classes in dimensions 17 and 18. The general proofs are on paper. The programs are optional checks on examples.

[Sources and scope](SOURCES.md) explains the relation to earlier work. AI systems assisted with research, proofs, software and writing. There has been no independent human referee report.
