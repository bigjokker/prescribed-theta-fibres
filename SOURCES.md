# Sources and scope

The paper defines the multiset of squared lengths in Euclidean coordinates and includes its proof for arbitrary real competitors. The programs implement the examples and test finite consequences. No third-party program or research dataset is an input to those checks.

## Context

- [Nilsson, Rowlett and Rydell, *The isospectral problem for flat tori from three perspectives*](https://doi.org/10.1090/bull/1770) provides background on the relation between tori, lattices and quadratic forms.
- [Conway and Sloane, *Four-dimensional lattices with the same theta series*](https://doi.org/10.1155/S1073792892000102) gives a classical construction in which the weights can vary.
- [Mårdby, Rowlett and Rydell, *Three's company in six dimensions*](https://doi.org/10.1090/proc/17579) gives an irreducible isospectral triple. An [open preprint](https://arxiv.org/abs/2412.16709) is available.
- Two earlier preprints by the same author illustrate distinct counting questions. [Four isospectral flat tori in dimension five and eight in dimension six](https://doi.org/10.5281/zenodo.25618718) gives lower bounds from explicit examples. [Exactly 208 lattices share one rank-nine theta series](https://doi.org/10.5281/zenodo.25640744) establishes completeness for a particular series by a separate computation.

This paper starts from a prescribed integer. The spanning tuples of Theorem 3 give the count, and Lemma 2 and Theorem 3 exclude extra classes. The parity obstruction in Proposition 5 concerns this affine construction. The upper bound of Theorem 6 applies to representatives with a simultaneous common sublattice of index two. The exact minimum in Theorem 7 concerns the exponent of two in the number of spanning tuples for fixed affine parameters. All three restrictions depend on their stated hypotheses.

## Origin of the files

The author used AI assistance in research, proof development, programming, checking and writing. There has been no independent human referee report. No claim is made that the literature list is exhaustive.

[example.py](example.py) generates the five entries of [five.json](examples/five.json) in increasing order of index. Each entry is the object printed by `python -I -B example.py 5 INDEX --json`. [check.py](check.py) also tests the saved file against the generated objects. [divisibility.py](divisibility.py) builds its own lists of affine spaces. All the main arguments are written out in the [paper](paper.pdf).
