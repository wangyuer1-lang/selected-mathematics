[All papers](../../README.md)

# A sharp spectral width threshold for paired polynomial decks

**Yue Wang** · Graph reconstruction · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A graph of order at least three is recoverable from paired deletion polynomials when the non-main spectrum has width less than 2√2. Equality permits exponentially many answers along a sequence of orders.

Each card retains only two characteristic polynomials. The ordinary deletion decks distinguish the examples.

**MSC 2020**  05C60, 05C50, 15A18, 05C31

## Reproducing the checks

`sympy==1.14.0`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Compute three determinants symbolically, compare 17 pairs of polynomials card by card and check the six-vertex base graph, the matrix of order five and the degree difference.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [20 · Repeated two-vertex deletions and the support of card isomorphisms](../20-repeated-deletions/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
