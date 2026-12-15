[All papers](../../README.md)

# Repeated two-vertex deletions and the support of card isomorphisms

**Yue Wang** · Graph reconstruction · 7 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Any sequence of counterexamples to ordinary graph reconstruction would have at least (1/2 − o(1)) n log n/log log n pairs whose deletion types repeat. Thirty-seven cards with at most four such positions each suffice for reconstruction.

Multiplicity counts unordered pairs. The bounds are sufficient and their optimality is open.

**MSC 2020**  05C60, 05C25, 05C69

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify minimal covers for three subgraphs and the recurrence for d from 4 through 100. For the eight-vertex example, canonicalize all 28 double deletions and test 5,040 position matchings.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [04 · A sharp spectral width threshold for paired polynomial decks](../04-spectral-width/README.md)
- [02 · Counterexamples to anonymous vertex-exposure reconstruction](../02-exposure-collisions/README.md)
