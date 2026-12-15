[All papers](../../README.md)

# Reconstruction from vertex deletions by walks to named classes

**Yue Wang** · Graph reconstruction · 7 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Walk rows to named classes determine the matrix when distinct with at least three colours, or with at least n−1 directions. A support test handles further cases.

For ordinary decks the classes must be recoverable on each card. These are sufficient criteria.

**MSC 2020**  05C60, 05C50, 15A18

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Test 41,824 graphs and groupings on three to five vertices, signed symmetric matrices and 110 directions in even paths of orders 2 to 20.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [04 · A sharp spectral width threshold for paired polynomial decks](../04-spectral-width/README.md)
- [20 · Repeated two-vertex deletions and the support of card isomorphisms](../20-repeated-deletions/README.md)
- [38 · Joint neighbourhood profiles from the vertex deck](../38-neighborhood-profiles/README.md)
