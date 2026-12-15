[All papers](../../README.md)

# Joint neighbourhood profiles from the vertex deck

**Yue Wang** · Graph reconstruction · 8 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The vertex deck determines joint neighbourhood profiles up to c√(n/log n) for c < 1/2, and every pair profile for n ≥ 28. A separate recursion works below the domination number in connected graphs.

The pair bound is sufficient. No matching of identities between tuples or solution of full graph reconstruction follows.

**MSC 2020**  05C60, 05C69, 11C08, 30C10

## Reproducing the checks

`networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Test all 205 unlabelled graphs on three to six vertices and the seven-cycle. Check 28,650 vertex-deletion derivatives, 352 empty-layer inversions and Vandermonde examples of orders two through eight.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [04 · A sharp spectral width threshold for paired polynomial decks](../04-spectral-width/README.md)
- [20 · Repeated two-vertex deletions and the support of card isomorphisms](../20-repeated-deletions/README.md)
