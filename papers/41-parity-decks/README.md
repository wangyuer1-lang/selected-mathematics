[All papers](../../README.md)

# Two detection thresholds for parity graphs and a converse for tree constraints

**Yue Wang** · Graph reconstruction · 9 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For parity graphs on a base with b vertices and r branch vertices, ordinary decks first differ at b retained vertices and paired polynomials at r deletions.

Tree rigidity uses a feasibility condition and class-preserving local isomorphisms. The walk product excludes cycle bases, handled separately.

**MSC 2020**  05C60, 05C50, 05C30, 05C76

## Reproducing the checks

`numpy==2.4.2`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Compare edge counts and paired polynomials on nine bases, including cycles, returning chains and parallel chains. The 14-vertex example has 32 and 16 replacements at the critical layers and a walk-product difference of 768.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [04 · A sharp spectral width threshold for paired polynomial decks](../04-spectral-width/README.md)
- [11 · Exact CFI Parity Formulas for Spin Models](../11-cfi-parity/README.md)
- [38 · Joint neighbourhood profiles from the vertex deck](../38-neighborhood-profiles/README.md)
