[All papers](../../README.md)

# What three positions of a vertex-exposure word determine

**Yue Wang** · Vertex exposure · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

In graphs of girth at least five the exact loss of triple-neighborhood information from three positions is parametrized by alternating polynomials. Every allowed integral difference for a degree bound occurs between two trees.

The classification is local. The pair of order 597 attains the degree threshold, with no claim of minimum order.

**MSC 2020**  05C60, 05C05, 05C38, 05C80

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify that the minor of order 16 is 23,887,872. Test the nullspace identity at 4,500 integer inputs, reconstruct the two trees and compare their suffix counts.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [14 · What two cuts of a vertex-exposure word can distinguish](../14-two-cuts/README.md)
