[All papers](../../README.md)

# A sharp path length for reconstructing trees from one marked component

**Yue Wang** · Colorings and graph invariants · 13 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

One marked forest component determines two equal ends of order g joined by a path with at least g − 6 internal vertices. One fewer fails for every g ≥ 7.

The obstruction is specific to one mark. Two marks separate the examples.

**MSC 2020**  05C05, 05C31, 05C60

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Enumerate 3,268,237 trees with a balanced edge through order 22. Compare repeated values using integer coefficients and check 32 swap constructions.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [03 · Chromatic symmetric reconstruction with repeated rooted forests](../03-chromatic-forests/README.md)
- [16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](../16-uniform-subdivisions/README.md)
