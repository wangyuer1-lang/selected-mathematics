[All papers](../../README.md)

# Robust recovery from sampled higher-order correlations on finite abelian groups

**Yue Wang** · Signals, probability and information · 18 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Linearly many random higher-order templates give robust recovery for typical inputs, up to translation and a possible sign at even order.

The proof covers fixed orders at least three. A logarithmic gap from the counting bound remains.

**MSC 2020**  05C60, 43A25, 60C05, 94A12

## Reproducing the checks

`numpy==2.4.2`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check third-order correlations on four small groups, sparse variations, the variance at corners and examples with stratified translations.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [51 · Low bits of pair counts on the Boolean cube: precision and reflection](../51-walsh-precision/README.md)
- [44 · Anonymous substring compositions on a line and on a circle](../44-line-and-ring/README.md)
- [50 · Random rectangle counts: typical lists, universal separation and a Poisson law](../50-random-rectangles/README.md)
