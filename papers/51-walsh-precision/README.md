[All papers](../../README.md)

# Low bits of pair counts on the Boolean cube: precision and reflection

**Yue Wang** · Signals, probability and information · 25 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Two low bits suffice at odd binary weight. Full correlations on integer alphabets admit a separate reflection term with a computable probability.

All labelled displacements and the exact histogram are used. Sampling is a separate issue.

**MSC 2020**  05C60, 42A38, 05E18, 94A17

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Examine 32,768 quadratic parts, inclusion matrices, graded powers and Walsh digit identities, with exhaustive small-dimensional tests over four alphabets.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [06 · Exponential ambiguity from the signs of Walsh coefficients](../06-walsh-signs/README.md)
- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
- [52 · Robust recovery from sampled higher-order correlations on finite abelian groups](../52-sampled-translates/README.md)
