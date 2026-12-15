[All papers](../../README.md)

# Sharp Fourier density bounds and stability for reflection-averaged correlations

**Yue Wang** · Signals, probability and information · 19 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Reflection-averaged correlations through order k recover real signals above density 3/k for k ≥ 4. Ambiguities at the boundary have two orbits. For k ≥ 5 a three-coset containment persists below it.

The mean counts as a frequency. The theorem concerns exact correlations with repeated offsets, and gives structural stability of the support.

**MSC 2020**  43A75, 11B13, 20K01, 94A12

## Reproducing the checks

`numpy==2.4.2`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check 114,101 higher-order cases, 4,131,868 lower-order phase assignments and eight examples with gaps. Verify the rational counterexamples at orders four and six independently in the spatial domain.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [17 · Reconstruction orders for rational signals under translation and inversion](../17-abelian-orders/README.md)
- [06 · Exponential ambiguity from the signs of Walsh coefficients](../06-walsh-signs/README.md)
