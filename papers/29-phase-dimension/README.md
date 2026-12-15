[All papers](../../README.md)

# Continuous phase ambiguity in higher correlations and short relations in integer lattices

**Yue Wang** · Signals, probability and information · 25 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For one, two or three free continuous phases, the sharp density is a lattice minimum. Rational inputs attain this real-fibre bound only at order five in dimensions one and two.

The fibre is real even when the input is rational. The eventual index formula invokes uniqueness of the critical lattice.

**MSC 2020**  43A75, 11B13, 11H31, 94A12

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Test 408,892 support and order combinations, a finite search in dimension three and two rational equality cases. Use exact arithmetic with sixth roots of unity on quotient groups of orders 6 and 18.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
- [30 · From continuous ambiguity to unique recovery in reflection-averaged correlations](../30-phase-orders/README.md)
