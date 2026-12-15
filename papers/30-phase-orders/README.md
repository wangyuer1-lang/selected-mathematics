[All papers](../../README.md)

# From continuous ambiguity to unique recovery in reflection-averaged correlations

**Yue Wang** · Signals, probability and information · 29 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Four recovery orders can be distinct. The explicit 128-point support gives 4, 6, 8 and 10. A graph computes all residual orbit counts for independent cyclic axes above the finite threshold.

The Fourier support is prescribed. Generic identifiability can still leave exceptional phases ambiguous.

**MSC 2020**  43A75, 11H06, 20K01, 94A12

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check the positive integer example on 128 points and the range of the binary family. For three sets of periods, enumerate 1,984 phase and order combinations and compare the component formula with direct grouping.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [29 · Continuous phase ambiguity in higher correlations and short relations in integer lattices](../29-phase-dimension/README.md)
- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
