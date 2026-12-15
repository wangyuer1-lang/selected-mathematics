[All papers](../../README.md)

# How many cosine sums determine a phase vector up to reversal?

**Yue Wang** · Signals, probability and information · 22 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

With individual cosines given, width three needs ⌊n²/3⌋ additional entries at distance one. An excess formula is exact for all distances h ≥ n − 2.

Costs exclude baseline entries. The distance counts coordinates of disagreement. Intermediate distances are not classified in full.

**MSC 2020**  05B40, 05C65, 94B05, 43A75

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify 88 individually necessary measurement rows, the mixed-prime obstruction and 299 lists. Test every three-way partition for each of 70 redundant designs using three-term measurements.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [30 · From continuous ambiguity to unique recovery in reflection-averaged correlations](../30-phase-orders/README.md)
- [28 · Sharp Fourier density bounds and stability for reflection-averaged correlations](../28-fourier-density/README.md)
