[All papers](../../README.md)

# Exponential ambiguity from the signs of Walsh coefficients

**Yue Wang** · Signals, probability and information · 12 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For a uniform binary input the signs of all Walsh coefficients typically leave exponentially many possibilities, even when zeros are identified. An explicit estimator still recovers about 90.72 percent of the coordinates asymptotically.

The accuracy is for the given estimator. Optimality of the estimator and of the exponential rate are separate questions.

**MSC 2020**  42C10, 94A12, 60F10

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Reproduce all 100 rows of the exact distribution and four simulations with fixed seeds. A separate calculation using dot products on two halves finds the same four preimages of the specified 32-dimensional observation.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [08 · Permutation collisions and generic rank in unlabelled Toeplitz sensing](../08-toeplitz-sensing/README.md)
- [17 · Reconstruction orders for rational signals under translation and inversion](../17-abelian-orders/README.md)
