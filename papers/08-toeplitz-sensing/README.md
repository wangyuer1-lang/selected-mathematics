[All papers](../../README.md)

# Permutation collisions and generic rank in unlabelled Toeplitz sensing

**Yue Wang** · Signals, probability and information · 9 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

One permutation causes an ambiguity for every full-column-rank 46 by 23 Toeplitz matrix despite all truncated-shift tests being strict. A separate formula gives the generic rank.

The example addresses Conjecture 5 in version two of Hong and Tsakiris. The colliding inputs may depend on the matrix. Minimal size is not asserted.

**MSC 2020**  15B05, 15A03, 94A12

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify the 23-row shift table, three integer determinants, two support patterns and 46,232 small permutations.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [06 · Exponential ambiguity from the signs of Walsh coefficients](../06-walsh-signs/README.md)
- [05 · Generic fibres of sums of curves in commutative algebraic groups](../05-sums-of-curves/README.md)
