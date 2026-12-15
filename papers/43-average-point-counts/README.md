[All papers](../../README.md)

# A square-root threshold for identifying almost all isogeny classes by point counts

**Yue Wang** · Algebra, geometry and number theory · 14 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The threshold for almost all isogeny classes grows as (π/√6)√g. The paper also bounds the size of the largest list.

First take q to infinity at fixed g, then increase g. Uniformity over all inputs is a separate question.

**MSC 2020**  11G10, 14G15, 11C08, 11N13

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify 8,515 nonzero determinants, including 51 independent checks by cyclotomic traces. The upper-bound certificate contains 1,021 rows for dimensions 4 through 1,024.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [07 · Cyclic resultants on a circle and point counts of abelian varieties](../07-cyclic-resultants/README.md)
- [05 · Generic fibres of sums of curves in commutative algebraic groups](../05-sums-of-curves/README.md)
