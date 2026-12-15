[All papers](../../README.md)

# Primitive elements with prescribed cubic coefficients or Frobenius differences

**Yue Wang** · Algebra, geometry and number theory · 23 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The trace and subtrace classification has 254 further exceptions after structural exclusions. A second theorem prescribes every nonzero Frobenius difference for Q = pⁿ, p odd and n ≥ 5.

The proof uses Python and Java. The stronger general line assertion is left open here for (p, n) = (5, 6).

**MSC 2020**  11T06, 11T24, 05C65

## Reproducing the checks

Python standard library and JDK 17 or later with `java` available. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Repeat the projective coverage calculation on 1,932 fields, comprising 37,614,390 classes. Check the specified coefficient pairs against the exception tables and use independent power tests for three additional base-field cases.

The default check includes the Java projective coverage search and both Frobenius checks. Running `checks/all_cubics.py --python-only` omits a required part of the finite proof. Conjecture numbering follows [Sharma, version 3](https://arxiv.org/abs/2608.07262v3).

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [07 · Cyclic resultants on a circle and point counts of abelian varieties](../07-cyclic-resultants/README.md)
- [05 · Generic fibres of sums of curves in commutative algebraic groups](../05-sums-of-curves/README.md)
- [59 · Primitive elements on lines in quartic extensions](../59-quartic-lines/README.md)
