[All papers](../../README.md)

# Free extensions of represented matroids over prime fields

**Yue Wang** · Algebra, geometry and number theory · 15 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

If a vector in the span requires a full basis to express it over the prime field of order p, every connected component of the original list has rank at most p−1. Equality is possible for every prime.

The bound is on component ranks before adjoining the free point. Connected ranks are unbounded over other fields. The beta-invariant rank formula has an additional size condition.

**MSC 2020**  05B35, 14F40, 52C35, 11T06

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check 16,066 products and 30,122 lists of normal vectors. Verify constructions attaining equality at every admissible rank for each prime up to 19.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [05 · Generic fibres of sums of curves in commutative algebraic groups](../05-sums-of-curves/README.md)
- [21 · Transversals of zero products in the set algebra](../21-transversals/README.md)
