[All papers](../../README.md)

# Integer obstructions in permutation and three-column reconstruction

**Yue Wang** · Discrete reconstruction · 23 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Any finite abelian group can occur as the obstruction to integer generation in two distinct counting models.

For permutations the full quotient is prescribed. For sparse three-column tables the statement is about torsion. No frequency in random data is claimed.

**MSC 2020**  05A05, 05B15, 05B20, 11H06, 15B36

## Reproducing the checks

`sympy==1.14.0`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Compute integer normal forms, recover the solutions for cyclic groups of orders two and three cell by cell, and verify the half-sum vector directly. Further tests cover linear separation and isometric constructions.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [21 · Transversals of zero products in the set algebra](../21-transversals/README.md)
- [33 · An unbounded hierarchy for anonymous graph readings with a shared last vertex](../33-shared-last-vertex/README.md)
