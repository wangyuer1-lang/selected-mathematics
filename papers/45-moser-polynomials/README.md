[All papers](../../README.md)

# Reconstruction from subset sums: effective bounds for Moser polynomials and two nonsingular zeros

**Yue Wang** · Algebra, geometry and number theory · 26 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Uniform Moser bounds, a root census through order 1024 and two grouped-moment exclusions give full classifications for 1,014 orders.

Seven orders remain open here. Both finite stages use computation.

**MSC 2020**  11B13, 11D61, 11Y50, 05A05

## Reproducing the checks

Python standard library and JDK 17 or later with `java` available. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Run the root table and grouped moments separately. The former covers orders 4 to 1,024, the latter the two exceptional cases and their complementary orders. The quick mode checks only the final step.

Run `python -B checks/verify.py` to reproduce both finite calculations. The `roots` mode checks orders 4 through 1024 and the `moments` mode handles the two zero coefficients. The optional `plain` mode reruns the moment calculation with alternative enumeration loops. The `quick` option checks terminal cases only. Allow extra time for the full proof. Elapsed times vary. The [data files](checks/results/) are inputs to comparison, with temporary working copies created at runtime.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [05 · Generic fibres of sums of curves in commutative algebraic groups](../05-sums-of-curves/README.md)
- [09 · Zeros of fixed point polynomials for permutation groups and graphs](../09-fixed-point-zeros/README.md)
