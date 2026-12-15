[All papers](../../README.md)

# Constructing irreducible polynomials with prescribed initial coefficients and residues

**Yue Wang** · Algebra, geometry and number theory · 10 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Over a fixed finite field there is a deterministic polynomial-time construction with given initial coefficients and a unit residue modulo a polynomial of logarithmic degree.

The construction chooses the degree. It does not handle an arbitrary prescribed degree.

**MSC 2020**  11T06, 11T24, 12Y05

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify the reciprocal construction, exhaustive small-field searches and examples of degrees 620 and 1,240 under the general sufficient bound.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [22 · Low-weight polynomial multiples and the fibres of translation counts](../22-polynomial-multiples/README.md)
- [39 · Primitive elements with prescribed cubic coefficients or Frobenius differences](../39-primitive-elements/README.md)
- [59 · Primitive elements on lines in quartic extensions](../59-quartic-lines/README.md)
