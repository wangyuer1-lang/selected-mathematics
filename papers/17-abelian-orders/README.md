[All papers](../../README.md)

# Reconstruction orders for rational signals under translation and inversion

**Yue Wang** · Group actions and representations · 16 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The worst order for recovering rational signals up to translation and one common inversion on rank-r abelian groups is 5(r+1), or 4(r+1) at odd order. Individual prime-power groups admit exact formulas.

Offsets may repeat. The translation-only multiset problem was studied by Pebody and serves as a comparison. Binary inputs constitute a different problem.

**MSC 2020**  43A75, 20K01, 05E18

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check 32 private-factor constructions, ten binary groups with a single long axis and the construction of length 30,030. Direct enumeration in the example of length 15 finds the first difference at order six.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [23 · Multiset reconstruction on direct powers of finite nilpotent groups](../23-nilpotent-groups/README.md)
- [22 · Low-weight polynomial multiples and the fibres of translation counts](../22-polynomial-multiples/README.md)
- [06 · Exponential ambiguity from the signs of Walsh coefficients](../06-walsh-signs/README.md)
