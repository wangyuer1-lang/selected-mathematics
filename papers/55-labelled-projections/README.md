[All papers](../../README.md)

# Random tables from labelled projections: three ways of withholding rows

**Yue Wang** · Signals, probability and information · 22 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

Projection lists have a density threshold. In codimension one the random, optimal and adversarial choices of hidden rows have three different exponents.

The tight adversarial bounds assume at least four columns and the specified sparse range.

**MSC 2020**  05C65, 05C80, 05B15, 60C05, 94A17

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Recompute projection, disclosure, gluing and graph examples, including 255 nonempty attachment choices and 13,120 node selections.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [50 · Random rectangle counts: typical lists, universal separation and a Poisson law](../50-random-rectangles/README.md)
- [46 · Tables with fixed projections: sharp counts, disjoint replacements and the first gap](../46-exact-cover-gaps/README.md)
- [34 · Integer obstructions in permutation and three-column reconstruction](../34-integer-obstructions/README.md)
