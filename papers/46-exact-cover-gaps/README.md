[All papers](../../README.md)

# Tables with fixed projections: sharp counts, disjoint replacements and the first gap

**Yue Wang** · Algebraic combinatorics · 19 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A connected family has at most 2^t+1 completions. With at most three choices per position the next count for t ≥ 3 is 3·2^(t−2)+2.

The second bound restricts choice multiplicities. Equality determines an affine family, with no uniqueness claim for labels.

**MSC 2020**  05B15, 05C69, 05A16, 52B05

## Reproducing the checks

Python standard library. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Enumerate 128,201 tables in two small boxes, recompute the recurrence independently and recover 36 equality constructions from their projections.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [34 · Integer obstructions in permutation and three-column reconstruction](../34-integer-obstructions/README.md)
- [35 · Local and global identification of separated product mixtures](../35-product-mixtures/README.md)
