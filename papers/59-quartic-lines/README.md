[All papers](../../README.md)

# Primitive elements on lines in quartic extensions

**Yue Wang** · Algebra, geometry and number theory · 17 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The line and translate problems in quartic extensions have precisely 21 and 13 exceptional orders. At order 73 all 192 failing lines form one orbit.

Computer-assisted. The projective enumeration is needed beyond order 199. A separate polynomial basis gives the complete census of exceptional lines.

**MSC 2020**  11T06, 11T24, 11Y16

## Reproducing the checks

Python standard library for the default audit. A 64-bit JDK 21 or later is needed for the two enumerations. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

[Check the example at order 73](checks/example73.py) without any data files, or use `python -B checks/verify.py` to verify the input generation, the two sieves, witnesses and recorded orbit data. The default audit reads saved enumeration records. The `--small` option repeats the independent affine search through order 199. The full computer-assisted proof requires `python -B checks/verify.py --full`, including all 621 projective searches. See the [replay guide](checks/README.md), [census](checks/engine/results/quartic_census.csv) and [orbit representatives](checks/engine/results/quartic_orbits.csv).

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [39 · Primitive elements with prescribed cubic coefficients or Frobenius differences](../39-primitive-elements/README.md)
- [54 · Constructing irreducible polynomials with prescribed initial coefficients and residues](../54-prescribed-irreducibles/README.md)
- [07 · Cyclic resultants on a circle and point counts of abelian varieties](../07-cyclic-resultants/README.md)
