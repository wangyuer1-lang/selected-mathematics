[All papers](../../README.md)

# The cost of a third answer in anonymous reconstruction

**Yue Wang** · Group actions and representations · 16 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

The minimum orbit cap admitting three answers is determined for all finite abelian actions and through order five for arbitrary actions. The fifth-order value is 72.

Orders four and five in the general case use a finite table certificate. At order six the general bounds are 144 and 216.

**MSC 2020**  05B30, 20B25, 43A25, 05C60

## Reproducing the checks

Python standard library and JDK 17 or later, with `java` and `javac` available. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Verify seven pairs of colourings, 27 certificates and 31,300 signed images. The two Java enumerators examine 6,684,786 and 6,684,642 cases in their respective canonical orders.

Keep [the printed certificate in the source](source/main.tex) beside the checks. The program compares it with the two input files. The two enumerations count representations in different orders and compare to separate exact totals.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [17 · Reconstruction orders for rational signals under translation and inversion](../17-abelian-orders/README.md)
- [33 · An unbounded hierarchy for anonymous graph readings with a shared last vertex](../33-shared-last-vertex/README.md)
