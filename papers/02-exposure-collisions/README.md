[All papers](../../README.md)

# Counterexamples to anonymous vertex-exposure reconstruction

**Yue Wang** · Vertex exposure · 16 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

A pair on 16 vertices and 33 edges has identical exposure words. Planar, regular and bipartite examples also preserve the chromatic symmetric function. A finite calculation separates all simple graphs through order ten.

The unrestricted minimum is between 11 and 16. The sharp lower bound of 16 is specific to a four-terminal action. The treewidth-two case is unsettled here. The five-graph obstruction rules out linear chromatic recovery even at high connectivity.

**MSC 2020**  05C60, 05C31, 05C75, 05C10

## Reproducing the checks

`networkx==3.6.1` and JDK 17 or later for the ten-vertex certificate. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Check three basic pairs, five planar pairs and four subdivision lengths in each of two families. Test 840 groups of colour assignments. The 6,002,584 distinct values and their complements cover all 12,005,168 isomorphism classes on ten vertices. Two methods check the five-graph relation before and after adding one or two universal vertices.

The [order test](checks/small_orders.py) runs [the integer evaluation](checks/WordAudit.java) and compares the number of distinct values with an independent orbit count. Use `python -B checks/small_orders.py --quick` to stop at nine. The full runner includes order ten and the [colour assignments](checks/colours.py). The [five-graph relation](checks/obstruction.py) is checked by explicit orders, a subset recurrence and direct proper colouring counts for the base graphs and two clique joins. The sixteen evaluations at order sixteen are diagnostic. The proof of word equality uses bijections and a separate incidence calculation.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [01 · Vertex-exposure reconstruction of cacti with triangles and squares](../01-short-cacti/README.md)
- [12 · Vertex-exposure words distinguish all trees](../12-trees/README.md)
- [14 · What two cuts of a vertex-exposure word can distinguish](../14-two-cuts/README.md)
