[All papers](../../README.md)

# Cut profiles of chains of trees: reversal and the first distinguishing partition

**Yue Wang** · Colorings and graph invariants · 11 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For chains of copies of one tree, one- and two-edge cuts leave at most a reversal. We compute the exact delay and construct a marked count differing by one.

The material and site orbits are fixed. The examples have different full cut profiles.

**MSC 2020**  05C05, 05C31, 05C60, 05E05

## Reproducing the checks

`networkx==3.6.1`. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Test 528 small comparisons, multilevel attachments and full rows through order 392. At order 104 the fixed mark gives counts of 9,823 and 9,824. An independent method counts pairs of connected sets.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [25 · A sharp path length for reconstructing trees from one marked component](../25-balanced-edges/README.md)
- [27 · Detecting branch swaps with a large marked component in a tree](../27-branch-swaps/README.md)
- [42 · Two identical centroid branches with an unknown remaining forest](../42-centroid-twins/README.md)
