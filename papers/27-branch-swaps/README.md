[All papers](../../README.md)

# Detecting branch swaps with a large marked component in a tree

**Yue Wang** · Colorings and graph invariants · 14 pages · Preprint for independent review

[Read the PDF](paper.pdf) · [LaTeX source](source/main.tex) · [BibTeX](citation.bib) · [Recorded checks](checks/results.txt)

For a nonisomorphic branch swap, some differing two-mark record marks a part of size at least ⌈(n + 2)/3⌉. Exact equality for the full table is classified.

The general proof concerns swaps. A separate finite census treats arbitrary trees through order 31.

**MSC 2020**  05C05, 05C31, 05C15, 05-04

## Reproducing the checks

Python standard library for the default check. JDK 17 or later for the extra census. Run from this paper’s directory with assertions enabled.

```sh
python -B checks/verify.py
```

Test 13,866 sets of swap parameters and the equality construction on 34 vertices. Recompute tree totals through order 31. Separate programs provide the full Java census by order, bucket counts for orders 4 to 31 and direct edge-deletion checks for orders 4 to 12.

The default check verifies the structural calculations and tree totals. The finite distinctness assertion through order 31 uses a [separate enumeration](checks/README.md). Start with `python -B checks/census.py 4 11`. The command `python -B checks/census.py 4 31` checks the entire range against [the recorded transcript](checks/large-marks.txt). The last orders can take several hours. Two optional cross-checks are included. The [generating function](checks/buckets.py) recomputes group sizes for orders 4 to 31. The [edge-subset comparison](checks/direct_cuts.py) uses NetworkX 3.6.1 and a JDK to test the exact keys through order 12. See the [two procedures](checks/README.md) and their separate transcripts.

The [collection guide](../../REPRODUCIBILITY.md) gives setup and typesetting instructions.

## Related papers

- [25 · A sharp path length for reconstructing trees from one marked component](../25-balanced-edges/README.md)
- [16 · Chromatic symmetric functions distinguish uniform subdivisions of trees](../16-uniform-subdivisions/README.md)
- [03 · Chromatic symmetric reconstruction with repeated rooted forests](../03-chromatic-forests/README.md)
