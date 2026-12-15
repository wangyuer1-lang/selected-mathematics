# Small patterns and prefix lengths

Run `python -B verify.py` with the versions listed in `requirements.txt`. Keep assertions enabled. The complete run verifies the rank and construction certificates, then reconstructs the seven-vertex table by two routes. The relation between the two stages is checked by projecting `six/nine.csv` onto its 61 rows of order seven.

## The six-cycle witnesses

- [six/components.csv](six/components.csv) gives the two graphs as one signed multiset of connected components. A positive coefficient gives a number of components of the first graph. Its absolute value for a negative coefficient gives the number for the second graph. There is no need to expand the component list into graphs on 13,515,090 vertices.
- The mask of a labelled graph has bit `j*(j-1)//2+i` for the pair with `0 <= i < j`. The entry for bit zero is the edge 0–1.
- [six/upper.py](six/upper.py) checks ranks and integral kernel vectors. [six/lower.py](six/lower.py) applies the signed expansion from the paper. [six/components.py](six/components.py) builds the components and directly counts induced cycles.

## Looking up a seven-vertex pattern

Start from the [complete classification table](seven/induced7.csv). A row gives the graph mask, edge count, connectivity, edge list and status. Use its displayed representative. Isomorphic relabellings can have different masks.

| Status | Interpretation | Further data |
| --- | --- | --- |
| READ7 | A rational linear combination of counts of length-seven words gives the answer. | [Coefficients](seven/read7.csv) grouped by mask. Read word strings as text to retain leading zeros. |
| LOST | A pair of graphs with the same complete exposure record gives different counts. | [Graph pairs](seven/pairs.csv) and [signed differences](seven/differences.csv) by witness identifier. |
| OPEN | Neither test settles this graph. | No non-recovery conclusion follows. |

The [summary by edge count](seven/counts.csv) and the [three illustrated examples](seven/examples.csv) are also included. The seven-vertex audit uses a separate enumeration and direct counts.
