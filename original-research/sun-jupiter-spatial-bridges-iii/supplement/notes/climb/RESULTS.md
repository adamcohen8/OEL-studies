# The order-49 path reaches the section at 913

22 December 2026

**We connected the previously verified middle to the corrected orbit on the section at forward member 913.** The calculation crossed a bend that the original step to 914 skipped. At the L₂ end, the mesh transfer succeeded and the spatial branch now reaches forward section 37. The complete connection remains open.

## Where the three verified stretches end

| Connected stretch | End section | Jacobi constant, approximately |
|---|---|---:|
| L₂ departure | Forward 37 | 3.007261087934 |
| Separate short segment | Forward 192 to 193 | 3.004498110876 to 3.004393608606 |
| Planar endpoint through the middle and bend | Forward 913 | −0.973412022745 |

Labels index the numerical archive. They measure neither physical time nor progress along the family. The normalized mass fraction is exactly 0.0009536838668553725. The calculation concerns the symmetric spatial solutions of this idealized model. All spatial returns used for counting have vertical winding magnitude 50.

The 245-to-250 arc transfer encloses every intermediate state and the half-return time. The full box fits in the receiving graph with a maximum ratio below 0.110. From there 26 panels reach forward 37. On the other side, 198 panels connect the middle to the bend, with four auxiliary checks for changes of section. Another 102 panels trace the turn to forward 913.

## What went wrong at 914

Both the original member and the refined continuation are close to periodic solutions. Their [corrected returns on exactly the same section](../../evidence/climb/comparison.json) differ.

| Solution | Full return time | Determinant sign |
|---|---:|---:|
| Initial section through 913 | 314.274448279 | − |
| Refined path on the section through 914 | 314.275971283 | − |
| Original solution on the section through 914 | 314.276911359 | + |

The orientation change rules out treating the old step as a regular graph on this coordinate. The refined path keeps the incoming orientation. This local distinction leaves open a connection elsewhere. The [Jacobi minimum](../../evidence/climb/extrema.json) on the refined path lies between −0.97343586006669 and −0.97343586006666.

## Six distinct returns at one Jacobi constant

At every level in **[−0.973431, −0.973414]**, the model has at least six distinct periodic orbits. Five lie in the same verified connected set as the planar endpoint. The third row below comes from the old trace beyond the skipped step. Its membership in that connected set is unknown.

| Orbit | Source | Return time at C = −0.973425, approximate |
|---|---|---:|
| 1 | From 913 into the bend | 314.274998966 |
| 2 | Out of the bend toward the middle | 314.275968102 |
| 3 | Older trace beyond the jump | 314.277300286 |
| 4 | Earlier middle | 314.287775928 |
| 5 | Earlier middle | 314.336036777 |
| 6 | Earlier planar approach | 314.341608690 |

The [six complete time ranges](../../evidence/climb/six.json) are disjoint, with a minimum separation greater than 0.000587. Equal winding excludes different repetitions of one trajectory. The values in the table come from the separate [500-arc numerical comparison](../../evidence/climb/mesh.json). All six fall inside their interval bounds. [Download the figure data](../../data/six-returns.csv).

## What remains

The numerical screen checked all 876 steps from 37 through 913. It found no further sampled orientation reversal. At 192–193 the direct midpoint solve failed, so we approached from both sides and verified that step separately. The remaining spans are **37–192 and 193–913**. The largest sampled inverse estimate was at 158–159. Short panels there and a test of the section change at 192 are natural next steps. Sampling can miss a turn between successive test points.

The [audit](../../evidence/climb/result.json) covers 334 panels in the principal and comparison chains. We repeated 33 selected panel integrations, the four switches, the mesh transfer and all four additional panels at 192–193. These computer-assisted bounds rely on the earlier arithmetic and field assumptions. They have not received independent mathematical review. No global mass law follows from one mass fraction.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
