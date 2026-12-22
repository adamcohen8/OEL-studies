# Sun–Jupiter order 49 reaches the verified middle from the plane

22 December 2026

**Both gaps on the planar side have closed.** The planar branch point, the two folds studied here, the connected middle and the section at after 556 now lie in a single connected set of symmetric periodic solutions at the exact decimal mass fraction 0.0009536838668553725. In particular the connected set attains every Jacobi constant in **[−1.03857, 2.93222]**. This follows by continuity between the enclosed values near −1.0385743416141 and 2.93222217566. The statement concerns a connected set. The earlier existence arguments allow additional folds and do not prove one globally regular graph.

## Connection

| Range of section labels | New panels | Coordinate |
|---|---:|---|
| 43 to 60 | 122 | Initial vertical speed |
| 60 to 73.875 | 83 | Weighted chord through 87–88 |
| 73.875 to 112 | Previously verified | Previous bend |
| 112 to 160 | 127 | Same weighted chord |

The 332 new panels cover the spaces between the archived labels. Two additional charts verify the changes of section at 60 and 160 using all 1,498 shooting variables. Each solution has vertical winding 50 away from the planar limit. The largest ratio used for an ordinary join was below 0.848. At the section changes the largest ratio was below 0.033. See [aggregate checks](../../evidence/join/result.json) and [method](METHOD.md).

## Three solutions at one Jacobi constant

Let C₋ and C₊ be the two local turning values enclosed below. For **every C₋ < C < C₊**, there are at least three distinct periodic orbits on this part of the connected set. At each boundary the corresponding coalescing pair gives one solution, and at least one other orbit is distinct.

| Quantity | Outward enclosure |
|---|---|
| [Second bend, minimum C₋](../../evidence/join/turns.json) | −1.01505569559145 to −1.01505569558588 |
| [First bend, maximum C₊](../../evidence/span/folds.json) | −1.01466067526614 to −1.01466067526344 |
| Width C₊ − C₋ | 0.00039502031974 to 0.00039502032800 |

This is a separate interval from the earlier three-orbit range of −0.9925 to 0.963. A single connected set reaching both ranges does not give a three-orbit count between them.

At the second bend the full return time reaches a maximum, C reaches a minimum, and the initial vertical speed reaches a minimum, in that order. Between the last two extrema C increases by 4.01 to 4.09 × 10⁻¹⁰. The close pair splits as K√(C − C₋) + O((C − C₋)³ᐟ²), with 0.01299372 < K < 0.01299516. This is a local expansion.

At **C = −1.015055695** the first orbit takes about 314.5192517713 normalized time units. The [other two](../../evidence/join/example.json) take about 314.5177031171 and 314.5177028018. Their difference lies between 3.15270 and 3.15313 × 10⁻⁷. A [500-arc numerical check](../../evidence/join/mesh.json) gives 3.1528973 × 10⁻⁷.

## Scope and next work

The interval checks are computer-assisted results under the arithmetic and field assumptions in the linked methods. They have not received independent mathematical review. The Sun–Jupiter order-49 connection to the specified L₂ departure remains open. The [existing endpoint calculation](../advance/METHOD.md) uses 245 arcs and the connected set here uses 250. Next, align the phase and section and enclose the intermediate flow states for a mesh transfer, then approach the unresolved bend near the old forward step 914 from both directions. A label or a close pair of initial states cannot establish that join. No result here establishes a universal mass law.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
