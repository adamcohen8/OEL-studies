# Mathematical review of Spatial Bridges III

22 December 2026

**Verdict. The order-49 connection and the stated lower bounds of three and six orbits survived review.** One missing rounding argument was filled and rechecked. A separate Codex reviewer examined the proof, raised that issue, and accepted its resolution after inspecting the new bound and implementation. This was an internal mathematical review with shared evidence. No external peer review has taken place.

## Scope of the conclusion

At the exact decimal mass fraction μ = 0.0009536838668553725, the calculations support a connected set of symmetric periodic solutions containing both the resonant L₂ planar orbit and the predicted full-period planar limit. Its Jacobi values include [−1.03857, 3.00764]. Earlier stages use connected crossings, so this conclusion leaves room for folds and other connected sets. There is no proof of a unique smooth path or a law over a mass interval.

The three-orbit count holds strictly between the two folds studied in Sections 1–4. The six-orbit count applies throughout [−0.973431, −0.973414]. Five of those six are on the verified connected set. The third entry of Figure 2 comes from the older trace. Its membership remains open.

## Findings and resolutions

**1. The grouped residual needed a rounding argument. Resolved.** Combining matrix products of equal degree before taking absolute values allows substantial cancellation. The original explanation did not track rounding through this step explicitly. The [supplemental derivation](ROUNDING.md) bounds the error by the absolute product majorant times a factor below 6.67 × 10⁻¹³, plus an absolute floor. A separate scalar accumulation uses a 10⁻¹⁰ guard and does not use the matrix library for this sum. All 322,285 component inequalities across 215 compensated panels passed. The maximum was 0.9899100564 against 0.99, a margin of about 0.00008994 in that test. The margin is dimensionless and is not a physical accuracy estimate.

**2. A fresh flow replay needs a precise description. Resolved.** The original check reintegrated a sample of 253 saved inputs. This review rebuilt both instrumented evaluators and independently reconstructed their input order. All 253 previously sampled and 510 additional outputs matched byte for byte. These 763 calculations cover every new main and auxiliary graph. The predictors and radii were held fixed. The continuation search and the older proof stages were not regenerated. Predictor provenance does not enter the fixed-point theorem once the polynomial and its tube have been verified.

**3. Decimal time bounds required an extra check. Resolved.** All 453 slider brackets have strict energy signs and ordered, disjoint times. For 25 of Figure 1's 243 entries, interpreting the printed upper bound as an exact decimal fell short of the broader interval evaluation by up to 1.90 × 10⁻¹⁴ time units. Recomputing the contracted solution radii on the same panels put every return inside its displayed bounds, with at least 5.91 × 10⁻¹³ to spare on those entries. The [outward-rounded companion CSV](../../data/return-times.csv) encloses even the broader bounds. The public figure and CSV both use these outward-rounded bounds. The compact check passes without tightening any of the 243 entries.

**4. The earlier reports describe successive stages.** The [initial planar neighborhood](../outer/METHOD.md) reached λ = 1/4096. The [extension](../advance/METHOD.md) reached λ = √1728/4096. The [later turn study](../climb/RESULTS.md) left two gaps that the [final connection](../finish49/RESULTS.md) closes. The reviewer withdrew the suspected conflict after checking ρ = λ² at both stages. The archived reports retain their historical conclusions.

## Independent comparisons

| Check | Result |
|---|---|
| Full-vector endpoint differences with rounding at each operation | 758 ordinary joins, largest inclusion ratio below 0.948703 |
| Integer interval projections at all five changes of section | All ten projections inside the receiving graphs, largest ratio below 0.373070 |
| Three-pass comparison over a common interior range | 278,053 overlapping box pairs, both adjacent time separations positive |
| Fixed-point arithmetic for the folds | Both curvature signs, extrema ordering, end comparisons and square-root coefficient confirmed |
| Six returns over the full narrow energy interval | Smallest separation above 0.00058791 normalized time units |
| Exact integer determinant of the reduced central matrices | Signs −, +, − at 913, original 914 and the refined crossing, respectively |

The distinctness argument uses equal nonzero vertical winding. Repetition changes the winding and time by the same factor. Different times at equal winding therefore distinguish geometric orbits even if some recorded returns are multiple traversals.

## Limits and reproducibility

The separate checks share the pinned OEL field, archived predictors and earlier interval certificates. The new residual test shares the inverse construction and derivative bounds. Earlier inventories and the symbolic field identity passed. We did not independently implement the full flow enclosure, repeat every earlier integration, or formally verify the compiler and libraries. The conclusions retain those assumptions.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
