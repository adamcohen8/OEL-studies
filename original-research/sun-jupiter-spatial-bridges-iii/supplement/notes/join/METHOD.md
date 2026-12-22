# Connecting the planar sections and distinguishing three returns

22 December 2026

## Model and prior results

We keep the exact normalized mass fraction μ = 0.0009536838668553725. The [shooting equations](../certify/PROOF.md) use the public OEL 1.0.0 rotating field, with the symbolic field comparison in inputs.py. The [earlier argument](../span/METHOD.md) specifies the compensated Taylor operations and the common section convention. This pass rechecked the archived field identity and prior manifests. The previous endpoint and middle proofs are inputs to this calculation.

For the planar approach take rows 0–71 of the original reverse trace followed by the refined planar trace starting at label 72. A fractional label supplies a linearly interpolated anchor, rounded to binary64 and regarded as a fixed point specifying a plane. It need not be a solution. At a normal d and anchors L and U the final shooting constraint is

    d·v = d·[(1−t)L + (1+t)U]/2,   −1 ≤ t ≤ 1.

The 1,498 physical variables comprise x, ż, ẏ, half-return time and 249 complete internal states. Initial y, z and ẋ vanish. Joining the 250 arcs and imposing final y = ẋ = z = 0 closes the full orbit by reversal. A dummy scalar with identity equation completes the existing implementation. A half-plane code following vertical position and velocity must have no unknown sign, start and end at 0, and accumulate 100 signed quadrant steps in the half return. Reflection gives winding magnitude 50 on the full return.

## Individual graphs and joins

Each retained panel has an eleven-degree Taylor polynomial in t, stored componentwise derivative tube r and archived flow bounds. Initial Chebyshev fits used either 12 sample corrections truncated through degree four or a direct five-sample fit. The predictors only supply guesses. The proof uses the same final flow evaluator at time order 19 and step control 0.041, followed by the same inverse and interval bounds for every panel. The saved replay needs no initial fits.

Specifically let c bound the preconditioned residual at the predictor and F bound the defect of the preconditioned derivative throughout r, entry by entry. The checker requires a positive u with every ratio (c + Fu)ᵢ/uᵢ below 0.99 and uᵢ/rᵢ below 0.99. This gives a unique zero in the small box and excludes a second zero inside the derivative tube by contraction in the u-weighted norm. The variation polynomial and the complex unit-disc bounds are as in the [earlier method](../long/METHOD.md). The argument assumes the documented directed error allowances, compiler behavior and correct evaluation of the OEL field and its derivatives.

The audit recomputes the residual, defect and winding checks. On common planes it requires the same normal and anchor and verifies that at least one endpoint enclosure lies inside the other derivative tube. All 1,498 entries participate. The following lists are sorted by increasing coordinate in the audit.

| Ordered lists | Start | End | Normal |
|---|---:|---:|---|
| launch, start, low, high | 43 | 60 | Coordinate ż |
| tip, back, exit, return | 60 | 73.875 | Weighted chord from 87 to 88 |
| rising, west, east, falling | 112 | 160 | Same chord |

The falling list contributes only the panels starting at or above 150.5. Trials with a broader uniform radius began to fail below that point. The east calculation reaches 150.5 with narrower tubes. No failed panel participates. The summary checks contiguous ordered coverage, unique filenames, bounds and attachment counts. It also tests the exact old end sections against the boundary panels through the checks in connect.py.

Two short auxiliary graphs cover the changes in section. Each uses t = −0.5 to intersect the left description and t = 0.5 to intersect the right. For each such point, interval projection computes the receiving parameter 2d·(v−L)/(d·(U−L))−1, encloses it strictly between −1 and 1 and tests every component against the receiving derivative tube. The numerical anchors in the two planes may select slightly different solutions.

* At 60 the successful auxiliary panel uses initial speed over 59.9921875–60.0078125. The earlier, wider trial using the chord failed containment. The accepted inclusion ratios are below 0.033 and 0.014.
* At 160 the auxiliary panel uses the chord over 159.875–160.125. The receiving panel on the right uses the reversed west normal of the earlier span. Both ratios are below 0.00053.

These tests attach the old graphs in order. Follow the scaled planar launch, endpoint extension, next sections, and previous connectors. Insert the two spans above at their common sections. The resulting connected set reaches the middle and the adjacent verified L₂-side section at after 556. The endpoint value and the after-556 value are read from outer/endpoint.json and advance/east-audit.json. The intermediate value property on a connected set gives the stated range of C. No global parametrization or primitive-period conclusion is needed.

## Fold and count

minimum.py reuses the interval derivative calculation. On the middle three quarters of a parameter disc, Cauchy's estimates give error bounds 4u and 32u on the first and second derivatives. The 123.875–123.96875 panel has a strict local maximum of full return time T. On the 124.4375–124.53125 panel the second derivatives of C and ż are positive over |t| ≤ 0.75. Opposite first derivative signs at each bracket give isolated minima. Their t intervals are disjoint, with C first. On this same central portion T is strictly decreasing.

At the minimum t₋ of C the coordinate

    w = (t−t₋) √((C(t)−C₋)/(t−t₋)²)

is analytic with positive first derivative. Subtract the times at opposite signs of w. The even powers cancel, giving coefficient 2|T′(t₋)|√(2/C″(t₋)) and a cubic remainder in w. No finite-range error estimate is needed for the count.

Use cut values L = −1.015055694 and H = −1.0146705. The three comparisons cover the open interval between the folds as follows.

1. Between L and H, use the arc from label 75 to 100, the arc from 110 through t = −0.375 on the minimum panel, and the arc from t = 0.25 on that panel through 159.5. Each pair of end levels strictly brackets the target interval. For every panel portion evaluate C and T on 256 subdivisions with outward arithmetic. Whenever C rectangles overlap, compare the lower time of the earlier pass with the upper time of the next pass. The sweep keeps the worst active time in a heap for each pass and removes expired heads. It tests each possible overlap at its later starting energy, including equal endpoints. Both minima are positive. Repeating at 383 subdivisions gives the same signs. Direct enumeration with 197 subdivisions compares all intersecting pairs without heaps. The three computations share the same flow bounds.
2. Between C₋ and L, both ends t = ±0.75 lie above L. Strict convexity of C and strict decrease of T on that portion give two different times for C strictly above C₋. The earlier arc 75–75.5 covers the entire range and its return times exceed both by more than 0.00130.
3. Between H and C₊ use the [preceding pair proof](../../evidence/span/pair.json) and the earlier maximum panel. The arc 157–159.5 brackets this range and its return times lie more than 0.00165 below those of the pair. At either fold the separate arc stays separated from the coalesced orbit.

A repeated return on one geometric orbit multiplies time and nonzero winding by the same positive integer. With the same winding magnitude, the strict time inequalities exclude phase shifts and differing cover counts of one orbit. These are lower bounds on the count, with no exclusion of other orbits.

The [example pair](../../evidence/join/example.json) and third bracket use opposite signs of C minus the exact decimal target. The 500-arc check inserts intermediate nodes, fixes C and applies the preceding high-precision flow recurrence with a floating sparse solve. It checks the close pair numerically. The 81 plotted levels use ordinary floating arithmetic only to propose brackets. Acceptance requires strict interval signs at both ends, a time enclosure across each bracket and ordered disjoint time intervals. The midpoint polylines illustrate the three passes. The continuous count uses the separate comparisons above.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
