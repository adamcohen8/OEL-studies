# The L₂ mesh transfer and the turn at forward step 914

22 December 2026

## Inputs and proof standard

This continues the [planar connection](../join/METHOD.md), [original shooting equations](../certify/PROOF.md) and [scaled L₂ proof](../advance/METHOD.md). We keep the same normalized Sun–Jupiter mass fraction μ = 0.0009536838668553725 as an exact decimal, field, axial phase, reversal and arithmetic assumptions. The symbolic comparison with the public OEL 1.0.0 field and previous manifests were checked again. No new simulation scenario or change to OEL was necessary.

Every archive member defines a section. We never assume that the stored state itself is periodic. The variables are initial x, vertical velocity, y velocity, half-return time H and all six state components at every interior node. The same compensated Taylor evaluator and [family graph argument](../span/METHOD.md) apply. A degree-11 predictor in t is checked on the closed unit disk, with time order 19 and step control 0.041. The local copy lowers the half-time floor from 140 to 100 to cover the departure, permits componentwise starting radii and allows more predictor corrections. Final interval tests are unchanged. The fixed dummy coordinate is zero. Each full return has winding magnitude 50 by the half-plane labels.

At every common section, one complete endpoint enclosure has to lie strictly inside the other derivative tube. The bend check differences the two constant terms before adding the signed tails, charging 10⁻¹⁴ times the absolute difference and tail sums, plus 10⁻²⁵ and final relative padding. This avoids charging the value of H itself when subtracting nearly equal constants. At the two ends of the bend we also use interval evaluation directly, including the starting comparison for the overlapping five-panel calculation. Every fitted section interval is checked again from saved flow outputs. Exploratory solves and failed panels supply no evidence.

## From 245 arcs to 250

The departure parameter is ρ = 1728 / 2²⁴. We rechecked the last scaled panel from 1708 to 1728, enclosed its solution at t = 1 and restored physical z and ż at each node by multiplication by √ρ. The exact starting vertical speed is √ρ. Starting y, z and x velocity equal zero.

For each desired interior node j = 1,…,249, divide 245j by 250 with quotient k and remainder r. Node k on the old mesh occurs at kH/245. The desired time is later by rH/(245·250). Four remainders vanish, so those nodes are already available. For the other 245 nodes the transfer passes rH/245 as the time argument of the existing evaluator, which divides by 250. We take the *full* state uncertainty, including input uncertainty, from output field 14 (zero based), adding the low constant and checking that all nonconstant coefficients vanish. These short flows use order 21 and step control 0.033. The original flow between old nodes supplies the common trajectory and the new enclosures locate that trajectory on the finer mesh.

Project the resulting 1,498-dimensional interval vector onto the initial-speed section of the forward 11–12 graph. The normalized coordinate is inside (0.33176, 0.33177). The largest inclusion ratio is below 0.110. Thus the endpoint and the graph contain the same periodic solution. The remainder of this arm reaches section 37.

## Toward the bend from the middle

Use r = 556 − j for the archived after member j. This r is a section label, independent of the mesh remainder above. The inherited middle chain ends at r = 0. We compare its 19.75–20 graph directly with r = 0–1 using the identical signed plane and anchor. The common-plane test gives a ratio below 0.091.

The regular graphs use the old east normal up to 24, weighted chords at 55, 240 and 500 across the runs 24–128, 128–444 and 444–537, and the reversed diagonal normal over 537–556. At 42 and 551 the normal does not change. At 24, 128, 444 and 537 a short auxiliary graph spans the switch. For new normal d and anchors L and U, project both endpoint enclosures v by

    t = 2 d·(v − L) / (d·(U − L)) − 1.

For both projections require |t| < 1/2, a strict inclusion in the receiving tube in every component, and positive derivative on the old normal throughout the central half of the new panel. For that derivative the correction bound is twice its component radius by Cauchy's estimate. At 444 a direct wide-tube trial failed. Replacing the final eight-label predictor by two four-label predictors allowed the switch to be checked in a narrower tube. All listed anchors and normals are exact binary64 inputs.

## Which path crosses the old section?

The original refined archive runs from the exact anchor at forward member 913 to an anchor shared with after member 0 at its index 77. Fix the diagonal normal d = R₂ − R₁ of the older two-coordinate calculation, stored as binary64 numbers in normal.npy. The proof only uses this fixed vector. Its construction is unnecessary for replay. The 102-panel bend chain starts from the center of this archive and proceeds in both directions. Re-expanding a nearby predictor or solving for samples only determines the initial polynomial. Strict contraction, winding and common-plane inclusions certify the graph. The after traversal uses −d. The reversed sign gives the same geometric plane, and the [endpoint boxes](../../evidence/climb/ends.json) are compared directly.

For the orientation check put d, with a common sign, in the last row of the physical 1,498-dimensional Jacobian. At t = 0 the stored derivative coefficients, low words and remainders bound the matrix of the exact solution. For the center matrix A, computed inverse P and computed permuted factors W,U, bound the nonnegative matrix

    |I − PA| + |P| (derivative uncertainty + |WU − A| + roundoff).

We allow 2 × 10⁻¹² times the absolute product and center terms for the LU residual and 10⁻¹¹ times the absolute center for preconditioning, with outward padding as in the previous checks. Multiplication on a positive vector gives a maximum weighted row ratio below one. Hence both matrices and their straight interpolant are invertible. The permutation and U diagonal give the exact determinant sign of the solution. The full panel contraction excludes a sign change along each regular graph. The initial and refined signs agree and differ from the old 914 sign. This excludes a single regular continuation on this coordinate through the old step. A connection elsewhere remains possible.

The exact plane through the old 914 anchor intersects the refined route in r = 554–555. Its [full return time](../../evidence/climb/comparison.json) differs from the corrected 914 result by more than 0.00094007588. This comparison fixes the shooting plane. It does not fix the Jacobi constant.

## Turning values and return count

For an analytic graph over |t| ≤ 1, the component error in the first derivative on |t| ≤ 3/4 is at most four times the uniform bound. For the second it is at most 32 times the bound. The derivative calculation uses the earlier interval chain rule, opposite derivative signs and signed curvature on the central subinterval of each panel. At 50.125–51.125 the bracket for the vertical-speed minimum lies strictly before that of the Jacobi minimum. The period derivative is positive at the latter. At 59.125–60.125 there is a period maximum. These are local conclusions, with no claim of exhaustive extrema. Applying the [same square-root expansion as on the planar side](../join/METHOD.md) to the new minimum gives 0.00348798 < K < 0.00363093 in the full-time separation K√(C−Cmin) + O((C−Cmin)³ᐟ²).

For the six-return test count.py uses the first five additional panels over refined indices 0–5, the reverse panels 551–556, three panels from 914 to 914.375 on the old trace, and three archived panels covered by the earlier two and three proofs. The latter are the panels at 205.25–205.5, 124.875–124.9375 and 305–306 in their respective archives. Exact paths and endpoint signs are in [six.json](../../evidence/climb/six.json). The overlapping five-panel calculation attaches at the forward 913 section. The 551–556 graphs attach at the other end of the turn and to the previous middle. The three old-trace panels have no such connection established.

The two end values for each of the six stretches strictly bracket [−0.973431, −0.973414]. Continuity guarantees existence at each level. For every retained panel, evaluate both C and full time on 128 equal closed subintervals using 45-decimal-digit interval arithmetic and the larger derivative tube radii. Discard only boxes whose C bounds miss the entire requested range. On each stretch take the hull of the remaining time bounds. The six hulls are pairwise disjoint. Because the vertical winding is the same nonzero number, two returns on one orbit would require the same repetition count and therefore the same time. This argument includes phase shifts. It gives a lower bound on the count.

The [slider data](../../data/six-returns.csv) use strict sign brackets at 35 exact decimals. The last displayed digits of the lower and upper bounds are rounded outward. For C = −0.973425 the 500-arc numerical check inserts a node halfway along each initial arc and solves all shooting equations with the energy constraint. The first-order solves use binary64 and the time evaluator uses 216-bit arithmetic. The comparison checks numerical consistency and shares the same equations.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
