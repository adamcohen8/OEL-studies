# Connecting the outgoing central turn to the second bend

21 December 2026

## Equations and earlier results

The [original local proof](../certify/PROOF.md) specifies the normalized field, mass, reversal symmetry, shooting residuals and arithmetic assumptions. The [first extension](../extend/PROOF.md) gives the connected crossing argument. The [middle calculation](../middle/METHOD.md) supplies the two starting roots. The [previous verification method](../wide/METHOD.md) gives the time recurrence, analytic dependence, fixed point inequalities and winding test. The [first gap](../gap/METHOD.md) explains the change of section. Those arguments and their implementation assumptions apply here.

We study zeros of the same pinned OEL field with the exact decimal mass fraction 0.0009536838668553725. This is a mathematical continuation study. No scenario or product code changed. The section labels refer to the numerical archive. They are neither times nor equally spaced arclength coordinates.

## End sections

origins.py recovers the earlier turn and east roots, both on face 3. In the previous notation p = R(v − reference), where v includes the initial free variables, half-period and 249 interior nodes. The two outgoing chains use these maps, with u affine in t over each input interval and h a stored quadratic.

| Region | Coordinates p | u at entry and exit | Half-width of y |
|---|---|---|---|
| Outgoing central turn | (h(t) + y − 2u, h(t) + y) | 0.0000002 to 0.000110 | 1.25 × 10⁻⁸ |
| Second bend side | (u, h(t) + y) | 0.0000203256673 to 0.000770 | 2 × 10⁻⁸ |

The earlier turn face fixes (p₂ − p₁)/2 and the earlier east face fixes p₁. The new formulas preserve those exact values. In each of 13 turn and six east rectangles we recheck the full tube, the signs along both sides, both end-face derivatives, incoming projection and component inclusion. This gives a connected crossing with unique end zeros, allowing possible interior folds. setup.py builds the checkers from the earlier code. The explicit lower test on the half-period changes from 155 to 140 because the branch reaches half-periods near 147. Strict positivity, integration bounds, contraction, inclusion and phase tests still apply.

## Joining regular sections

road.py specifies the route. Within each group the section normal is the normalized weighted archive chord starting at the listed index, multiplied componentwise by the weights. We use normals 186, 204, 265, 340 and 409 in that order. The half-period and all state coordinates enter the tests. Each regular panel solves the shooting equations plus a fixed hyperplane equation and the decoupled dummy equation. The panel predictor and derivative tube are checked throughout the complex unit disc. The derivative bound gives uniqueness in the larger tube as well as a solution in the smaller correction box.

verify.py tests both directions of inclusion on ordinary common planes. It uses the full difference between the two polynomial end predictions, componentwise uncertainty and an added 1.5 × 10⁻¹² for evaluation roundoff. A ratio below 0.999 in one direction suffices. A separately enclosed point on a shared plane may be used if both direct bounds are too loose. The two outer roots project strictly inside the regular panels 176.75–177 and 415.75–415.875. Only the portions between those attachments are needed for the connection.

At 189, 221, 310 and 370 solve one point on the old normal and prove inclusion in the final panel using that normal. For a point x and a target panel through L and R with normal d, the target parameter is

    t = 2 d·(x−L) / (d·(R−L)) − 1.

We check the denominator, bound t using the point error with 85-digit decimal center products, and use the sum of absolute derivative coefficients to cover the change in prediction. At each switch the entire projected point lies inside the new uniqueness box. The projected derivative along the new panel on the old normal is strictly positive on the central half-disc's real diameter. This test uses Cauchy's estimate on the correction and signed leading coefficients. It rules out reversal at the switch. A common archive label alone would give no such guarantee.

Every tube has an open vertical half-plane label on each time substep, with 100 signed quarter-turns per half-period. Symmetric reversal gives a full return with winding 50. This argument requires no assumption about the shortest period.

## Polynomial bounds

The regular calculation uses two orders. The first uses degree five in the family parameter and degree two for the variational columns, with time order 19 and control .034. The higher-order version uses degrees seven and three, with time order 18 and control .043. The latter raises the allowance on mixed coefficient products to 5 × 10⁻¹⁵. It retains the same time recurrence and inclusion proof. Lower-order exploratory computations can recenter the predictors. Every stored enclosure is recomputed with its final order and radius.

For derivative polynomial M + Lt + Nt² + Wt³ and trial inverse P + Qt + St², the three high-degree products in the defect are QN + SL + PW, SN + QW and SW. Sum their absolute values after signed combination, the degree zero through two bounds from the previous calculation, the absolute inverse times the derivative remainder and the absolute product padding. The contraction test uses both the full derivative defect and displacement, requiring a ratio below 0.99 and correction radii below 0.99 times the input radii. No assumption about accuracy of the inverse approximation is needed.

## Two orbits at the same Jacobi constant

Take the first connected stretch from the west root near 2 through the previous connection to the section 145 root. Take the second from the outgoing central turn root through section 300. These subcontinua each cover the target range by their certified endpoint Jacobi values and continuity. This reasoning does not require monotonicity of C.

double.py bounds C and twice the half-period in each of 128 subdivisions of every participating panel, including the bordered tubes. It uses the stored derivative radii, which dominate the correction radii. On the symmetry section with x + μ > 1 the formula is

    C = x² + 2(1−μ)/(x+μ) + 2μ/(x+μ−1) − vy² − vz².

Every elementary interval operation rounds outward by one binary64 step. The mass bracket is checked against the exact decimal. Polynomial evaluation uses interval Horner arithmetic. We sort each C enclosure into **every** intersected bin using a common search rule for both endpoints. The grid spans −65045/65536 to 63113/65536, with spacing 1/65536. The reported interval lies strictly inside those boundaries. All interior bins must have finite bounds on both sides. For every bin subtract the largest second-stretch return time upper bound from the smallest first-stretch lower bound, rounding down. A strictly positive minimum separates the two sets at every common C in the target interval, even if some levels occur repeatedly on a stretch.

If two solutions described the same geometric periodic orbit, both returns would be integer multiples of its primitive period. Their winding numbers would be the corresponding multiples of its integer winding. Equal nonzero winding therefore forces equal return times. The strict time separation proves that the solutions are distinct. It does not establish exactly two solutions or their stability.

## The zero level

zeros.py checks narrow panels inside the previous 67–68 and new 262–264 panels. It brackets C = 0 by strict opposite signs at dyadic parameters, evaluates the states and full times over the entire root brackets and projects each box back into its original panel. mpcheck.py then doubles the shooting mesh, inserts midpoint nodes, uses the earlier 216-bit flow evaluator at order 26 and enforces C = 0 as the last scalar equation. The 500-arc numerical correction uses the same model and the interval results as seeds. The resulting states and periods must lie within all four enclosures for each root. That numerical comparison is a consistency test, not an independent certification.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
