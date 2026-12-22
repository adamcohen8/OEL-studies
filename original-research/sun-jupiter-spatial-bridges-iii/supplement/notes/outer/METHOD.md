# The planar limit and the outer sections of order 49

21 December 2026. All units are normalized. Use the [pinned field and symmetry convention](../certify/PROOF.md), the exact decimal mass fraction 0.0009536838668553725 and the [time enclosure and arithmetic assumptions](../wide/METHOD.md). The calculations concern symmetric periodic solutions of the point-mass circular restricted problem. They do not change the OEL simulator or run a new scenario.

## Removing the zero-amplitude degeneracy

Write λ for the initial vertical speed and ρ = λ². Set z = λZ and ż = λV. At the start Z = 0 and V = 1. The squared distance to primary i becomes

    (x + μ − i)² + y² + ρ Z².

The horizontal equations retain their form with these distances. The other two equations are Z′ = V and V′ = −[(1−μ)/r₀³ + μ/r₁³] Z. This follows by substitution for nonzero λ, then analytic extension. At ρ = 0 the horizontal system is planar and the vertical system is exactly its normal variation. The half-return conditions are y = ẋ = Z = 0. For λ ≠ 0, multiplying the two vertical coordinates of every node by λ recovers the original problem. The two signs are mirror images.

setup.py generates scaled.cpp from the earlier second.cpp. In the squared distances it multiplies the vertical product by a supplied polynomial ρ, in both the rough time box and the Taylor coefficients. This polynomial is fixed during state differentiation. Only the step proposal ignores vertical motion. The acceptance checks include all six variables. The half-plane checks also cover (x + μ − i,y) for both primaries throughout each accepted step.

collar.py imposes V₀ = 1 and a decoupled dummy zero in the last two equations of the square system. There are 250 arcs in the half-period. The first archived positive-speed solution supplies a guess after division of both vertical coordinates. Two predictor corrections are followed by new integrations at time order 22. The proof uses the final predictor, its tube and the recorded enclosures only. For ρ = 2⁻ⁿ t, |t| ≤ 1 in the complex plane, the degree-five predictor and quadratic approximate inverse use the earlier bounds. As before, the matrix F bounds the defect of the preconditioned derivative in absolute value. A positive vector u below the integration radii satisfies cost + Fu < 0.99u. The contraction gives a holomorphic graph, real on the real axis, unique inside the derivative box. The approximate inverse is invertible because the preconditioned derivative differs from the identity by a contraction.

Two discs are checked. The larger (n = 24) reaches λ = 1/4096. The smaller (n = 34) sharpens the central solution. Its zero-parameter box is inside the larger derivative box by a componentwise ratio below 0.00088. Local uniqueness identifies the two germs. The physical planar orbit uses z = ż = 0. The vertical phase count there is for the variation.

## Winding and primitive period

On the larger disc each half-period has signed quarter-turn counts +100 in (V,Z) and −200 in each horizontal projection. The sign of one coordinate stays strict throughout each substep. Consecutive signed half-planes intersect at their common time, and the positive horizontal half-plane starts and finishes each count on its axis by the boundary conditions. Reversal doubles the counts. The horizontal projections have winding −100 on the full family, including the plane. The spatial vertical count is 50.

Any repetition multiplicity must divide 100. If even, T/2 is a period, so reflection of y about zero time implies y(T/4) = 0. If divisible by five then y(T/5) = 0. Nodes 125 and 100 respectively exclude both equalities across the full interval. This proves primitivity there. It makes no primitivity claim for the distant extensions.

## Branch direction and vertical stability

endpoint.py uses interval arithmetic and outward conversion of reported bounds. At the initial section,

    C = x² + 2(1−μ)/(x+μ) + 2μ/(x+μ−1) − vy² − ρ.

Cauchy's estimate bounds the first Taylor coefficient error of each solved variable by its u component. Divide by the disc scale to differentiate in ρ. On the larger disc the derivative error in t is bounded by u/(1−r) for 0 ≤ t ≤ r, with r corresponding to λ = 0.00024. The remaining interval through 1/4096 has C strictly above the planar endpoint by direct interval evaluation.

For the planar orbit only, write the vertical half-return matrix as H = [[a,b],[c,d]]. Its determinant is one by the scalar vertical equation with no first derivative term. At the solution b = 0 exactly by the normalized terminal equation. The interval matrix product uses the two vertical columns and rows at t = 0, with all derivative remainders retained. Multiplication in a balanced tree reduces wrapping. It gives c < −116.73.

Holding ρ = 0, let the last physical residual Z(T/2) equal σ. The horizontal solution remains periodic and its vertical variation has b = σ. The same nonsingular shooting derivative J therefore parameterizes a local planar family in b. If P is the constant term of the approximate inverse, the derivative w solves Jw = e, where e selects that terminal residual. With |I − PJ| ≤ F the test |Pe| + Fr < 0.999r gives |w − Pe| ≤ Fr. Substituting these component intervals yields dC/db > 0.00830. Thus C is also a valid local parameter.

For R = diag(−1,1) the full vertical return is R H⁻¹ R H. Its trace is 2 + 4bc. At the critical orbit the trace equals two and the lower left entry 2ac is nonzero. Differentiation along the planar family gives

    d(trace)/dC = 4c / (dC/db).

This derivative is strictly negative. For sufficiently small negative C offsets the vertical pair is real and reciprocal. For sufficiently small positive offsets it is a conjugate pair on the unit circle. This describes the linear vertical block of the planar orbit alone. No full stability or nonlinear stability conclusion follows.

## Extending the previous connected set

The previous proof ends on the two terminal sections. For each, border.py checks equality of the reference, R and b against the original seed and reconstructs the full incoming enclosure from the prior component error plus rounding. The stored decimal magnitude of the second coordinate is used exactly. The new coordinate pairs are (h(t)+y,u) on the planar side and (h(t)+y,−u) on the L₂ side. Here u varies affinely over each listed interval, h is a saved quadratic and y denotes a transverse offset.

verify.py checks the exact common second coordinate, incoming first coordinate, full state inclusion, opposite strict signs along the sides, both end derivatives and the winding count in every tube. The [connected crossing argument](../extend/PROOF.md) and uniqueness on the end faces join the panels. Interior folds remain possible. The two sets attach to the existing middle. Neither attaches to a newly verified endpoint in this calculation.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
