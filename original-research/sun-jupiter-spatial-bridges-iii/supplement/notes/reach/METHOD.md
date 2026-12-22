# Checking the order 49 planar approach

The [pinned equations](../certify/PROOF.md), [flow enclosures](../wide/METHOD.md), [ordinary continuation](../long/METHOD.md), [scaled equations](../outer/METHOD.md) and [previous extensions](../advance/METHOD.md) supply the earlier results and arithmetic assumptions. We use the exact decimal mass fraction 0.0009536838668553725. No physical scenario or OEL product source changes here.

## The three chains

Each interval in the input lists specifies a panel. Its labels select exact binary64 section anchors by interpolation in a numerical archive. They measure neither arclength nor time. The solution vector has 1,498 coordinates, comprising x, initial vertical velocity, initial tangential velocity, half-return time and 249 intermediate states of six components each. Each of 250 arcs starts from its own node. Regular sections append one decoupled zero variable for compatibility with the lifted equations.

* Forward and plus fix initial vertical velocity. The prior scaled solution ends at λ = √1728/4096. The attachment multiplies the initial vertical velocity and all interior vertical positions and velocities by λ, increasing the error bounds for evaluation and scaling. Projection into panel 27.5–27.625 lands at t ≈ −0.659563 with full inclusion ratio below 0.0055. Only the portion from there onward is needed.
* West and belt continue the same section normal used in the previous middle chain. The reversed planar archive maps a label a to planar member 431 − a. The first join uses the verified panel ending at 273. The new endpoint is at 321.
* Axis, turn and exit follow the refined trace through the bend. Here a label a means planar member a − 72. The plane normal is the chord from labels 87 to 88, first weighted and normalized, then multiplied again by the coordinate weights. This chain is separate from the two above. The old archive and refined trace share entries 72 and 73. After that the labels refer to different paths.

The audit checks every panel and the join test compares adjacent full solutions on identical planes. The end predictions include a roundoff allowance of 4 × 10⁻¹⁵ times the sum of absolute coefficients plus 10⁻²⁰. At least one solution enclosure must lie inside the other's derivative tube with maximum component ratio below 0.999. The vertical half-plane labels advance 100 signed quarter turns on the half-return. Reversal gives winding 50.

## Parameter and time bounds

The degree-seven verifier uses degree-three first variations, time order 18 and step control 0.043. The degree-eleven extension uses degree-five first variations, time order 19 and step control 0.041. The latter increases the relative convolution allowance to 8 × 10⁻¹⁵. The smoothed predictor drops noisy coefficients above degree four before preliminary corrections on the bend. All final residual and derivative tests use the full stored polynomial and a new enclosure.

For the higher degree, write J(t) as a polynomial through degree five plus an enclosed remainder. Compute a cubic approximate inverse P(t) by successively cancelling low powers. The bound accumulates absolute coefficients of I − PJ through degree eight, adds the product of the absolute inverse bound with the derivative remainder, and carries the earlier matrix arithmetic guards. Denote the resulting nonnegative matrix by F and the absolute preconditioned residual by c. The test requires positive component bounds u with c + Fu < 0.99u and u < 0.99rad. This gives a solution in the smaller box, unique throughout the larger derivative tube for each parameter. The complex unit disc bound supplies analyticity for the derivative test below.

## Local sections through the bend

The basis fixes R, b, a reference vector v₀, a center c and a positive scale s as exact binary64 inputs. The first three come from the earlier chart for sj-49, the last two from its turn calculation. The first row of R uses the old weighted chord between members 74 and 75. For the 1,497 shooting equations G, the lifted system solves

    G(v) = b E
    R(v − v₀) = c + s (X,Y).

The physical shooting equations hold at E = 0. The section coordinates X and Y describe whole orbits. Three one-dimensional solves use (1.5t, 1.5t), (2t, 0) and (0, 2t), with |t| ≤ 1. All three solutions agree at the center by box inclusion. The residual E exceeds 3.02 × 10⁻¹⁰ on each tested axis tube. No claim is made about other solutions outside those tubes.

Isolation on each signed half-diagonal uses r = |t|. Interval subdivision proves E positive up to 0.5 and negative from 0.875 through 1. Between those values the derivative with respect to r is negative, including 8u for the E component's Cauchy derivative error. Hence each half contains exactly one zero in this solution tube. Shorter diagonal intervals bracket each zero again and put every component at the new bracket inside the original uniqueness tube. The maximum ratio is under 0.00035. This also reduces the derivative uncertainty needed for the determinant test.

The refined chain has X < 0 and Y < 0 on every panel. On panel 89–89.5 the quantity X − Y changes sign. The bracketed state, including E = 0, lies inside the diagonal uniqueness tube at t = X/1.5 with maximum component ratio below 0.266. Thus the refined chain actually contains the negative root. The numerical check inserts midpoint states and corrects a 500-arc solve on the same diagonal using 216-bit time evaluations and a binary64 linear solve. The shared coordinates are the original 1,498 entries. This checks consistency with the enclosures and does not independently prove existence.

## Comparing orientations

Use the same final row R₁, the first row of R, in the square bordered matrix with rows DG and R₁. The old endpoints solve the exact equations on parallel planes through the old samples. The solutions lie within 1.30 × 10⁻⁹ and 8.44 × 10⁻¹⁰ of the stored coordinates in maximum norm. Full derivative enclosures give determinant signs + and −. A continuous path between them on which this square matrix is everywhere nonsingular would preserve the sign, so any connection has to lose regularity in this section somewhere.

For the two new roots, take the lifted Jacobian with columns (v,E) and rows ordered as G − bE, R₁, R₂. The bottom-right cofactor is exactly the determinant under test. Its sign equals the sign of the lifted determinant times that of the final diagonal entry of its inverse. Both lifted determinants are positive. The inverse entries are respectively above 2.19 × 10⁻⁶ and below −2.22 × 10⁻⁶. These final signs use the narrow intervals. The original broad intervals alone gave an inconclusive bound.

For each sign test let A be the central assembled matrix, P its numerical inverse and WU the product of the permuted unit lower and upper factors from numerical LU. Bound the row sums of |I − PA| plus |P| times the derivative uncertainties and the residual |WU − A|. The latter includes 2 × 10⁻¹² times the absolute product and matrix magnitudes. A separate 10⁻¹¹ product allowance covers the inverse defect calculation. Bounds below 0.455 at the samples and 0.00032 for the lifted matrices put both the true derivative and WU in the same convex set of invertible matrices. The sign therefore follows from permutation parity and the signs of the upper diagonal. For the inverse entry let y be the last column of P, and F bound |I − PJ| for the true lifted derivative J over the whole bracket. The code verifies F(|y| + h) < h componentwise for a positive h. The true last column is within h of y. Matching local orientations says nothing by itself about global connectivity.

## Three orbits at common Jacobi constant

For the new third passage take all 13 outer west panels, the next 111 panels in advance and the 72 new panels from the middle. The first and last enclosures straddle the entire target interval. Connectivity and continuity therefore give existence at every level, including possible folds. The first two passages were already separated by more than 0.00284 in full return time across a slightly wider interval.

The time comparison uses outward interval operations on the initial variables and half-return times, with the full derivative tube radii. For each bin take the smallest third-passage time lower bound and subtract the largest first-passage upper bound on all overlapping energy enclosures. Near the upper limit, panels whose enclosing energy intervals miss the entire grid are excluded before subdivision. A coarse comparison there could not establish separation. The two final grids overlap around 0.96.

| Jacobi range | Panel subdivisions | Bin width | Bins | Lower bound on third minus first |
|---|---:|---:|---:|---:|
| −0.9925 to 0.96 | 1,024 | 2⁻¹⁹ | 1,023,675 | 3.82 × 10⁻⁷ |
| 0.96 to 0.963 | 16,384 | 2⁻²⁴ | 50,335 | 3.97 × 10⁻⁸ |

A second comparison sorts the intervals by their lower Jacobi endpoints, maintains both extrema over active intervals and removes expired extrema before comparing. It uses different subdivisions and slightly wider ranges. The resulting lower bounds exceed 8.82 × 10⁻⁷ and 4.70 × 10⁻⁸. Both comparisons use the same underlying solution enclosures. If two solutions describe the same geometric orbit, their equal nonzero winding forces equal repetition counts and thus equal return times. Strict time separation distinguishes all three.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
