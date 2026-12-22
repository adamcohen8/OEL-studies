# Verification of the planar bend and the Jacobi fold

Use the [pinned symmetric shooting problem](../certify/PROOF.md), [time recurrence](../wide/METHOD.md), [continuation inequalities](../long/METHOD.md) and [previous planar calculation](../reach/METHOD.md) at the exact decimal μ = 0.0009536838668553725. The same OEL field, arithmetic assumptions and normalization apply. There are 250 arcs per half-return and 1,498 shooting variables. All return times below are full returns.

## Following the sections

The archive combines original entries 0–71 with the refined planar trace starting at label 72. Entries 72 and 73 match the original trace. The first chain fixes initial vertical speed. The bend chain uses the previous weighted chord between labels 87 and 88. The middle extension reverses the previous west label convention and normal together. Its label 182 is planar member 110, the old west endpoint at 321. The old polynomial is evaluated at −t to reverse its orientation. All three chains retain their earlier section normals up to sign.

The audit recomputes every contraction inequality, section width, winding label and adjacent join. It uses the previous derivative tube for uniqueness and the smaller componentwise bound for existence. At least one full end box must lie strictly inside the other tube. Joins require equal section normals and anchors. The previous 34 intervals from 82 to 96.75 are retained by checked manifest and their first and last panels are recomputed from saved flows at the joins.

| Lists in increasing section order | Evaluator | Panels |
|---|---|---:|
| outward, depart | Original degree 11, compensated degree 11 | 28 |
| old, uphill, linkup | Compensated degree 11 | 27 |
| downstream, downhill | Original degree 7, compensated degree 11 | 30 |
| beyond, inward | Compensated degree 11, original degree 11 | 40 |
| upstream, covering 78–82 again | Original degree 7 | 29 |

The repeated chain attaches at both ends. Both descriptions are regular graphs over the same scalar section coordinate, so local uniqueness extends equality across their common interval. The additional 29 panels add no coverage.

The prior checks verify the field identity, earlier manifests and exact anchor identity against each original archive. The attachment calculation uses the earlier corrected solution near reverse member 74 and solves for the forward member 1881 on the plane through that sample with normal R₁ − R₂ from the earlier two-dimensional chart. The maximum changes from the archived states are below 1.29 × 10⁻⁹ and 5.33 × 10⁻⁹. The sample numbers identify starting guesses. The enclosed solutions are what enter the connection.

For a point v with component uncertainties and a receiving panel through L and U with normal d, project by

    t = 2 d·(v − L) / (d·(U − L)) − 1.

The denominator uses an 85-digit decimal center with 10⁻⁶⁵ allowance. The numerator and polynomial evaluations use 45-digit interval arithmetic. Require |t| < 1 and bound every coordinate relative to the receiving derivative tube. A short auxiliary panel across 74 contains the corrected reverse solution and joins the main chain at its own t = 0. The corrected forward solution projects directly into 105–106. All three ratios are below 0.004. This proves a continuous path through the earlier negative diagonal crossing. No claim is made about the old jumps ending at 75 or 1882.

## Tightening the first parameter coefficient

On short sections the interval error from repeated operations on the linear parameter term dominated the solution bound. The generator extends the previous compensated constant coefficient to the linear state coefficient. It leaves degree-five variations on the original arithmetic. Parameter degree is 11, time order 19 and the step control is 0.041. The predictor correction uses a sparse factorization of the constant term and triangular substitution through the parameter coefficients. Preliminary integrations only choose the predictor. The final flow enclosure, cubic inverse defect, residual, positivity and contraction tests are recomputed from scratch.

The added low word represents a correction to the first power of t. Addition uses an error-free two-sum of the leading words and a compensated renormalization. Multiplication uses two leading products, explicit fused multiply-add residuals, a two-sum residual and the four first-order low-word corrections. The low-word errors have allowances of 3 × 10⁻¹⁵ on addition and 3 × 10⁻¹⁴ on multiplication, plus absolute terms of order 10⁻²⁹ times the sum or 10⁻²⁸ times the product of coefficient magnitudes. Under the earlier binary64 assumptions the latter covers second-order rounding of the leading residuals. These constants are implementation guards, not measured uncertainties.

The remaining ordinary convolution terms keep the 8 × 10⁻¹⁵ product allowance, including all high-by-high products. Discarded powers and omitted products involving low words are charged in absolute value. Inversion and square root correct the linear term once and recompute the bounding residual. The low word enters the magnitude, scalar range, conversion to the variation polynomial and exported radius. The accepted degree-eleven bounds use the larger tube derivative test and the same thresholds as before.

As a separate diagnostic, compare.py used the original evaluator on six sets of identical polynomial inputs. The sums of absolute state coefficient changes, including the constant low word, were below 3% of the sum of both residual radii on every output row. Variation differences were below 10⁻⁸ of the corresponding sums. All half-plane strings agreed. This is an implementation check with shared source, not an independent rounding-error proof.

## Turning points and multiplicity

Two overlapping auxiliary graphs cover 105.75–106.25 and 107.75–108.25 in the same section direction as the main chain. The first graph overlaps panel 105–106 at its own t = −0.25 and panel 106–107 at t = 0.6875. The second graph overlaps 107.5–108 at t = −0.25. The maximum projection ratio is below 0.036. These tests use the same all-component inclusion as the old anchors.

For |t| ≤ 0.75, Cauchy's estimates bound the first and second derivatives of each analytic correction by 4u and 32u, where u is its uniform correction radius on the unit disc. Apply these bounds to the four leading components. With a = x + μ, b = a − 1 and w the initial vertical velocity, the initial Jacobi constant is

    C = x² + 2(1 − μ)/a + 2μ/b − w² − vy².

The interval derivative tests apply the chain rule twice. A strict curvature sign over the central interval and opposite first-derivative signs at the bracket ends isolate one stationary point of each specified quantity on its tested interval. They give no count outside those intervals. The two maxima are separated on the first graph. At the C maximum the return-time derivative is strictly negative. The T minimum on the second graph occurs later in the common section coordinate.

The comparison splits the proof at C₀ = −1.014660676. The initial and final C bounds at labels 96.75 and 112 both lie below −1.0146705. On the graph around 106, C at t = 0.1875 and 0.625 exceeds C₀. Follow the first path to 0.1875 via the overlap at −0.25 and the second path backward to 0.625 via the overlap at 0.6875. Both reach every target level up to C₀ by continuity. The comparison enlarges these paths slightly to cover the projection uncertainties. For each panel portion, 256 subintervals bound C and T with outward operations. An ordered sweep of all 8,192 rectangles bounds the first time minus the second at common C below by more than 2.35 × 10⁻⁷. Both returns have vertical winding 50, which forces equal repetition counts on any single geometric orbit. The strictly different returns therefore represent distinct orbits.

On the auxiliary graph around 106, both endpoints of [−0.75,0.75] lie below C₀. Strict concavity of C and strict decrease of T supply two distinct returns for every C from C₀ up to the open maximum C★. At its unique stationary parameter t★, introduce the local analytic coordinate

    u = (t − t★) √((C★ − C(t))/(t − t★)²).

Its derivative at t★ is √(−C″(t★)/2), which is positive. Subtracting the times at opposite values of u cancels all even Taylor terms. The leading coefficient of √(C★ − C) is therefore 2|T′(t★)|√(2/−C″(t★)). [Interval evaluation](../../evidence/span/pair.json) bounds this coefficient. The next term has order (C★ − C)^(3/2). No explicit finite-range error bound is claimed for the expansion.

The example brackets the two roots for the exact decimal −1.0146606755. The finer mesh inserts intermediate nodes and imposes that same C directly on each 500-arc solve. It uses the earlier 216-bit time recurrence and a binary64 sparse linear solve. Both corrected initial triples and return times lie inside their respective 250-arc enclosures.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
