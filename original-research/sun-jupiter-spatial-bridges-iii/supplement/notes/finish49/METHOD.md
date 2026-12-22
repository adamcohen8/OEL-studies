# Joining the order-49 family on the L₂ side

22 December 2026

## Scope and starting data

The calculation uses the normalized point-mass circular restricted three-body problem at exactly μ = 0.0009536838668553725. We use the OEL field identity, [symmetric shooting equations](../certify/PROOF.md), [time integration](../wide/METHOD.md), [graph inequalities](../long/METHOD.md), [linear compensation](../span/METHOD.md) and [previous joins](../climb/METHOD.md). The model, axial phase convention and unit of time are unchanged. This is a mathematical calculation with the pinned field. It adds no simulation scenario.

The inputs from earlier stages are the [L₂ resonant planar limit](../../evidence/advance/primitive.json), the departure and change of mesh, the chain through forward section 37, four short graphs from 192 to 193, and the refined route starting at 913. The last route connects through the middle to the [other planar limit](../join/RESULTS.md). Those earlier certificates remain necessary. Their dated reports describe the gaps at the time of each calculation.

## What an interval certifies

A label specifies a vector in the archived, 1,498-dimensional shooting coordinates. These are initial x, vertical velocity, y velocity, half-return time H and 249 intermediate six-component states. We treat the binary64 values returned by the anchor interpolation and the fixed normal d as exact dyadic inputs. For endpoints L and R the last physical equation is

    d · (v − (L+R)/2 − t(R−L)/2) = 0,   −1 ≤ t ≤ 1.

The solver appends a dummy scalar fixed to zero. Archive points supply sections and guesses. No step assumes they are exact periodic solutions. The exact dyadic labels in each JSON list specify the calculation. Rounded filenames only locate the saved data. The aggregate checks distinct files, hashes, adjacency, section order, terminal labels and all expected interfaces.

Both ordinary and compensated panels use a degree-11 predictor, degree-five variational polynomials, a cubic inverse predictor, 250 arcs per half return, order 19 in time and step control 0.041. A predictor translated from a previous interval and a small number of Newton corrections reduce preparation cost. Radius and width adaptation affect only the choice of trial. Saved data consist of the final predictor, the tube radii and the raw output of the bounding integration. Earlier iterations and failed trials are excluded.

Let c bound the preconditioned defect, F bound the derivative of the preconditioned fixed-point map on the componentwise tube of radii r, and u be positive. For each row we check

    (c + F u)ᵢ / uᵢ < 0.99,    uᵢ / rᵢ < 0.99.

These are uniform polynomial-norm bounds on the unit disk. The first inequality gives both invariance on the smaller tube and contraction in a weighted norm. The derivative bound gives uniqueness among roots in the larger tube. The earlier shooting argument supplies the symmetric full orbit. The enclosure labels start and finish in half-plane 0, successive labels move by at most one quarter turn, and the signed sum is 100 quarter turns over the half return. Reversal gives vertical winding magnitude 50. The planar endpoints themselves have vanishing vertical phase coordinates.

## Reducing overestimation near section 158

Two terms in the bound were especially costly at the most sensitive sections.

1. In the degree-11 state calculation, retain a second binary64 word for the coefficient of t² in addition to those for 1 and t. The generator starts from the earlier linear evaluator. The degree-five variations keep their original arithmetic.
2. For the residual U(t) and cubic approximate inverse P(t), form each coefficient of P(t)U(t) by summing the products PᵢUⱼ with the same i+j. Take absolute values after this sum. The bound for matrix product roundoff continues to use the sum of absolute inverse coefficients times the sum of absolute residual coefficients with the existing factor 10⁻⁹. Thus the new cancellation affects the central value only. All compensated intervals, including the ones originally found with the larger estimate, are checked with this formula.

For the extra quadratic word, addition uses TwoSum followed by renormalization. Multiplication uses three leading products, their explicit fused multiply-add residuals, two summation residuals and six leading-by-low terms of total degree two. A product of two low words is always charged to the error. Denote the sum of the absolute low words by ℓ and the polynomial magnitude by M. The source allows 3 × 10⁻¹⁵ times the two low magnitudes and the computed correction in quadratic addition, with 10⁻²⁹ times the sum of the operand magnitudes. In multiplication it allows

    5 × 10⁻¹⁴ (ℓₓ Mᵧ + ℓᵧ Mₓ) + 2 × 10⁻²⁸ Mₓ Mᵧ + ℓₓ ℓᵧ.

Under the inherited round-to-nearest assumptions, with unit roundoff 2⁻⁵³, the three product residuals total at most one unit times the absolute products. The two TwoSum errors total at most three units times that same bound. Accumulating these residuals and the low products through fewer than 20 rounded operations gives bounds below the displayed allowances. Renormalization uses another TwoSum. For powers three and above the ordinary convolution retains the 8 × 10⁻¹⁵ guard. Its magnitude majorant covers each high-word pair of total degree at least three, including degrees one times two in both orders. All discarded high powers are charged separately. The omitted corrections of degrees zero, one and two multiply tails starting at degrees three, two and one respectively. Magnitudes, negation, scalar ranges, conversion to the variation polynomial and exported radii all include the extra word. The inherited tiny absolute floors cover underflow.

The reciprocal and square root use residual correction followed by recomputation of the bounding residual. For an additional check, guard.py instruments both evaluators with an assertion that the lower bound used for the square-root denominator still holds after the coefficient corrections. guard_check.py compares the entire resulting output string with the saved flow output. The comparison against the older evaluator on four identical inputs checks half-plane strings and coefficient differences relative to the sum of both enclosure radii. Its ratio field gives the old sum of state radii divided by the new sum. These are implementation diagnostics with shared source.

## Joins and changes of section

Within each list the audit checks both the graphs and every shared section using the constant-first difference. The endpoint enclosure from at least one side must lie strictly inside the other derivative tube in every component. The accepted maximum ratio is below 0.999. At list boundaries on the same normal, connect.py additionally evaluates both endpoint polynomials with 45-decimal-digit interval arithmetic and checks the enclosures of Jacobi constant, time and initial vertical speed for overlap. The full vector inclusion gives the common solution.

The normal over 37–550 is the weighted chord at 192. The four succeeding normals use chords at 550, 700 and 810 and the archived diagonal through the refined bend. At 37, 550, 620, 770 and 906 the normal changes. The attachment calculation places a short auxiliary graph across each switch on the receiving normal. Both endpoint boxes project to |t| < 1/2 there and lie strictly in its uniqueness tube. The derivative in the old direction is positive throughout that central half by interval evaluation and the Cauchy correction 2u. The two solutions can occupy slightly different points on this auxiliary graph. Their shared graph supplies the connection.

The checks at 192 and 193 use the previously verified quarter panels. At 913 the archive vectors at forward 913 and refined index 0 are bitwise identical, and the section normals agree. The old step from 913 to 914 plays no part in the proof. Its separate periodic solution still contributes to the six-orbit count.

The union argument uses only connectedness and the established intersections. The Jacobi constant is continuous on this set. Its two planar values give an interval of attained values even if some of the intervening continua have additional folds. This establishes neither uniqueness of the connecting set nor monotonicity, a global graph, stability, or a law for other mass fractions.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
