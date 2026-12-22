# Extending the two order 49 turns to four specified sections

This note uses the exact mass, shooting equations, coordinates, basis arrays and arithmetic conventions in the [local proof](../certify/PROOF.md). Read that proof first. The inputs use the same pinned OEL derivative. This is a mathematical check on the periodic solutions of that field. No new simulation scenario is involved.

## Claim and coordinates

Write $p$ for the **unscaled** two coordinates of the local proof, $w=(v,E)$ and $w_0=(v_0,0)$. Each row below specifies a rectangle in $(t,c)$, with $t$ from $10^{-9}$ up to the terminal value in certificates.json. That value is the absolute coordinate stored in the previous arm record, interpreted as the exact decimal obtained by round-tripping the stored float. The terminal values are below $L$. The slopes are closed intervals.

| Arm | Reference | $p$ | $c$ | $L$ | $R$ | $S$ |
|---|---|---|---|---:|---:|---:|
| planar | mid | $(ct,t)$ | [−.04,.04] | 9.4e−6 | 1.36e−5 | 1.15e−6 |
| exit | mid | $(−t,ct)$ | [−.025,.06] | 2.01e−5 | 3.04e−5 | 2.4e−6 |
| return | after | $(t,ct)$ | [−.04,.04] | 5.45e−6 | 8.2e−6 | 9e−7 |
| l2 | after | $(ct,−t)$ | [−.04,.04] | 5.02e−6 | 7.5e−6 | 6e−7 |

Within each stated tube there is a compact connected set of periodic solutions joining the two end sections. On each end section there is exactly one zero in the specified slope range. The two mid rectangles attach to opposite ends of the same previously verified arc, as do the two after rectangles. Nothing here requires all intermediate transverse sections to be regular. The two pairs remain separate results.

## Analytic bounds

Use a complex bidisc about the seed with dominant radius $R$ and other radius $S$. The saved integrations from discs.py cover each component separately. The clock uncertainty in an arc uses the half-period component radius divided by 249, which covers division by 250. The Taylor verifier uses degree 18 with step control .026 for these enclosures. The only changes needed for the boxes are individual widths and a larger rejection threshold for intermediate radii.

The earlier ball formulas also enclose complex discs around real centers. For the square root the squared-distance disc stays in the right half-plane. If its real part is at least $d>0$, the principal square root has real part at least $\sqrt d$. This gives the same lower denominator in the difference-of-roots formula. Integration uses a real unit step parameter even when the time increment is complex. The integral remainder is bounded by the supremum of the norm of the last Taylor coefficient on the step enclosure. The included Picard images keep the augmented solutions in the analytic domain. Uniqueness and analytic dependence on initial data and time therefore hold there. Complex arguments are used solely to bound real interpolation errors.

As in the local proof let $Q$ denote the exact bordered derivative at the seed, $P$ the stored-precision numerical inverse, $d$ row bounds for $I-PQ$, $H,W$ centers and radii for the second derivative, and $G=|H|+W$. Let $T$ consist of the last two columns of $P$, $a$ the two bidisc radii in coordinate order and $\ell=|T|a$. Here the predictor uses the approximate inverse itself. Around $w_0+Tp$ use a componentwise radius vector $z$. The saved flow widths $x$ strictly cover $\ell+z$. A bound on the fixed-point displacement at the predictor is

$$
 C=10^{-23}{\bf1}+d\|\ell\|_\infty+
 \tfrac12\sum_{j,k}a_ja_k\big(|PH[T_j,T_k]|+|P|(W+10^{-8}G)[|T_j|,|T_k|]\big).
$$

The first term covers the seed residual after applying $P$. The signed product retains cancellation in the quadratic term. The second derivative may vary along the line segment and the $W$ term covers that variation. The derivative of the fixed-point map applied to any displacement of magnitude at most $z$ is bounded by

$$
 B=d\|z\|_\infty+|P|G[\ell+z,z].
$$

The checker verifies $\max_i(C_i+B_i)/z_i<0.99$ with padding. Thus the fixed-point map preserves the tube and contracts in the weighted maximum norm. The limiting graph is holomorphic by uniform convergence and real on real inputs. The last component has bound $M=\ell_E+z_E$ with padding. For the common end of each rectangle, the difference between the exact and approximate tangent predictors is at most $\|Q^{-1}\|_\infty \max d_i\,10^{-9}$. This plus the previous tube radius $9\times10^{-12}$ fits strictly within every new radius. Uniqueness identifies the graphs on that face.

## Validated sample values

The 80 side evaluations, 48 terminal evaluations and four anchor evaluations use the saved seed plus a dyadic offset. Their quadratic predictors are merely evaluation points. For each one the stored point and Jacobian balls are assembled into the same 1,499 equations. The state flow and time column use 216-bit centers. State derivatives use binary64 balls. The individual orders and step controls are in samples.py, sections.py and anchors.py. The coordinate constraints are evaluated at the decimal $t,c$ used in the interpolation.

At the predictor let $Y$ be the numerical inverse of the sample matrix, $f$ the center residual, $h=-Yf$, $e$ its propagated uncertainty, and $d'$ the row bounds for the inverse defect including derivative uncertainty. For the tested radius vector $u$, set
$$
 b=d'\|u\|_\infty+|Y|G[u,u].
$$
The checker requires $|h|+e+b<0.999u$ and inclusion of this whole box inside the corresponding analytic tube. The same contraction argument now encloses the corrected $E$ by the prediction plus $h_E$ with radius $e_E+b_E$ and output rounding. This verifies the value on the same graph.

The floating-point assumptions of the local proof apply. The decimal accumulation here uses 100 digits and an absolute allowance of $10^{-75}$ in the sample residual and variational rows. This also covers rounding of the displaced seed. Product sums of up to 1,499 binary64 entries use the earlier absolute-product bounds. The inverse defect allowance is $5\times10^{-12}$ times one plus the absolute row product. Signed matrix-vector products use $10^{-9}$ or $10^{-8}$ times the absolute contraction. The positive bounds have additional relative margins of $10^{-5}$ or explicit strict test gaps. All these checks depend on correct implementation and the arithmetic assumptions.

## From samples to bounds everywhere

The interval calculation uses mpmath interval arithmetic at 43 decimal digits. On each fixed side define
$$
 f(t)=(E(p(t))-E(0)-t\,DE(0)p(1))/t^2.
$$
The removable singularity is filled analytically. The previous center and derivative enclosures bound the two subtracted terms. The maximum modulus principle applied on the circle of radius $R'=0.9999999R$ bounds $f$ on the disc by the sum of the three numerator bounds divided by $R'^2$. Each side satisfies $|c|R'<S$. A real disc automorphism $w=(t/R'-a)/(1-at/R')$ approximately centers the test interval. The particular decimal $a$ only affects efficiency. On the terminal face instead take $f=E/t^2$ at fixed $t$ with $w=ct/(0.9999999S)$, bounded by $M/t^2$.

For either calculation write $U$ for this analytic bound, $q$ for the polynomial interpolating the centers at the real nodes $w_j$, and $\epsilon_j$ for their errors. Define
$$
 b_j(w)=\frac{w-w_j}{1-w_j w},\qquad B=\prod b_j,\qquad B_j=\prod_{k\ne j} b_k.
$$
Subtract from $f-q$ the function $N=\sum_j(f(w_j)-q(w_j))B_j(w)/B_j(w_j)$. The result vanishes at every node. Dividing it by $B$ gives a holomorphic function $h$ with
$$
 \|h\|_\infty\le U+\sum_k|q_k|+\sum_j\epsilon_j/|B_j(w_j)|
$$
because the factors have unit modulus on the circle. Cauchy's estimate gives $|h'(w)|\le\|h\|_\infty/(1-|w|)$. The checker encloses $q+N+Bh$ and its derivative by the product rule on 128 closed subintervals. It uses the saved abscissas directly, so no exact Chebyshev node assumption is needed.

After restoring the constant and linear terms, the two side signs are strictly opposite throughout each rectangle. The lowest certified absolute margin in $E/t^2$ exceeds $0.00067$. On each terminal section the derivative in $w$ has one strict sign. Hence there is exactly one terminal zero. At the inner section the side signs give existence and the old face theorem gives uniqueness.

## Why the same component reaches both sections

Triangulate the rectangle with mesh tending to zero. Interpolate the real reduced function linearly, perturbing vertex values by arbitrarily small amounts to avoid vertex zeros and preserve the strict side signs. The piecewise linear zeros are loops or arcs with endpoints on the two end sections. Each end section has an odd number of endpoints because its corner signs differ. At least one arc therefore joins the two sections. By compactness a subsequence of such compact connected arcs converges in Hausdorff distance to a compact connected set meeting both ends. Uniform convergence puts it in the exact zero set. The continuous implicit graph lifts this set to periodic solutions. The unique end zeros identify the attachments. This argument allows additional folds or singular points in the interior.

## Endpoint comparison and winding

On each terminal section an additional evaluation at the prior corrected slope bounds the displacement in the transverse parameter by dividing its absolute residual bound by the lower derivative bound, with the $t^2$ and $S$ factors restored. If this displacement is at most $\delta$, Cauchy's estimate for the graph remainder $w-w_0-Tp$ gives a componentwise change of at most
$$
 \left(|T_{\rm transverse}|+z/(S-|ct|-\delta)\right)\delta .
$$
Add the anchor's point correction radius and compare all 1,498 components with the archived member. The result measures displacement in the normalized shooting vector including the half-period. It does not measure a physical miss distance.

The winding check repeats the box integrations with a half-plane test on each accepted whole-step enclosure. Label the four open half-planes by their central directions in $(\dot z,z)$, starting with positive velocity and proceeding toward positive height. Consecutive labels lift uniquely by changes of 0 or ±1 quarter turns because their shared state is in both open half-planes. For exact shooting zeros this also holds at node joins. The first and last heights vanish and both velocities are positive. Each half-orbit accumulates exactly 100 quarter turns. Symmetric reversal gives 50 full turns over the reported period. The positive velocity scaling used in the earlier phase diagnostic preserves this count. No claim about primitive period is required.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
