# The two narrow turns on the order 49 candidate

21 December 2026

**Local conclusion.** In each of the two boxes specified here there is a continuous, regular arc of symmetric periodic solutions joining the two sides predicted in the reverse study. The other two sides join each other on a separate arc. The two arcs do not meet inside the certified tube. This resolves the local choice of exit, including the case in which the original double-precision calculation picked the opposite exit.

This is a computer-assisted argument for the normalized point-mass circular restricted problem at the **exact decimal** $\mu=0.0009536838668553725$. It is not a mass interval, a statement about actual Solar System dynamics, or a verification of every step from L₂ to the plane. The implementation and proof have not had outside review.

## 1. The zero set being checked

We use the pinned OEL field and the axial symmetry of the earlier study. The unknown $v$ has 1,498 real components. The first four are $x_0,\dot z_0,\dot y_0,T_h$, the other components are 249 six-dimensional interior nodes. The initial state is $(x_0,0,0,0,\dot y_0,\dot z_0)$. Write $\Phi$ for the flow over $T_h/250$. The first 1,494 equations in $F$ are $\Phi(s_i)-s_{i+1}$ for $i=0,\ldots,248$. The last three are the final $y,\dot x,z$ in that order. Reversal by $(x,-y,-z,-\dot x,\dot y,\dot z)$ closes each zero after $2T_h$. We do not require a primitive-period proof here.

The archived decimal nodes in mid.in and after.in define the two reference points $v_0$. The rows $R$ and column $b$ in the corresponding seed archives are the exact dyadic values of the stored binary64 arrays. They are coordinate choices. Their construction from singular directions of the linearized shooting equations requires no accuracy assumption. With $p=(p_1,p_2)$ solve the square system of 1,499 equations
$$
 {\cal F}(v,E;p)=(F(v)-bE,\ R(v-v_0)-p)=0.
$$
The desired orbits have $E(p)=0$. The following normalizations fix both signs and scales. The numbers in the first column refer to approximate Jacobi constants, not interval endpoints.

| Box | $p$ | $u$ | $G=E/N$, divisor $N$ | Arms associated with positive X and Y |
|---|---|---:|---:|---|
| mid, $C\simeq0.963384$ | $u(-X,Y)$ | $7.2\times10^{-16}$ | $1.39796\times10^{-32}$ | opposite and planar |
| after, $C\simeq2.937918$ | $u(X,-Y)$ | $1.05\times10^{-14}$ | $-1.13247\times10^{-29}$ | opposite and L₂-side |

Here “opposite” is the alternate exit from the first bend tested in the reverse study. All coordinates are offsets from the **new decimal seed**, not from the old rounded estimate of the stationary point. The scales $u$ measure coordinates in a weighted space of whole orbits. They are not close-approach distances.

## 2. Bounds and their topological consequence

The enclosures in sections 3–5 give the following common inequalities. The core is $|X|,|Y|\le3$. The larger square is $|X|,|Y|\le D=10^{-9}/u$. The implicit solution is single valued in the specified tube over the entire larger square, including the core.

| Bound | Core | Larger square |
|---|---:|---:|
| $G(0,0)$ | $[0.999,1.001]$ | same |
| $|G_X(0,0)|+|G_Y(0,0)|$ | $<0.105$ | same |
| Both $|G_{XX}|,|G_{YY}|$ | $<0.004$ | $<0.27$ |
| $-G_{XY}$ | $[0.995,1.005]$ | $[0.899,1.101]$ |

For the core, integrating first along the axes and then over the rectangle from the origin gives
$$
 G=A-kXY,\qquad 0.648\le A\le1.352,\quad 0.995\le k\le1.005.
$$
Indeed the linear terms cost at most $3(0.105)$ and the two pure second derivatives cost at most $9(0.004)$. The mixed derivative contributes its rectangle average. Thus every zero has $XY>0$ and $\min(|X|,|Y|)>0.21$. For $X\ge0.21$ throughout the core, $G_Y\le0.105+3(0.004)-0.995X<0$. The same holds with coordinates exchanged. For $X\le-0.21$ the derivative has the opposite sign. The four axial rays are positive within the core and the same-sign corners negative. On the top edge there is one root with positive X. From that X up to 3, the strictly decreasing vertical sections each have one root, varying smoothly to the right edge. Central reflection of the argument, without assuming any symmetry of G, gives the second arc from bottom to left. This excludes a crossing, an extra loop and a reversal of the two pairings within the core.

Now hold $|X|=s\ge3$ and let $-s\le Y\le s$. For $X=s$,
$$
 G_Y\le 0.105+0.27s-0.899s<0.
$$
For $X=-s$ use the reversed inequality. The same-sign corner satisfies $G\le1.001+0.105s-(0.899-0.27)s^2<0$ and the other corner has $G>0$. Consequently each such segment contains exactly one simple root. The same argument holds for the segments with Y fixed. Together these sectors cover the entire annulus between the two squares. Their roots continue the core arcs uniquely. The transverse coordinate can change sign far out on an arm. The pairing refers to the **dominant** coordinate on the four outer faces.

In particular the positive-Y face reaches the positive-X face at both bends. A predictor stepping straight through the region to the opposite face would switch solution arcs. This proof uses inequalities on whole neighborhoods, as opposed to interpolation of the earlier test rays.

## 3. Flow enclosures

verify.cpp is an interval Taylor verifier for the public derivative, with a symbolic equality check against the pinned source. It uses the same normalized field as the earlier decimal verification. No production simulator or physical force law is changed. For a primary at offset $a$, form $q=(x-a)^2+y^2+z^2$ and $f=m q^{-3/2}$. The Taylor coefficients of $f$ satisfy
$$
 f_i=(i q_0)^{-1}\sum_{j=1}^i(-i-j/2)q_j f_{i-j}.
$$
This follows from $qf'=-3q'f/2$. Products are convolutions. Dividing the velocity or acceleration coefficient by $i+1$ and multiplying by the step gives the next state coefficient in unit step time. First and second derivatives are propagated by the chain rule. The 21 symmetric second derivatives are ordinary partials, with no factor of two on diagonal entries.

For each step the verifier grows an interval enclosure for the augmented state until the integral image, bounded by the initial radius plus the magnitude of the scaled vector field over the enclosure, is strictly inside. The check includes every variational component used. Both squared distances must stay above $10^{-20}$. Failed trial steps are shortened. The interval of integration is thereby inside a nonsingular domain. Terms through order $n-1$ use the initial balls. The coefficient of order $n$ evaluated on the whole step enclosure bounds the Taylor remainder component by component. High precision centers are converted to enclosing binary64 balls for this remainder computation. All earlier step errors are carried forward. The last step encloses the requested endpoint time minus the sum of the steps taken. In the Hessian runs the input state has a common radius and $T_h/250$ is widened by that radius divided by 249, covering the clock uncertainty. Time derivatives and mixed derivatives follow from the vector field and its state derivative at the endpoint, with the $1/250$ factors. The second pure time derivative is twice the second coefficient in that scaled time variable.

The result is a center residual and matrix, with entrywise error bounds, and local interval Hessians on two neighborhoods. The state and time column use degree 51, the state derivative degree 35, the second derivatives degrees 19 and 20. Different step controls for these evaluations are permitted by the independent step enclosure. Each of the 250 arcs is evaluated independently. Point and first derivative centers use MPFR with 216 significant bits. Hessian centers and absolute error radii use binary64.

## 4. The square implicit problem

proof.py assembles the arc results. Write $w=(v,E)$, $w_0=(v_0,0)$, $Q={\cal F}_w(w_0)$, and $P$ for a numerical inverse used as a preconditioner. Only residual bounds on this inverse are needed. The last two coordinate rows have zero second derivative. Use max norms, entrywise absolute values and row sums. The arrays $H,W$ give the centers and radii of the Hessian entries on each box. Set $B=|H|+W$ and write $B[a,b]$ for contraction in the two input indices. Each arc has at most seven local inputs.

The test first bounds $d_i=\sum_j|(I-PQ)_{ij}|$. Then $K=\|P\|_\infty/(1-\max d_i)$ bounds $\|Q^{-1}\|_\infty$. The columns $T$ are the exact solutions with the last two coordinate unit right-hand sides, and $s_0$ solves $Q s_0=-{\cal F}(w_0;0)$. Decimal iterative refinement supplies approximations. Multiplication of their residual bounds by $K$ encloses the errors, including uncertainty of the input matrix. All three solves are checked independently of the linear solver's accuracy.

For $\|p\|_\infty\le r$ center the tube on $w_0+Tp$. Use $r=3u$ and slack $l=10^{-4}$ in the core, and $r=10^{-9}$ and $l=0.01$ outside. The allowed tube radius is $0.9lr$, and the component bounds about $w_0$ are $\rho_i=(|T_{i1}|+|T_{i2}|+l)r$. The unused tenth of the slack covers rounding of the displayed tangents. The code checks that these bounds fit inside the flow Hessian input boxes. Those radii are $10^{-12}$ in the core and $7\times10^{-9}$ or $1.6\times10^{-8}$ on the larger boxes, respectively.

Set $\beta=d+|P|B[\rho,\mathbf 1]$ and $\eta=\max\beta_i$. This bounds the derivative row sums of $w\mapsto w-P{\cal F}(w;p)$. At the affine predictor its displacement is bounded by
$$
 (1+\max d_i)\|s_0\|_\infty+\tfrac12\||P|B[\rho,\rho]\|_\infty .
$$
The code uses 1.001 for the first factor and checks that division of the result by $1-\eta$ fits the allowed tube. Thus each fixed parameter has exactly one solution in that tube. Its derivative matrix is nonsingular. The implicit function theorem gives the smooth graph needed in section 2. The narrow core tube is contained in the outer tube on the common parameter domain.

The bound on the center $E$ uses the last component of $s_0$ with its verified solve error, plus the quadratic correction $\||P|B[z,z]\|_\infty/(2(1-\eta))$, where $z$ is the uniform displacement bound at $p=0$. The center gradient uses the same argument on the linearized equations with right-hand error bounded by $B[z,|T_j|]$.

## 5. Bounding the curvature and the roundoff

Write $w_i$ for the derivative in parameter $i$. Set $v_i=|P|B[\rho,|T_i|]$. Subtracting the linearized equations at the center gives
$$
 |w_i-T_i|\le v_i+\beta\|v_i\|_\infty/(1-\eta).
$$
Use $\delta_i$ for this componentwise bound widened for the error in the stored tangent. Differentiating a second time gives
$$
 {\cal F}_w(w)w_{ij}=-{\cal F}_{ww}(w)[w_i,w_j].
$$
Form $y=P H[T_i,T_j]$. Allowing for the numerical error in this evaluation, bound the right side after preconditioning, relative to $-y$, by
$$
 L=|P|\left(W[|T_i|,|T_j|]+B[\delta_i,|T_j|+\delta_j]+B[|T_i|,\delta_j]\right).
$$
The component of interest satisfies
$$
 |E_{ij}+y_E|\le L_E+\beta_E(\|y\|_\infty+\|L\|_\infty)/(1-\eta).
$$
This uses the last row of the defect separately to retain the small projected error. Converting to the coordinates of section 1 introduces $u/N$ in first derivatives and $u^2/N$ in second derivatives, with a sign change in the mixed derivative. The logged mixed interval is for **minus** that derivative.

Arithmetic assumptions and allowances follow. This is an auditable numerical proof conditional on the implementation and the stated arithmetic, without a formal proof assistant.

* The build requires assertions, IEEE binary64 round-to-nearest, correctly rounded square root and MPFR round-to-nearest. Fast math and contraction are disabled in the Taylor code. For centers $a,b$ and radii $r,s$, addition uses $r+s$, multiplication $r(|b|+s)+s|a|$, reciprocal $|1/a|r/d$ and square root $r/(\sqrt d+\sqrt a)$ where $d$ bounds $|a|-r$ from below. The code reduces the center magnitude by a relative $10^{-15}$ before that subtraction. The positive test and step enclosure must succeed.
* The center rounding allowance is $2^{-214}$ times the magnitude of the result at 216 bits and $2^{-51}$ at 53 bits. Conversion to lower precision gets the latter allowance. The helper that rounds radii outward multiplies the short nonnegative expressions by $1+10^{-14}$ and adds $10^{-290}$. This covers the binary64 center conversions, rounding in the radius formula and underflow. The saved centers use 73 or 18 significant decimal digits with another center allowance on output. This is center-radius arithmetic with explicit inflation, rather than separate directed rounding modes.
* The step selector only proposes a length. The interval inclusion and remainder tests work on the actual length taken. The initial conditions, mass and time are read as decimal strings with conversion error included.
* In the posterior check the decimal centers and exact dyadic basis entries define the sparse matrix. The state and clock error use the largest point radius, which the code checks is below the largest first-derivative radius. Nine times the latter bounds the uncertain row sum. Refined solves are checked at 116 decimal digits. The extra $10^{-84}$ absolute and 1% relative residual allowances cover decimal rounding for at most 1,499 terms of magnitude below $10^4$ and the final conversion. The approximate inverse is taken as an exact array of dyadic numbers.
* For ordinary binary64 product sums of length $n\le1499$, $\gamma_{2n}=2n\,2^{-53}/(1-2n\,2^{-53})<4\times10^{-13}$. The inverse defect test adds $5\times10^{-12}$ times one plus the absolute product row sum, covering input conversion, product, accumulation and identity subtraction. The signed curvature contraction gets $10^{-9}$ times the corresponding absolute contraction before multiplication by $|P|$, also covering the subsequent signed matrix product. Positive contractions carry relative margins of $10^{-8}$ to $10^{-7}$, with an additive floor of $10^{-90}$ in the padding routine. The tangent approximations get explicit solve and conversion allowances. The final normalized tests use stricter thresholds than the rounded inequalities in section 2.
* The proof uses the raw flow enclosures, the seed basis and the implicit inequalities. The archived traces, the stationary-point estimate and the independent winding samples do not enter the existence argument. In particular no assumption about following the correct branch in a floating-point continuation is needed for the local pairing.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
