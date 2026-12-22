# Verifying three parts of the middle stretch

Use the exact mass, 250 equal shooting intervals per half-period, axial reversal and arithmetic assumptions in the [local proof](../certify/PROOF.md) and the [analytic extension argument](../extend/PROOF.md). All calculations use the pinned OEL field. The interval argument establishes connected sets inside three individual rectangles.

## Coordinates

Use $p=R(v-v_{\rm ref})$ in the bordered problem $F(v)=bE$. The west and east charts retain the previous mid and after bases and origins. The turn uses the border from the earlier saddle search near opposite member 150 with the stored decimal reference in turnseed.npz. Accuracy of that search is unnecessary because the saved arrays define the chart.

For $-1\le t,h\le1$ the following maps are exact **in units of $10^{-6}$**. Write $l(a,b)=((1-t)a+(1+t)b)/2$.

| Case | $p_1$ | $p_2$ | Complex bidisc center | Radii |
|---|---|---|---|---|
| west | $-l(20.000000000001913,50)$ | $1.67+1.33t+0.43h$ | (−35, 1.65) | (23.2, 2.65) |
| turn | $-1.01-0.07h-0.2t$ | $-1.01-0.07h+0.2t$ | (0, 0) | (1.6, 1.6) |
| east | $l(5.430192159844067,20.3256673)$ | $0.023+0.0134t+0.069h$ | (12.9, 0.023) | (10.4, 0.2) |

## Enclosures

The center of the bidisc is $p_c$. domain.py uses the predictor $(v_c,0)+T(p-p_c)$ with a numerical seed $v_c$ distinct from the reference. In the predictor defect bound from the previous proof replace the small origin residual allowance by
$$
 |P r|+|P|\big(10^{-8}|r|+e_f{\bf1}+10^{-70}{\bf1}\big),
 \qquad r=(F(v_c),R(v_c-v_{\rm ref})-p_c).
$$
Here $P$ is the approximate inverse and $e_f$ twice the largest point radius. Both coordinate residuals enter the solve. At interpolating samples the local offset is measured from the numerical seed while the constraints are evaluated relative to the original reference. seed.py uses orders 23, 22 and 17 for point, first derivative and predictor Hessian. The complex Hessian boxes use order 18.

edges.py evaluates $E$ directly on the four edges using orders 20 and 17 for the point and derivative. The analytic variable for each edge is its free coordinate divided by the listed radius. Each affine coordinate has real coefficients, so its largest magnitude on that complex disc occurs at one of its two real extremes. Both fit inside the chart. cert.py applies the previous Blaschke interpolation bound with interval arithmetic on 128 subintervals per edge.

| Case | Samples per fixed h edge / radius | Samples per fixed t edge / radius | Upper bound on contraction test | Lower bound on absolute E on fixed h edges |
|---|---|---|---|---|
| west | 15 / 1.53 | 10 / 2.87 | 0.975 | 1.38 × 10⁻¹³ |
| turn | 10 / 2.53 | 8 / 5 | 0.957 | 8.00 × 10⁻¹⁴ |
| east | 15 / 1.37 | 10 / 2.6 | 0.969 | 3.80 × 10⁻¹⁴ |

For each rectangle $E>0$ on $h=-1$, $E<0$ on $h=1$, and on both ends $t=\pm1$ the transverse derivative is strictly negative. The piecewise linear crossing and compactness argument of the earlier proof gives a connected set of periodic solutions between the two unique end roots. Interior folds are allowed. phase_count.py repeats the whole-step open half-plane proof on all three boxes. Each gives 100 quarter turns per half-period.

## Attaching the end sections

overlap.py checks the coordinate and full-state enclosures from the previous certificates. At $t=-1$ the dominant coordinate is identical by construction. The previous transverse enclosure fits inside the new edge. Subtract the new predictor from the old anchor center, then add its component error and the absolute second predictor column times the transverse uncertainty. Use zero for $E$ at the periodic solution. The largest ratios to the new component radii are below 0.162 west and 0.022 east. Thus the old root belongs to the new tube, and uniqueness identifies it with the new end root.

tips.py estimates each new end root by interpolation, then evaluates a fresh point with orders 25 and 20. The residual bound divided by the minimum absolute transverse derivative, with the disc scale restored, bounds the error in $h$. For possible displacements $d$ in the two coordinates, let $m_i$ be the remaining distance to the disc boundary in coordinate $i$. Cauchy's estimate bounds the change in the graph by $|T|d+z\sum_i d_i/m_i$, where $z$ is the vector of radii of the nonlinear remainder. The output includes this term, point correction error and center rounding. The four enclosures are in audit.json. Jacobi constants, periods and independent replay errors there are numerical diagnostics.

## Numerical tests

route.py screens the original archive. refine.py applies a bordered correction at each previous anchor. cross.py follows the family in opposite directions using two meshes. Archived chords define comparison planes and levels. Each predictor uses the newly solved orbit and its tangent. There are no restarts from archived solutions between endpoints. The forward solve uses 500 segments with nominal half steps between planes. The reverse uses 250 and nominal thirds. The code halves a step when correction fails or exceeds 7% of the predicted displacement in the common weighted norm. Determinant orientation and tangent alignment are checked within each pass. Reversing the section direction changes the sign convention.

compare.py restricts the 500-segment data to every other node and compares all 1,498 coordinates at each of 420 sections. polish.py takes the two traces to each new exact section, corrects both on the common 250-segment mesh and repeats the corrections with decimal iterates and 216-bit flow centers. The section equation is fixed independently of the certified end root. The two meshes share equations and comparison planes, and both final corrections use the same numerical Jacobian algorithm. Small differences cannot exclude two missed switches between sections.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
