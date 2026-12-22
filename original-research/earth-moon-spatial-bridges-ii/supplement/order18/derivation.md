# A local transition at the 7/15 horizontal resonance and vertical doubling

Paper II · Local analysis · 22 December 2026

## Local statement

Consider the circular restricted three-body problem in the rotating barycentric frame of the bridge study. Use nondimensional units. In a small box on the negative-x section the planar retrograde family has a simultaneous horizontal 7/15 resonance and vertical period doubling. The [interval calculation](certificate.json) encloses its mass fraction in

$$
0.0123907444454 < \mu_* < 0.0123907444519.
$$

Write $\mu_0=0.01215058560962404$, $\delta=(\mu-\mu_*)/\mu_0$, and let $z$ be the signed height on the initial section. Write $u=x-x_s(z,\mu)$, measuring horizontal displacement from the short symmetric family at the same height and mass. The nontrivial symmetric long solutions near the coincidence obey

$$
z^2 = a u^2+b\delta+O(|u|^3+|u\delta|+\delta^2),\qquad
0.672<a<0.722,\quad 0.008126<b<0.008138.
$$

The bounds use a computer-assisted local calculation described below. For small negative $\delta$ the mixed family has two planar limits, at $u=\pm\sqrt{(b/a)(-\delta)}+O(|\delta|)$. For small positive $\delta$ it reaches the repeated spatial family at $u=0$ with $|z|=\sqrt{b\delta}+O(\delta^{3/2})$. At $\delta=0$ its two tangent lines have slopes $\pm\sqrt a$ in the signed $(u,z)$ plane. The statement concerns the closure of the mixed solutions. The planar and short families also exist separately.

The proof is local. It gives no explicit radius for the Taylor remainder or global continuation from L₂. The previous mass sweep is numerical evidence for the latter. The order-18 calculation uses a different resonance.

## 1. Symmetry sections and the coincidence

Use the transverse section $y=0$ with $\dot y>0$ at the starting point and $\dot y<0$ after one half lap. In fixed Jacobi coordinates $w=(x,p,z,r)$ with $p=\dot x$, $r=\dot z$, let $Q$ be that crossing map. The sign of $\dot y$ is fixed on each section. The canonical momenta along the section are $p,r$, since $y=0$. Thus the reduced map preserves $dx\wedge dp+dz\wedge dr$. The two involutions on the section are

$$
R(x,p,z,r)=(x,-p,z,-r),\qquad Z(x,p,z,r)=(x,p,-z,-r).
$$

$R$ reverses time and $Z$ commutes with the dynamics. Both act on each crossing section. The one-lap return is $P=RQ^{-1}RQ$. At a symmetric planar orbit, the derivative of $Q$ splits into horizontal and vertical blocks, each of determinant one. For either block $D=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)$ the corresponding return derivative is

$$
L=\begin{pmatrix}2ad-1&2bd\\2ac&2ad-1\end{pmatrix}.
$$

The letters for entries in this formula are local to the block. Use the initial triple $(x,v,\mu)$, $v=\dot y>0$, with $p=z=r=0$. Solve three simultaneous equations

$$
p_Q=0,\qquad (D_v)_{11}=0,\qquad
(D_h)_{11}(D_h)_{22}=\tfrac12(1+\cos(14\pi/15)).
$$

Here $D_v$ is the vertical block. These conditions give a symmetric orbit, vertical return index −1 and horizontal index $\cos(14\pi/15)$. The horizontal multiplier is a primitive fifteenth root. The vertical lower-right entry of the half map is between −1.062 and −1.061, giving a nonzero shear in the vertical return.

[certificate.py](certificate.py) uses the CAPD crossing and its derivatives. To convert the first horizontal column to fixed energy, the partial of $v$ with respect to $x$ is $U_x/v$, with $U$ the effective potential. The second column needs no correction at $p=0$. The vertical column is already at fixed energy. At the center of the input box evaluate the three residuals $f(c)$ and bound their derivative $J$ over the box. For a floating approximate inverse $B_0$, the map $T(x)=x-B_0 f(x)$ has

$$
T(c+X)-c\in -B_0 f(c)+(I-B_0J)X.
$$

The largest radius-normalized inclusion ratio is below 0.565. The weighted maximum row norm of $I-B_0 J$ is below 0.000074. Thus $T$ is a contraction into the box. The norm bound implies that the product $B_0J$ is invertible and hence both square factors are invertible. A separate determinant check gives $3.46787<\det J<3.46848$ and $0.28833608<\det B_0<0.28833610$. This proves existence and uniqueness of the simultaneous root **in this box**. The determinant of the first two equations in $(x,v)$ exceeds 4.36.

## 2. Removing the separate families

An orbit starting on $\mathrm{Fix}(R)$ and reaching $\mathrm{Fix}(ZR)$ closes by reversibility after four times that span. For the short solution use $Q$, for the long one use $W=QP^7$ (15 half laps). The two conditions are final $p=0$ and final $z=0$. For initial $(x,0,z,0)$ the first residual is even in $z$ and the second is odd. Divide the second by $z$, extending it at zero by the vertical derivative. Write the resulting long residuals as $F$ and $D$.

The determinant just checked gives an analytic short solution $(x_s,v_s)$ in $(z^2,\mu)$ via the implicit function theorem. It also solves the long equations, by repetition and continuity at zero. For energy let $e$ denote the increment in initial $v$ at the reference position $x_*$ on the plane, defining a nearby Jacobi level for each mass. Its derivative in the Jacobi constant is nonzero. Put $X=x-x_*$. The interval calculation gives $-67.83<D_e<-67.81$ at the coincidence. Hence $D=0$ determines $e$ analytically in $(X,z^2,\delta)$. After this substitution and passage to $u$, the remaining residual vanishes for $u=0$. It is exactly $uG(u,z^2,\delta)$, with $G$ analytic, by division or integration of the derivative along $u$.

## 3. Why the linear horizontal term in G vanishes

The centered difference estimates in the first investigation were noisy at this order. Two cancellations follow from the return map.

**Horizontal cancellation.** At fixed critical energy and mass, restrict $P$ to the plane, translate its fixed point to zero, and let $L$ be its derivative. Since $L^{15}=I$, write $P^{15}(w)=w+B_2(w)+O(\|w\|^3)$ for a homogeneous quadratic $B_2$. Commutation with $P$ gives $B_2(Lw)=LB_2(w)$. In complex eigen-coordinates the quadratic weights are $\lambda^2,1,\lambda^{-2}$. None equals $\lambda$ or $\lambda^{-1}$ for a primitive fifteenth root. Therefore $B_2=0$.

The identity $P^{15}=RW^{-1}RW$ follows from reversibility. On the initial planar symmetry line $Rw=w$, it implies $RW(w)=W(RP^{15}w)=W(w)+O(|X|^3)$. The final horizontal velocity is therefore $O(|X|^3)$. Also $F_e=F_\delta=0$ at the origin. Indeed the planar fixed point continues in energy and mass since $I-L$ is invertible. It stays on the symmetry line by uniqueness, with zero final velocity. Differentiate this identity using $F_X=0$.

**Vertical cancellation.** Write $N(w)$ for the two-by-two vertical derivative of one return along the plane, and $N_{15}(w)$ for the corresponding 15-lap product. The chain rule gives

$$
N_{15}(Pw)=N(P^{15}w)N_{15}(w)N(w)^{-1}.
$$

Taking traces shows that the derivative of $\operatorname{tr} N_{15}$ at zero is invariant under $L$. It vanishes because $L$ has no eigenvalue 1. On the symmetry line, let $V$ be the vertical block of $W$ with entries $a,b,c,d$. The reversing formula for $P^{15}$ uses the inverse vertical derivative of $W$ at $RP^{15}w=w+O(|X|^3)$. Hence the vertical half-trace is $2ad-1+O(|X|^3)$. At the coincidence $a=0$ and $d=-15(D_v)_{22}\ne0$ by multiplying $D_v L_v^7$. Differentiating gives $a_X=0$. This is $D_X=0$.

Consequently $e(X,0,0)=O(X^2)$ after the vertical equation is solved. Substitution cannot create a quadratic term in $F$ because $F_e=0$. We obtain $G(0)=G_u(0)=0$. The cancellation does not assume an exact symmetry under $u\mapsto-u$.

## 4. Coefficients and remainder

Give $X,z$ weight one and $e,\delta$ weight two. The previous step makes $e$ at least weight two on $D=0$. Before eliminating it, the terms needed in the last two residuals have the form

$$
\begin{aligned}
F &= X(f_{20}X^2+f_{02}z^2+f_e e+f_m\delta)+O_w(4),\\
D &= d_{20}X^2+d_{02}z^2+d_e e+d_m\delta+O_w(3).
\end{aligned}
$$

Here $O_w(k)$ contains terms of weight at least $k$. The potential pure $z^2$ term in $F$ vanishes because the short family solves $F=0$, its initial shift and energy are $O(z^2)$ at the critical mass, and $F_X=F_e=0$. The coefficients of $D$ are obtained from the final $z$ Taylor series by removing its initial factor $z$. Since $X-u=O(z^2+|\delta|)$, the weight-three part of the eliminated $F$ is unchanged by replacing $X$ with $u$. Divide the analytic function by its exact factor $u$. The leading coefficients of $G$ are

$$
(A,B,C)=(f_{20},f_{02},f_m)-\frac{f_e}{d_e}(d_{20},d_{02},d_m).
$$

The interval check yields the following outward bounds. $C$ in this table denotes a residual coefficient, not the Jacobi constant.

| Coefficient | Enclosure |
|---|---:|
| $A$ | [55.9106, 59.9681] |
| $B$ | [−83.1586, −83.1337] |
| $C$ | [0.67575, 0.67653] |
| $a=-A/B$ | [0.67233, 0.72135] |
| $b=-C/B$ | [0.00812608, 0.00813777] |
| $b/a=C/A$ | [0.0112685, 0.0121001] |

Because $B\ne 0$, solve $G=0$ analytically for $z^2=h(u,\delta)$. Then $h(0,0)=h_u(0,0)=0$, $h_{uu}(0,0)=2a>0$ and $h_\delta(0,0)=b>0$. A direct bound in any sufficiently small closed rectangle of analyticity is

$$
|h-au^2-b\delta|\le
\tfrac16\sup|h_{uuu}|\,|u|^3+
\sup|h_{u\delta}|\,|u\delta|+
\tfrac12\sup|h_{\delta\delta}|\,\delta^2.
$$

This follows by first expanding $h(u,0)$, then $h(u,\delta)-h(u,0)$. The constants are finite but have not been numerically enclosed on an explicit rectangle.

There is also an exact sign argument independent of estimating those three suprema. By continuity, $h_{uu}$ and $h_\delta$ stay strictly positive on some neighborhood. There is a unique local minimum in $u$, at $u_0(\delta)=O(\delta)$. Its value $m(\delta)$ has $m(0)=0$ and $m'(0)=b$. Analytically,

$$
h=m(\delta)+(u-u_0)^2
\int_0^1 (1-t)h_{uu}(u_0+t(u-u_0),\delta)\,dt .
$$

The integral is positive and equals $a$ at the origin. Rescaling $u-u_0$ by its square root gives the exact local form $z^2=U^2+m(\delta)$. Thus the sign change and the square-root exponents hold locally despite the unknown size of the neighborhood. On the low side the planar roots are boundaries of the spatial solutions. On the high side $u=0$ gives a repeated short solution approached from both signs of $u$.

At that high-side junction the short solution returns after one planar lap up to vertical reflection. The derivative of $ZP$ has an eigenpair close to the primitive horizontal pair. In the section extended by energy, varying $u$ at fixed mass along the mixed family gives a fixed vector of $(ZP)^{15}$ at the junction. Its horizontal spectral projection remains nonzero by continuity from $u=z=\delta=0$ (the tangent there in the limiting horizontal subspace has nonzero $x$ component). More explicitly along $u=0$, $h_u(0,\delta)=O(\delta)$ implies $z_u=O(\sqrt{\delta})$, and the energy derivative tends to zero. On the extended section the energy eigenvalue is 1 and the reflected vertical pair at the coincidence is also at 1. The horizontal eigenvalues are $\exp(\pm14\pi i/15)$. Their separation is $2\sin(\pi/15)>0.415$ and each is more than 1.98 from 1. Disjoint disks of radius 0.1 about them isolate simple eigenvalues by continuity and exclude all other fifteenth roots. Projecting the fixed tangent onto this pair excludes the energy direction. It must therefore have fifteenth powers one and, by continuity, be the 7/15 pair. Squaring gives the 1/15 pair up to conjugacy for the full short period. This argument distinguishes the repeated solution from a generic point of the short family.

## 5. How the derivative bounds are computed

The primary [point](point.cpp) and [section](section.cpp) calculations adapt the existing CAPD proof field to a variable mass and a $y=0$ event. The event-time derivatives are included through CAPD's section correction. The first uses time Taylor order 24. The other uses order 15 for the second and third spatial derivative enclosures. The cubic coefficients are Taylor coefficients with multiplicities already divided out. This separate verifier is used only for the local calculation. The global continuations use the public OEL propagator.

The [transport code](transport.py) lifts the section variables to the fixed Jacobi level before inserting them into the CAPD expansion. At the reference $(x_*,v_*)$, the level is defined using velocity $v_*+e$ at the same mass and reference position. The positive velocity at a displaced negative-x crossing is recovered from the Jacobi integral. With $g$ equal to the change of effective potential plus $v_*e-(p^2+r^2)/2$ through weight three, its increment is $g/v_*-g^2/(2v_*^3)+g^3/(2v_*^5)$. The mass increment used in the potential and in the event map is $\mu_0\delta$.

Denote the successive negative-x section displacements by $Y_j$. In coordinates centered on the exact planar crossings,

$$
Q(RY_{j+1})=R Q(Y_j).
$$

At a fixed weight, the new unknown enters linearly via $D Q$. The remaining terms are evaluated using lower weights only. With $D_0=D Q$ and $L=R D_0^{-1}R D_0$, the new weight is the sum of $L$ applied to the preceding displacement and the known forcing multiplied by $R D_0^{-1}$. We propagate the forcing by powers of $L$ rather than repeated multiplication of interval matrices. The horizontal powers use the characteristic polynomial with exact trace $2\cos(14\pi/15)$ and the vertical powers use the triangular block. Applying $Q$ once more after seven returns gives the 15-half-lap residuals. Since the horizontal and vertical blocks have unit determinant, their inverses use the exact two-by-two adjugate.

The [interval arithmetic](exact.py) uses integers with 144 binary fractional bits, outward rounding at every multiplication and division, an alternating-series enclosure of Machin's formula for π, and the cosine Taylor bound at π/15. CAPD interval endpoints and the floating preconditioner are read as binary values. The inclusion and norm inequalities use intervals. Display values in the JSON are rounded outward. The calculation assumes the correctness of CAPD, its native interval arithmetic, the build environment and the local checking code. It is a computer-assisted argument, with no formal verification or external replication.

The [alternate run](controls.json) changes the CAPD time Taylor order for the third jet to 18. All 841 output intervals overlap the originals, including the time and map value. The alternate calculation is wider ($A$ roughly 41.34–74.54) and independently checks the signs using the same second jet. It does not reproduce the narrower primary widths. Three deliberate perturbations of the center residual, a derivative and a cubic coefficient were rejected. See verification and replay.
