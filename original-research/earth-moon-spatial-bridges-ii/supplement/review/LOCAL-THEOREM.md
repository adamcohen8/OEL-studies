# A locally unique exterior doubling and its three-term order law

Paper II · Analytical appendix · 22 December 2026

This appendix gives the proof for the small-mass limit. The [original derivation](../finite-part/DERIVATION.md), [initial review](SECOND-READER.md) and [second review](SECOND-PASS.md) document earlier versions. The [response](REVIEW.md) tracks the revisions. The local argument here is independent of numerical continuation, including the Earth–Moon example.

## 1. The statement and the section

Write $e=\sqrt\mu>0$, $N=\log(1/e)$, $L=\pi/2$, $l=1/\sqrt{3\pi}$ and $D_0=-3\pi l/4$. Use primary-centered polar position $x_{\mathrm{rot}}+\mu=-r\cos\phi$, $y=r\sin\phi$, radial velocity $p=\dot r$, $w=\dot\phi-1$, $\ell=r^2w$, $\omega=1+w$. Dots denote physical nondimensional time. Set $t=\phi/2$, $x=L-t$, $c=\cos t$, $h=\sin t$, $\rho=e+x$. Thus $x$ in the estimates is remaining angle time. Let $Z$ be the vertical position variation initially at rest with unit displacement and $H=\dot Z$.

**Theorem.** There is a fixed neighborhood of $(l,D_0)$ in the scaled parameters $(\lambda,D)$ and an $e_0>0$ such that for each $0<e<e_0$ there is exactly one real solution in this neighborhood of
$$
r(0)=1+e(2\lambda+D),\quad p(0)=0,\quad \ell(0)=1+e\lambda,\qquad
p(L)=Z(L)=0 .
$$
The solution depends real analytically on $e$ on this open interval. It passes outside the secondary at conjunction. On the resulting symmetric planar orbit the vertical return has half-trace $-1$. For the horizontal half-trace $\mathscr H$ at fixed Jacobi constant define $q_*=\pi/\arccos(-\mathscr H)-1$. Then
$$
q_* = K_0/e + K_1 N + K_c + o(1),\qquad
(K_0,K_1,K_c) \simeq (1.549735802073101,-0.268622452138917,0.553263179713253).
$$
Exact coefficients appear in §8. Local uniqueness concerns the scaled shooting box. The result neither identifies a global continuation to any specified mass nor proves arrival from L₂. The estimate supplies no finite rounding tolerance.

In angle time primes mean $d/dt$ and $\alpha=2/\omega$. The [polar reduction](../origin/DERIVATION.md) gives, with $g=r-1$ and $J=2c^2$,
$$
\begin{aligned}
\Delta^2&=g^2+4rc^2,\qquad k=(1-e^2)/r^3+e^2/\Delta^3,\\
F&=\ell^2/r^3-(1-e^2)/r^2+e^2\cos(2t)-e^2(g+J)/\Delta^3,\\
r'&=\alpha p,\quad p'=\alpha F,\quad
\ell'=\alpha e^2 r\sin(2t)(\Delta^{-3}-1),\\
Z'&=\alpha H,\quad H'=-\alpha kZ,\quad (Z,H)(0)=(1,0).
\end{aligned} \tag{1}
$$
**Fixed-energy section.** In rotating barycentric coordinates $(X,y,z)$ the canonical momenta are $(\dot X-y,\dot y+X,\dot z)$. On either transverse section $y=0$ fix the Jacobi value and eliminate $\dot y$ with its crossing sign. The symplectic form pulls back to $dX\wedge d\dot X+dz\wedge d\dot z$. A variable-time crossing preserves this form because the extra variation in the flow direction pairs to zero with every tangent to a fixed energy level. On a planar orbit reflection $z\mapsto-z$ splits the derivative into independent horizontal and vertical blocks, each of determinant one. At $\phi=0$ we have $(X+\mu,\dot X)=(-r,-p)$ and at $\phi=\pi$ we have $(X+\mu,\dot X)=(r,p)$. Variations on each section hold that angle fixed, so **both** horizontal columns acquire one overall minus sign on conversion to Cartesian data.

With diagonal entries $a,d$ of the horizontal half map, reversal gives $\mathscr H=2ad-1$ by multiplying $R Q^{-1}R Q$ at the derivative level, $R=\operatorname{diag}(1,-1)$. The same formula in the vertical block gives $-1$ at $Z(L)=0$. We use “doubling” for this index condition. A nonlinear branch switch is a separate assertion.

## 2. Uniform shooting estimates and isolation

Work on the closed **complex** polydisk $|\lambda-l|,|D-D_0|\le l/16$, reserving a smaller concentric polydisk for differentiation. Only the shooting parameters are complexified. For fixed real $e>0$ take **both** $\Delta$ and $S$ to be principal square roots on the open right half-plane of their squared arguments. Constants below are uniform on the larger polydisk. Write
$$
b=2\lambda,\quad R=b+Dc,\quad V=-Dh,\quad W=\lambda-2R,\quad F_1=-Dc,\quad
a_1=-W/2,\quad S^2=e^2b^2+4x^2,\quad M_x=1+|\log\rho|.
$$
Always use the current $b,D$ in subtractions, even when these parameters depend on $e$.

**Bootstrap.** Temporarily impose $|r-1-eR|\le \kappa e$, $|p|+|\ell-1|\le 1/8$ with $\kappa=l/8$. Fix $0<\eta_0<1$ with $(|D_0|+l/16)\eta_0\le l/4$. For $x\le\eta_0$ we have $|g/e-2l|\le l/8+l/4+l/8=l/2$, hence $\Re[(g/e)^2]\ge(3l/2)^2-(l/2)^2=2l^2$. Also $|b-2l|\le l/8$ gives $\Re b^2\ge 2l^2$ for the entire interval. For $x\ge\eta_0$ the positive real part of $4rc^2$ dominates $g^2$. Thus $\Re\Delta^2,\Re S^2\ge C^{-1}\rho^2$ and both moduli are at most $C\rho^2$. The entire segment joining $\Delta^2$ and $S^2$ has this same real-part lower bound by convexity. Since $r=1+O(e)$ and $|\ell-1|\le1/8$, the clock stays bounded and nonsingular. These estimates use $2x/\pi\le c\le x$.

Integrating the torque gives $|\ell-1-e\lambda|\le Ce^2/\rho$ since its absolute value is at most $Ce^2(1+x/\rho^3)$. Hence $\alpha=1+O(e)$ and $|F|\le C(e+e^2/\rho+e^3/\rho^3)$, so $p=O(e)$. Subtract $(1+eR,eV)$ from $(r,p)$. The differences obey a unit oscillator with zero initial data, first forcing $(\alpha-1)p=O(e^2)$ and second forcing bounded by $C(e^2+e^2/\rho+e^3/\rho^3)$. Indeed the smooth radial acceleration has linear part $2(\ell-1)-g$, and the secondary numerator is $O(e+x^2)$. For the position response the second forcing at remaining angle $y\ge x$ is multiplied by $\sin(y-x)$, bounded by $y$. For the velocity response use weight one. In particular $\int_0^L ye^3/(e+y)^3\,dy=O(e^2)$. This yields
$$
r=1+eR+O(e^2),\qquad p=eV+O(e^2M_x+e^3/\rho^2). \tag{2}
$$
Both bootstrap inequalities are strict for small $e$. Continuity and ordinary ODE continuation extend them through $L$. The denominator bounds exclude a singularity. For each fixed $e>0$ the solutions are holomorphic in the two initial parameters by local Picard iteration and finite continuation.

**Two radial terms.** From (2), $g-eb=O(e\rho)$ and
$$
|\Delta^2-S^2|\le C(e+x^2)\rho^2,\qquad
|\Delta^{-j}-S^{-j}|\le C_j(e+x^2)\rho^{-j}.
$$
The latter follows along the straight segment between the squared distances in the right half-plane. In $\ell'$ replacing the torque by $2e^2x/S^3$ costs at most $Ce^2[1+x(e+x^2)/\rho^3]$, with integral $O(e^2)$. Consequently
$$
\ell=1+e\lambda+e^2/(2S)+O(e^2),\quad
\alpha=1+ea_1-e^2/(4S)+O(e^2).
$$
The smooth part of $F$ is $eF_1+e^2/S+O(e^2)$. The gap term $-e^2g/\Delta^3$ differs from $-e^3b/S^3$ by $O(e^3/\rho^2)$, using $e+x^2=O(\rho)$. In the $J$ term replace $c^2$ by $x^2$ and $\Delta$ by $S$, then use $4x^2=S^2-e^2b^2$. The discarded terms are bounded by $C(e^2+e^3/\rho^2)$, including $O(e^4/\rho^3)$. Multiplication by the clock changes the same error only. Thus
$$
p'=eF_1-e^3b/S^3+e^2/(2S)+O(e^2+e^3/\rho^2). \tag{3}
$$

**Vertical cancellation.** The coefficient matrix for $(Z,H)$ has bounded integral norm since $\int e^2/\rho^3=O(1)$. Its difference from the oscillator applied to $(c,-h)$ has norm at most $C(e+e^2x/\rho^3)$ with integral $O(e)$. Variation of constants and Grönwall give $(Z,H)=(c,-h)+O(e)$. The exact integrand for $Z(L)$ is $I_Z=h(\alpha-1)H-c(\alpha k-1)Z$. The smooth part of $\alpha k-1$ is $e(a_1-3R)-e^2/(4S)+O(e^2)$ after separating $\alpha e^2/\Delta^3$. In that last contribution $|\alpha cZ-x^2|\le C(ex+x^4)$, so replacing it by $x^2$ and $\Delta$ by $S$ costs $O(e^2+e^3/\rho^2)$. Combining both clock terms gives
$$
I_Z=e(W/2+3Rc^2)+e^2\left(1/(4S)-x^2/S^3\right)+O(e^2+e^3/\rho^2). \tag{4}
$$
The parentheses equal $e^2b^2/(4S^3)$, leaving no logarithm here.

**Contraction.** Integrate (3)–(4). The integral of $e^2 b/S^3$ is $1/(2b)+O(e^2)$ by its primitive $x/(bS)$. The integral of $e/(2S)$ is $eN/4+O(e)$, uniformly since $b$ stays near $2l>0$. Thus
$$
\Phi_e=(p(L),Z(L))/e=
\underbrace{\left(-D-\frac1{4\lambda},\,D+\frac{3\pi\lambda}{4}\right)}_{\Phi_0}
+(eN/4,0)+O(e). \tag{5}
$$
The remainder is holomorphic and uniformly $O(e)$ on the larger polydisk. Cauchy's derivative estimate on a strictly smaller one gives $\partial\Phi_e=\partial\Phi_0+O(e)$ in the shooting variables. At $\theta_0=(l,D_0)$, $J_0=\partial\Phi_0(\theta_0)$ has determinant $3\pi/2$. Fix a small closed real ball about $\theta_0$ such that $\|I-J_0^{-1}\partial\Phi_0\|<1/4$ throughout. For sufficiently small $e$, $\theta\mapsto\theta-J_0^{-1}\Phi_e(\theta)$ has derivative norm below $1/2$ there and moves the center by $O(eN)$, less than half the radius. This proves existence and uniqueness in that ball. The positive real clock and $r(L)-1=eb+O(e^2)>0$ give the stated exterior crossing. Analytic dependence for positive $e$ follows from the nonsingular Jacobian and the analytic ODE near each such orbit. No regularity at $e=0$ is presumed. Solving (5) and using $e^2N^2=o(e)$ gives
$$
\lambda=l-eN/(6\pi)+O(e),\qquad D=D_0+eN/8+O(e). \tag{6}
$$

## 3. Control of the two horizontal columns

Work on the real shooting solution. Write $P=p/r$ and use the fixed-energy variations of radius and radial velocity with the shear $(\delta r,\delta p)\mapsto(\delta r,\delta p+P\delta r)$. Since $p=0$ at the endpoints the shear there is the identity. For either column $(U,Y_U)$ the exact equations are
$$
U'=\alpha[GU+(1+B)Y_U],\qquad Y_U'=\alpha[(-k+E)U-GY_U],
$$
$$
\begin{aligned}
B&=P^2/\omega^2,\qquad G=P[(w-1)/\omega-(F/r+P^2)/\omega^2],\\
E&=2(w-1)F/(r\omega)-F^2/(r^2\omega^2)+2GP+BP^2+3e^2\mathcal R,\\
\mathcal R&=(g+J)^2/\Delta^5-(g+J)/(r\Delta^3)+\cos(2t)/r\\
&=g^2/\Delta^5-g^3/(r\Delta^5)+J^2/\Delta^5-J/(r\Delta^3)+\cos(2t)/r .
\end{aligned} \tag{7}
$$
Indeed at fixed angle and energy $\delta\ell=(F\delta r-p\delta p)/\omega$. Substitution into the first two equations of (1), followed by the shear, gives (7). The last line uses $2rJ=\Delta^2-g^2$. Denote the columns starting at $(1,0),(0,1)$ by $(u,Y),(v,J_v)$ respectively. Thus
$$
a=-u(L)=-e^2\mathcal A,\qquad d=-J_v(L)=-\mathcal D.
$$

We have $B=O(e^2)$, $G=O(e^2+e^4/\rho^3)$, $|E|+|k-1|\le C(e+e^2/\rho^3)$. For example $|F|\le C(e+e^3/\rho^3)$, and $J^2/\Delta^5,J/(r\Delta^3)=O(1/\rho)$. The matrix again has bounded integral norm. Acting with its difference from the oscillator on $(c,-h)$ gives integral norm $O(e)$ since $c\le x$. Hence $(u,Y)=(c,-h)+O(e)$. The second column is bounded, with oscillator forcings $O(e)$ in position and $O(e+e^2/\rho^3)$ in velocity. Applying the two weights from (2) gives
$$
v=h+O(e),\qquad J_v=c+O(e+e^2/\rho^2).
$$

Set
$$
I_A=\alpha[E Zu-G(ZY+Hu)-BHY]/e^2 .
$$
Then $(ZY-Hu)'=e^2I_A$, so $\int_0^L I_A\,dt=-H(L)\mathcal A$. First use only $Z,u=O(\rho)$ and $Y,H=O(1)$. In the unscaled Wronskian, the smooth force terms of $E$ contribute at most $C(e^2+e^4/\rho^3+e^6/\rho^6)\rho^2=O(e^2)$. Likewise $G\rho+B=O(e^2)$. The geometric part is bounded by $C(e^4/\rho^3+e^2\rho)$ after weighting. Its integral is $O(e^2)$. Thus $u(L)=O(e^2)$ since $H(L)=-1+O(e)$. Now integrate $u',Z'$ back from $L$. Both differ from $-h$ by $O(e)$ and $Z(L)=0$, giving the stronger bounds
$$
Z-c=O(ex),\quad u-c=O(ex+e^2),\quad
Zu-c^2=O(ex^2+e^2x). \tag{8}
$$
This step precedes any use of the value of $\lim\mathcal A$.

## 4. A common bound for the four residuals

Use
$$
\begin{aligned}
E_2&=WF_1-F_1^2/4+3(\cos(2t)-1/(8c)),\\
G_2&=V(W/2-F_1/4),\qquad B_2=V^2/4,\qquad
R_A=E_2c^2+2G_2ch-B_2h^2.
\end{aligned}
$$
Products at $c=0$ use their continuous extensions. Subtract the following leading terms with **current** parameters:
$$
\begin{aligned}
f_p&=p'/e-F_1+e^2b/S^3-ex/[4(e^2+x^2)],\\
f_Z&=I_Z/e-W/2-3Rc^2,\\
f_A&=I_A-R_A-3e^2b^2x^2/S^5,\\
f_d&=J_v'+h-e^2(-S^{-3}+3e^2b^2S^{-5}).
\end{aligned} \tag{9}
$$
We show for each of the four
$$
|f|\le C\mathcal B,\qquad \mathcal B=eM_x+e^2/\rho^2. \tag{10}
$$
For $f_p$ use (3) and $|e/(2S)-ex/[4(e^2+x^2)]|\le Ce^3/\rho^3$ by expansion for $x\ge e$ and boundedness for $x<e$. For $f_Z$ use (4) and the exact cancellation below it.

**Velocity column.** In $J_v'$, the smooth part of $-k$ times $\alpha v$ equals $-h+O(e)$ and $GJ_v=O(e)$. Replacing $\alpha v$ by one in the two impulse terms costs $C(e+x^2)e^2/\rho^3$ since $h=1+O(x^2)$. Replacing $\Delta$ by $S$ costs the same, and $g^2-e^2b^2=O(e^2\rho)$ costs $Ce^4/\rho^4$. Each bound is $O(\mathcal B)$. The geometric cubic costs $Ce^5/\rho^5$, the remaining geometric terms $Ce^2/\rho$. In the first line for $E$ the product with $w-1$ costs $O(e)$, the force square $O(e^2+e^6/\rho^6)$, and $2GP+BP^2=O(e^2)$. This proves (10) for $f_d$.

**Position column, geometric terms.** The following errors are already divided by $e^2$ as in $I_A$.

| Piece of $\alpha\mathcal R Zu$ | Subtraction | Absolute error up to a uniform factor |
|---|---|---|
| $g^2/\Delta^5$ times $\alpha Zu$ | $e^2 b^2x^2/S^5$ | $e^2/\rho^2$ |
| $-g^3/(r\Delta^5)$ times $\alpha Zu$ | zero | $e^3/\rho^3$ |
| $(J^2/\Delta^5-J/(r\Delta^3))$ times $\alpha Zu$ | $-c/8$ | $e$ |
| $\cos(2t)/r$ times $\alpha Zu$ | $c^2\cos(2t)$ | $e$ |

For the first row, changing $g^2$ costs $Ce^2\rho\cdot\rho^2/\rho^5$, and changing the denominator costs $Ce^2(e+x^2)/\rho^3$. The remaining numerator error is bounded by $Ce^2(ex^2+e^2x+x^4)/\rho^5$ by (8). For the third row both weighted expressions are $O(e)$ when $x\le e$. Otherwise $\Delta/(2c)=1+O(e+e^2/x^2)$. At $r=1,\Delta=2c$ the coefficient is $-1/(8c)$. The total error is at most $C[x(e+e^2/x^2)+(ex^2+e^2x)/x]=O(e)$.

**Position column, remaining terms.** Normalize $P_*=P/e$, $W_*=(w-1)/e$, $F_*=F/e$. From (1)–(3),
$$
P_*=V+O(\mathcal B),\quad W_*=W+O(e/\rho),\quad
F_*=F_1+O(T),\quad T=e/\rho+e^2/\rho^3.
$$
$P_*,W_*$ are bounded. The possible large error $T$ obeys $\rho T\le C\mathcal B$ and $\rho^2T^2\le C\mathcal B$. Also $r,\alpha,\omega/2=1+O(e)$ individually.

* $B/e^2=P_*^2/\omega^2=B_2+O(\mathcal B)$. Replacing $\alpha HY$ by $h^2$ costs $O(e)$.
* $G/e^2=P_*[W_*/\omega-(F_*/r+eP_*^2)/\omega^2]$. After replacing $W_*,F_*$ first, the difference from $G_2$ is $O(T+\mathcal B)$, multiplied by $ZY+Hu=O(\rho)$. Replacing the latter by $-2ch$ against bounded $G_2$ costs $O(e)$.
* For the first two terms of $E/e^2$, the difference from $WF_1-F_1^2/4$ costs $C(e+T+T^2)$ before multiplication by $Zu=O(\rho^2)$. Replacing the clock and $Zu$ in the resulting bounded leading part costs $O(e)$. The remaining $(2GP+BP^2)Zu/e^2$ costs $C[e(1+T)+e^2]\rho^2=O(e)$.

These estimates prove (10) for the actual residuals. In particular $\int\mathcal B\,dx=O(e)$. The leading kernels in (9) have integrals $1/8+O(e^2)$ and $1/(2b^2)+O(e^2)$ respectively for the two columns. Indeed rescale $x=es$ and use $2s=b\tan\theta$ on the half-line. Both tails beyond $L/e$ are $O(e^2)$. Integrating $R_A$ with $c^2+h^2=1$ gives $3\lambda D+3\pi D^2/8+3\pi/8-3/8$. We obtain
$$
\mathcal A=\mathsf A(\lambda,D)+O(e),\quad
\mathsf A=3\lambda D+3\pi D^2/8+3\pi/8-1/4,\qquad
\mathcal D=1/(2b^2)+O(e). \tag{11}
$$
Let $A=\mathsf A(l,D_0)=-1+9\pi^2/128+3\pi/8$, $d_0=3\pi/8$. Equations (6) and (11) already determine the logarithmic term with bounded next error.

## 5. Integration without an undetermined overlap

Regard $f$ as a function of remaining angle $x$. If $f/e\to f_o$ at fixed $x>0$ and $f(es)\to f_i(s)$ at fixed $s\ge0$, (10) implies
$$
\frac1e\int_0^L f(x)\,dx\ \longrightarrow\
\int_0^L f_o(x)\,dx+\int_0^\infty f_i(s)\,ds. \tag{12}
$$
This is a conditional integration lemma. Its proof assumes the existence of both pointwise limits. We verify those limits independently below and apply the lemma only in §8. For fixed $s$ the bound (10) gives
$$
\limsup_{e\downarrow0}|f(es)|\le C\limsup_{e\downarrow0}\left[e(1+|\log(e(1+s))|)+(1+s)^{-2}\right]=C(1+s)^{-2}.
$$
For fixed $x>0$, dividing (10) by $e$ gives $\limsup |f(x)/e|\le C(1+|\log x|)$. Thus the two assumed limiting densities are integrable. On $[\eta,L]$ and, after scaling, $[0,R_*]$, bounded convergence applies for fixed $\eta>0,R_*>1$. For $eR_*<\eta<1/4$ the omitted middle satisfies
$$
e^{-1}\int_{eR_*}^{\eta}|f|\,dx
\le C\left[\eta(2+|\log\eta|)+(1+R_*)^{-1}\right].
$$
First pass to the limit on the two fixed intervals, then send $\eta$ down to zero and $R_*$ to infinity. The same estimate controls the overlap independently of the choice of intermediate cut. All limits below follow the moving zero from §2.

### Fixed-angle limits

For fixed $t<L$ the ODE is regular on $[0,t]$. Taylor expand in $e$ **holding the shooting parameters fixed**, with uniform errors on the smaller parameter ball for this fixed interval. Subtract the terms in (9) at those same parameters, then evaluate the remaining Taylor coefficients at $(l,D_0)$ by continuity. From here on, $b$ in a limiting formula denotes $2l$.

Write $r_2,p_2,j$ for the coefficients of $e^2$ in $r,p,\ell$. The coefficients of $e$ in $(Z,H)$ and $(u,Y)$ are the same pair $(z,H_o)$ by (7), and in $(v,J_v)$ they are $(v_o,Y_o)$. They all start at zero. Substitution in (1) gives
$$
\begin{aligned}
j&=1/(4c)-1/4-h^2,\qquad F_2=2j+l^2-6lR+3R^2+1+\cos(2t)-1/(4c)-r_2,\\
r_2'&=p_2+a_1V,\qquad p_2'=F_2+a_1F_1,\\
z'&=H_o-a_1h,\qquad H_o'=-z-(a_1-3R)c,\\
v_o'&=Y_o+a_1c,\qquad Y_o'=-v_o-(a_1-3R)h .
\end{aligned} \tag{13}
$$
For each forced oscillator with right-hand forcing $(f,g)$ the solution is $(cU+hV_*,-hU+cV_*)$ where $U=\int_0^t(cf-hg)$ and $V_*=\int_0^t(hf+cg)$. Separate $1/(4c)$ in the radial second forcing. It contributes $(ht+c\log c,ct-h\log c)/4$. The endpoint values obtained by this formula are
$$
\begin{aligned}
r_L&=r_2(L)=1/(3\pi)+1/6+\pi/8,\qquad
p_L=\lim_{x\downarrow0}(p_2+\tfrac14\log x)=-23/12+1/(3\pi)+3\pi/16,\\
h_L&=H_o(L)=v_o(L)=\sqrt3(1/\sqrt\pi-\sqrt\pi/4),\qquad
y_L=Y_o(L)=\sqrt{3\pi}/4 .
\end{aligned} \tag{14}
$$
The outer limits for $(f_p,f_Z,f_A,f_d)/e$ are $(p_2'-1/(4x),Z_o,A_o,Y_o')$. For explicit integrands set
$$
w_2=j-2lR+3R^2-2r_2,\quad a_2=W^2/4-w_2/2,\quad
k_2=6R^2-3r_2-1+1/(8c^3),\quad P_2=p_2-RV .
$$
The next coefficients of $G,B,E$ after $e^2(G_2,B_2,E_2)$ are
$$
\begin{aligned}
G_3&=P_2(W/2-F_1/4)+V[w_2/2-W^2/4-(F_2-RF_1+V^2-WF_1)/4],\\
B_3&=VP_2/2-WB_2,\\
E_3&=w_2F_1+WF_2-(R+W/2)WF_1-F_1[F_2-(R+W/2)F_1]/2\\
&\quad+2G_2V+3R[-\cos(2t)+5/(16c)] .
\end{aligned}
$$
Here the last bracket is the $r$ derivative at one of the regular geometric terms in (7). Multiplication in $I_Z,I_A$ gives
$$
\begin{aligned}
Z_o&=ha_1H_o-a_2-c[(a_1-3R)z+(k_2-3a_1R)c],\\
A_o&=(E_3+a_1E_2)c^2+2E_2cz+2(G_3+a_1G_2)ch-2G_2(cH_o-hz)\\
&\quad-(B_3+a_1B_2)h^2+2B_2hH_o .
\end{aligned} \tag{15}
$$
The first outer integral equals $p_L-\log L/4$ and the last equals $y_L$. The unscaled logarithmic subtraction in (9) integrates to $e\log((e^2+L^2)/e^2)/8=e(N+\log L)/4+o(e)$. Its $\log L$ cancels exactly.

## 6. Encounter limits, including the matching constants

On $x=es$ keep $b_e=2\lambda(e)$ and $B_e=(b_e^2+4s^2)^{1/2}$ in each singular leading term. Write $B_s=(b^2+4s^2)^{1/2}$ for the limit. In the next estimates all inner convergences are uniform on fixed compact $s$ intervals.

From (3) and $p(L)=0$, integration in $s$ gives $p/e\to P_i=s/(bB_s)$ and $F\to f_0=-b/B_s^3$. The clock has $(\alpha-1)/e\to a_i=3l/2-1/(4B_s)$. To fix the integration constants, consider the following remainders as functions of $x$.

| Function | Bound on absolute $x$ derivative |
|---|---|
| $(r-1-eR)/e^2$ | $C(M_x+e/\rho^2)$ |
| $(H+h)/e,\ (Y+h)/e$ | $C(1+e/\rho^2)$ |
| $(v-h)/e$ | $C(1+e/\rho^2)$ |

The first bound follows by (2) and $\alpha-1=O(e)$. For the second use (7)–(8), so the singular coefficient $O(e^2/\rho^3)$ is multiplied by $O(\rho)$. The last uses the bound on $J_v-c$. Hence the difference of each row between $x=\eta$ and $eR_*$ is at most the middle bound in §5 with a changed constant. This fixes the limiting values at large $s$ from (14). More explicitly, integrate each rescaled derivative from $R_*$ to bounded $s$, use compact convergence of that derivative, and let $\eta\downarrow0$, $R_*\to\infty$ in the bound on the initial value. This proves convergence of the functions, without differentiating a formal limiting expansion.

For the uncorrected inner radius $(r-1-eb_e)/e^2$ the limiting $s$ derivative is $-P_i$. The subtracted $eDc/e^2$ contributes $D_0s$ in the matching condition, with $D_0=-1/(2b)$. Thus
$$
\begin{aligned}
g&=eb_e+e^2G_i+o(e^2),\quad G_i=r_L-B_s/(4b),\\
\Delta^2/e^2&=B_e^2+eM+o(e),\quad M=2bG_i+4bs^2 .
\end{aligned} \tag{16}
$$
For $(H+h)/e,(Y+h)/e$ the limiting $s$ derivatives are $s/B_s^3$ and $s/B_s^3-3b^2s/B_s^5$ by (7)–(8). Their limits are
$$
H_i=h_L-1/(4B_s),\qquad Y_i=H_i+b^2/(4B_s^3).
$$
Integrate the two position equations from $s=0$, using (11), $Z(L)=0$, $u(L)/e^2\to A$ and $Gu+B Y=O(e^2)$ on compact inner intervals. Since $a_i-H_i=3l/2-h_L$,
$$
Z=es+e^2Z_1+o(e^2),\quad u=es+e^2U_1+o(e^2),\quad
Z_1=(3l/2-h_L)s,\quad U_1=Z_1+A-s/(4B_s).
$$
For $J_v$ integrate (9) from $t=0$. Its residual integral is $O(e)$ uniformly and the impulse tail is integrable. Therefore with $I=-1/B_s^3+3b^2/B_s^5$,
$$
J_v\longrightarrow\int_s^\infty I(\sigma)\,d\sigma=d_0-s/(b^2B_s)-s/B_s^3 .
$$
The limiting $s$ derivative of $(v-h)/e$ is the negative of this expression. Matching to $v_o(L)=h_L$ gives
$$
v=1+eV_i+o(e),\qquad V_i=h_L+(B_s-2s)/(4b^2)-1/(4B_s).
$$

## 7. Inner limits of the four actual residuals

For any fixed positive integer $j$, (16) gives
$$
e^j\Delta^{-j}=B_e^{-j}-e\,jM/(2B_s^{j+2})+o(e).
$$
Keeping $B_e$ until subtraction avoids an erroneous term of order $N$. In the smooth radial acceleration the angular-momentum correction is essential. Since $S=eB_e$ in the layer, $\ell=1+e\lambda+e/(2B_e)+O(e^2)$ by §2. Consequently
$$
\frac{\ell^2/r^3-(1-e^2)/r^2+e^2\cos(2t)}{e}
=2\lambda-b_e+\frac{1}{B_e}+O(e)\ \longrightarrow\ \frac1{B_s}.
$$
The outer terms cancel. The surviving $1/B_s$ comes from twice the angular-momentum correction. Expanding $-e(g+J)/\Delta^3$ in $p'/e$ leaves the following limit after deleting the leading $-b_e/(e B_e^3)$ and including the clock,
$$
P_{\mathrm{in}}=1/B_s-(G_i+2s^2)/B_s^3+3bM/(2B_s^5)+a_i f_0 .
$$
Thus $f_p(es)\to P_{\mathrm{in}}-s/[4(1+s^2)]$. In $I_Z/e$, the clock contributes $-a_i$ and the singular frequency contributes $-s^2/B_s^3$. Subtracting the outer term $-3l/2$ gives $f_Z(es)\to 1/(4B_s)-s^2/B_s^3$, of integral $1/8$.

Here is the termwise accounting for the other two residuals. All rows include the clock. In the first table the indicated subtractions are from (9). Products $O(e)$ below are on bounded $s$ intervals.

| Part of $I_A$ | Limit after subtraction |
|---|---|
| $3\alpha g^2 Zu/\Delta^5$ less $3b_e^2s^2/(e B_e^5)$ | $3b^2 B_s^{-5}\{s(Z_1+U_1)+s^2[a_i+2G_i/b-5M/(2B_s^2)]\}$ |
| $-3\alpha g^3 Zu/(r\Delta^5)$ | $-3b^3s^2/B_s^5$ |
| $-\alpha F^2 Zu/(e^2r^2\omega^2)$ | $-f_0^2s^2/4$ |
| $-\alpha G(ZY+Hu)/e^2$ | $-P_i f_0s/2$ |
| $-\alpha BHY/e^2$ less $-B_2 h^2$ | $-(P_i^2-D_0^2)/4$ |

For the first row use $Zu/e^2=s^2+es(Z_1+U_1)+o(e)$ and $g^2/e^2=b_e^2+2ebG_i+o(e)$. The fourth uses $G/e\to-P_i f_0/4$ and $(ZY+Hu)/e\to-2s$. The regular geometry times $Zu$ is $O(e)$, as are the remaining parts of $R_A$. The factor $w-1$ is $O(e)$ and $GP,BP^2=O(e^2)$ or smaller. Denote the sum by $A_i$.

| Part of $J_v'+h$ | Limit after removing its impulse |
|---|---|
| $-\alpha e^2v/\Delta^3$ less $-1/(e B_e^3)$ | $-(a_i+V_i)/B_s^3+3M/(2B_s^5)$ |
| $3\alpha e^2g^2v/\Delta^5$ less $3b_e^2/(eB_e^5)$ | $3b^2(a_i+V_i)/B_s^5+6bG_i/B_s^5-15b^2M/(2B_s^7)$ |
| $-3\alpha e^2 g^3v/(r\Delta^5)$ | $-3b^3/B_s^5$ |
| $-\alpha F^2v/(r^2\omega^2)$ | $-f_0^2/4$ |

Here $\alpha v=1+e(a_i+V_i)+o(e)$ and the smooth frequency cancels $h$ in the limit. The terms from $J^2,J$ are $O(e)$, as are $GJ_v$ and the remaining force terms. Denote the sum by $d_i$. The four limits now hold at every fixed $s\ge0$. Applying the limsup estimate from (10) to each complete residual gives the $C/(1+s)^2$ bound on each limiting sum. The middle-interval estimate in §5 controls the tails before passage to the limit. No claim of a uniform small remainder on the entire unbounded inner interval is needed.

## 8. Evaluation and conclusion

Write $\int_o$ for integration over $0\le t\le L$ and $\int_i$ for $0\le s<\infty$. Let
$$
p_c=p_L+\int_i[P_{\mathrm{in}}-s/(4(1+s^2))],\qquad Z_c=\int_o Z_o+1/8.
$$
With (10) proved in §4 and all pointwise limits obtained in §§5–7, we may now invoke (12). Applying it to the first two rows of (9) refines (5) by replacing its $O(e)$ with $e(p_c,Z_c)+o(e)$. Taylor expansion at $\theta_0$ costs $O(e^2N^2)=o(e)$. Thus
$$
\lambda=l-eN/(6\pi)+e\lambda_c+o(e),\quad
D=D_0+eN/8+eD_c+o(e),
\qquad \lambda_c=-2(p_c+Z_c)/(3\pi),\quad D_c=-Z_c-3\pi\lambda_c/4.
$$

For transparency the five integrals reduce to the following values. In the outer expressions expand (13)–(15) using the rotation formula, reduce $h^2=1-c^2$, and integrate $c^m h^n$ by $\tfrac12\mathrm B((m+1)/2,(n+1)/2)$. Differentiate in $m$ for the logarithmic moments. The terms containing $t$ are finite trigonometric polynomials times powers of $t$, integrated by parts. For the inner expressions substitute $s=b(1/y-y)/4$, $B_s=b(1/y+y)/2$, with positive weight $b(1+y^{-2})/4$ on $0<y\le1$. In the radial integral subtract $1/(4y)$ in the transformed density and add $\log(4/b)/4$, since $s\sim b/(4y)$ at zero. The remaining denominators divide constants times $(1+y^2)^6$. For example reduce $y^m$ by $y^2=(1+y^2)-1$ and use $\int_0^1(1+y^2)^{-1}dy=\pi/4$ and integration by parts. The [original evaluation](../finite-part/exactparts.py) uses symbolic integration. The [separate algebra check](algebra.py) verifies the values by explicit moment recurrences.
$$
\begin{aligned}
\int_o Z_o&=-\pi/2-1/(3\pi)+\log(2)/4+9\pi^2/128+11/12,\\
\int_o A_o&=\frac{\sqrt3}{3840\pi^{3/2}}\left[-4376\pi^2-615\pi^3-1280+(960\pi+180\pi^3)\log2+8080\pi+270\pi^4\right],\\
p_c-p_L&=\log(12\pi)/8+\pi/16+1/4+3\pi^2/64,\\
\int_i A_i&=\frac{\sqrt3}{3072\sqrt\pi}(-832-192\pi+27\pi^3+144\pi^2),\\
\int_i d_i&=\frac{\sqrt{3\pi}}{64}(-10\pi-3\pi^2-12).
\end{aligned}
$$

For the last two rows of (9), divide the Wronskian integral by $-H(L)=1-e(h_L-1/(4b))+o(e)$ and use $\int_o Y_o'=y_L$. With $b=2l$ and $A,d_0$ from (11) the result is
$$
\begin{aligned}
\mathcal A&=A+eN A_1+e A_c+o(e),&
\mathcal D&=d_0+eN d_1+e d_c+o(e),\\
A_1&=-2(9\pi^2/128-3/4)/(3\pi b),& d_1&=1/(4b),\\
A_c&=3D_0\lambda_c+(3l+3\pi D_0/4)D_c+\int_o A_o+\int_i A_i+A(h_L-1/(4b)),\\
d_c&=y_L+\int_i d_i-2\lambda_c/b^3 .
\end{aligned}
$$
Here the derivatives of the leading expressions in (11) account for all parameter shifts. The remaining integrals already multiply $e$ so their ordinary limiting values suffice. Both leading entries are positive. Therefore $0<ad=e^2\mathcal A\mathcal D<1$ for small $e$, and the exact relation is
$$
q_*+1=\pi/[2\arcsin(e\sqrt{\mathcal A\mathcal D})].
$$
Replacing the arcsine by its argument costs $O(e)$ in $q_*$. The quadratic Taylor terms in the reciprocal square root cost $O(eN^2)=o(1)$ after division by $e$. This proves the theorem with
$$
K_0=\frac{\pi}{2\sqrt{Ad_0}},\qquad
K_1=-\frac{K_0}{2}\left(\frac{A_1}A+\frac{d_1}{d_0}\right),\qquad
K_c=-1-\frac{K_0}{2}\left(\frac{A_c}A+\frac{d_c}{d_0}\right).
$$
The $o(1)$ also contains the two-scale limits in (12). The calculation does not assign those limits a rate. In particular it does not prove an $O(eN^2)$ remainder for the entire expression.
