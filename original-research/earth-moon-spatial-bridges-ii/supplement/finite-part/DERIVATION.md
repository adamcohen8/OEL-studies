# The finite term in the local resonance order

Preliminary calculation • 21 December 2026

Use $e=\sqrt\mu$, $N=\log(1/e)$ and natural logarithms. For the small positive exterior zeros in [the leading calculation](../origin/DERIVATION.md), my result is

$$
q_* = K_0/e+K_1 N+K_c+o(1),\qquad
(K_0,K_1,K_c)=(1.549735802073101\ldots,-0.268622452138917\ldots,0.553263179713253\ldots).
$$

The bound through the logarithm is in sections 1–3. Sections 4–6 evaluate the limit of the bounded remainder. This argument is local, with no uniqueness assumption on the finite-mass shooting zero. It gives no computable threshold for rounding and has not been externally reviewed.

## 1. Uniform control of the orbit

Use angle time $t=\phi/2$, $L=\pi/2$, $x=L-t$, $c=\cos t$, $h=\sin t$, $\rho=e+x$. Primes denote angle time. Write $H=\dot Z$ and $\alpha=2/(1+w)$ so that
$$
r'=\alpha p,\quad p'=\alpha F,\quad
\ell'=\alpha e^2 r\sin(2t)(\Delta^{-3}-1),\quad
Z'=\alpha H,\quad H'=-\alpha kZ,
$$
$$
F=\ell^2/r^3-(1-e^2)/r^2+e^2(\cos(2t)-(r+\cos(2t))/\Delta^3),\quad
k=(1-e^2)/r^3+e^2/\Delta^3,\quad \Delta^2=(r-1)^2+4rc^2.
$$

Take $\lambda,D$ in the fixed small parameter ball from the leading calculation, with $b=2\lambda>0$. Set
$$
R=b+Dc,\quad V=-Dh,\quad W=\lambda-2R,\quad F_1=-Dc,\quad
a_1=-W/2,\qquad S=(e^2 b^2+4x^2)^{1/2}.
$$
The initial values are $r=1+eR(0)$, $\ell=1+e\lambda$, $p=0$, $(Z,H)=(1,0)$. All constants below can be chosen independently of the parameters on this ball. We use the leading bounds $\Delta\asymp S\asymp\rho$, $|r-1|+|p|+|\ell-1|\le Ce$, $|\ell-1-e\lambda|\le Ce^2/\rho$.

Put $M_x=1+|\log\rho|$. Then
$$
r=1+eR+O(e^2),\qquad
p=eV+O(e^2 M_x+e^3/\rho^2).
$$
Indeed the errors in $r,p$ solve the unit oscillator with forcing bounded in the first component by $Ce^2$ and in the second by $C(e^2+e^2/\rho+e^3/\rho^3)$. Here the linear $-(r-1-eR)$ has been moved to the left. Integrate the second component once for the velocity and with the additional sine weight bounded by the remaining angle for the position. The seemingly large last term then costs at most $Ce^2$ in position.

Consequently $g=r-1=eb+O(e\rho)$ and $|\Delta^2-S^2|\le C(e+x^2)S^2$. Replacing the singular torque by $2e^2x/S^3$ costs at most $Ce^2[1+x(e+x^2)/\rho^3]$ pointwise, with integral $O(e^2)$. Thus
$$
\ell=1+e\lambda+e^2/(2S)+O(e^2),\qquad
\alpha=1+ea_1-e^2/(4S)+O(e^2).
$$
These are uniform estimates even at $x=0$. Expansion of $p'$ now gives
$$
p'=e F_1-e^3 b/S^3+ e^2/(2S)+O(e^2+e^3/\rho^2).
$$
The angular momentum term gives $e^2/S$. The direct term $-2e^2c^2/\Delta^3$ gives $-e^2/(2S)$ up to the stated error, using $4x^2=S^2-e^2b^2$. The relative error in the gap term costs $O(e^3/\rho^2)$ since $e/\rho$ is bounded.

The exact endpoint integrand for $Z(L)$ from variation of constants is
$I_Z=h(\alpha-1)H-c(\alpha k-1)Z$. With $(Z,H)=(c,-h)+O(e)$ uniformly,
$$
I_Z=e(W/2+3Rc^2)+e^2(1/(4S)-x^2/S^3)+O(e^2+e^3/\rho^2).
$$
For example replacing $cZ$ by $x^2$ costs $O(x^4+ex)$ before multiplying by $e^2/S^3$. The two apparent logarithms combine into $e^4b^2/(4S^3)$, of integral $O(e^2)$. Integrating both shooting equations gives
$$
p(L)/e=-D-1/(4\lambda)+eN/4+O(e),\qquad
Z(L)/e=D+3\pi\lambda/4+O(e).
$$
At any nearby zero, with $l=1/\sqrt{3\pi}$ and $D_0=-3\pi l/4$, the nonsingular limiting Jacobian first gives distance $O(eN)$ and then
$$
\lambda=l-eN/(6\pi)+O(e),\qquad D=D_0+eN/8+O(e).
$$
The quadratic Taylor error $O(e^2N^2)$ is $o(e)$.

## 2. Bounds on both stability entries

Use $G,B,E,\mathcal R$ exactly as in [section 3 of the leading note](../origin/DERIVATION.md). Write $(u,Y)$ for the transformed horizontal position column and $(v,J_v)$ for its velocity column. Their initial values are $(1,0)$ and $(0,1)$. Here $v$ denotes displacement in the second column. The two positive quantities to expand are $\mathcal A=u(L)/e^2$ and $\mathcal D=J_v(L)$. The horizontal diagonal entries are $-e^2\mathcal A,-\mathcal D$.

We work at a shooting zero. The leading estimates give $H+h,Y+h=O(e)$, $u(L)=O(e^2)$, $Z(L)=0$. Integrating the position equations back from $L$ gives
$$
Z-c=O(ex),\qquad u-c=O(ex+e^2).
$$
In fact $B=O(e^2)$, $G=O(e^2+e^4/\rho^3)$ and the position derivatives differ from $-h$ by $O(e)$. For the second column $v-h=O(e)$ and $J_v-c=O(e+e^2/\rho^2)$. To see this, the coefficient matrix has bounded integral norm, so the column is bounded. The velocity forcing against the unit oscillator is at most $C(e+e^2/\rho^3)$, and the position forcing is $O(e)$. Integration with the sine weight gives the displacement estimate.

Use the error envelope
$$
\mathcal B_e(x)=e M_x+e^2/\rho^2,\qquad \int_0^L\mathcal B_e\,dx=O(e).
$$
The velocity equation satisfies
$$
J_v'=-h+I_d+O(\mathcal B_e),\qquad
I_d=e^2(-S^{-3}+3e^2b^2 S^{-5}).
$$
For the two singular terms the replacement of the gap, separation, clock and displacement costs $C(e+x^2+\rho)e^2/\rho^3$. The remainder of the geometry uses the exact cancellation below. The force square is bounded by $C(e^2+e^6/\rho^6)$, within the envelope. Integrating $I_d$ gives $1/(2b^2)+O(e^2)$.

For the position column the scaled Wronskian derivative is
$$
I_A=\alpha [E Zu-G(ZY+Hu)-BHY]/e^2,\qquad
\int_0^L I_A\,dt=-H(L)\mathcal A.
$$
Set
$$
E_2=WF_1-F_1^2/4+3(\cos(2t)-1/(8c)),\quad
G_2=V(W/2-F_1/4),\quad B_2=V^2/4.
$$
Then
$$
I_A= E_2 c^2+2G_2ch-B_2h^2+3e^2 b^2 x^2/S^5+O(\mathcal B_e).
$$

Here are details controlling possible extra logarithms.

* With $J=2c^2$, $2gJ/\Delta^5-g/(r\Delta^3)=-g^3/(r\Delta^5)$. After weighting by $Zu$ this costs $O(e^3/\rho^3)$. The $J^2,J$ terms have size $O(1/\rho)$ before weighting. For $x\ge e$ replace $\Delta/(2c)$ by one with error $O(e+e^2/x^2)$ and use $Zu-c^2=O(ex^2+e^2x)$. For $x<e$ both weighted expressions are bounded by $Ce$. The indirect term is smooth.
* In $3\alpha g^2Zu/\Delta^5$ use $|Zu-x^2|\le C(ex^2+e^2x+x^4)$ and $g-eb=O(e\rho)$. The difference from the displayed kernel is $O(e^2/\rho^2)$.
* In the remaining terms $p/(er)-V=O(\mathcal B_e)$, $(w-1)/e-W=O(e/\rho)$ and $F/e-F_1=O(e/\rho+e^2/\rho^3)$. The last two errors are multiplied by at least one power of $\rho$ in the linear contributions. Even the square of the force error times $\rho^2$ is $O(e^2+e^4/\rho^4)$. These estimates also cover $2GP+BP^2$ in $E$, where $P=p/r$.

The localized kernel integrates to $1/8+O(e^2)$ for all $b$ in the ball. With $H(L)=-1+O(e)$ the entries are therefore
$$
\mathcal A=3\lambda D+3\pi D^2/8+3\pi/8-1/4+O(e),\qquad
\mathcal D=1/(2b^2)+O(e).
$$

## 3. Bounded error through the logarithm

From here on use $b=2l$, $D=D_0$ in coefficient formulas. Put
$$
A=-1+9\pi^2/128+3\pi/8,\quad d=3\pi/8,\quad
A_1=-2(9\pi^2/128-3/4)/(3\pi b),\quad d_1=1/(4b).
$$
Sections 1 and 2 give $(\mathcal A,\mathcal D)=(A,d)+eN(A_1,d_1)+O(e)$. Since both leading entries are positive, expanding the exact relation $q_*+1=\pi/(2\arcsin(e\sqrt{\mathcal A\mathcal D}))$ proves
$$
\left|q_*-K_0/e-K_1N\right|\le C,\qquad
K_0=\pi/(2\sqrt{Ad}),\quad K_1=-K_0(A_1/A+d_1/d)/2
$$
for sufficiently small positive $e$. This bound is independent of the finite-term integration below. Its constant and range are existential.

## 4. Separating the two scales

For any residual density $f_e=O(\mathcal B_e)$ with limits $f_e(x)/e\to f_o(x)$ for fixed $x>0$ and $f_e(es)\to f_i(s)$ for fixed $s$, we have
$$
e^{-1}\int_0^L f_e(x)\,dx\longrightarrow \int_0^L f_o(x)\,dx+\int_0^\infty f_i(s)\,ds.
$$
Split at $\sqrt e$. On the outer interval $e/\rho^2\le1$ gives domination after division by $e$. On the inner interval the term $eM_x$ integrates to $O(\sqrt e(1+N))$ in $s$ and the other term is bounded by $(1+s)^{-2}$. Truncation at fixed $s$ followed by a tail estimate proves the formula. In all leading subtractions use the **current** $\lambda,D$ before taking limits. Replacing them prematurely by their limits would lose the logarithm.

For $I_A$ and $J_v'$ subtract the displayed leading densities in section 2. For $I_Z/e$ subtract the first-order density in section 1. For $p'/e$ subtract
$$
F_1-e^2 b/S^3+ex/[4(e^2+x^2)].
$$
The last subtraction has integral $e(N+\log L)/4+o(e)$ and differs from $e/(2S)$ by $O(e^2/\rho^2)$. The bounds above apply to all four residuals. Tails lost by cutting the leading impulsive integrals off at $L$ cost $O(e^2)$.

### Fixed-angle coefficients

At fixed $t<L$ ordinary smooth dependence supplies the coefficients below. Here $r_2,p_2,j$ multiply $e^2$ in $r,p,\ell$. The first-order terms in $(Z,H)$ and $(u,Y)$ coincide and are denoted by $(z,H_o)$, while those in $(v,J_v)$ are $(v_o,Y_o)$. All corrections to the initial values vanish.
$$
\begin{aligned}
j&=1/(4c)-1/4-h^2,\\
F_2&=2j+l^2-6lR+3R^2+1+\cos(2t)-1/(4c)-r_2,\\
r_2'&=p_2+a_1V,\qquad p_2'=F_2+a_1 F_1,\\
z'&=H_o-a_1h,\qquad H_o'=-z-(a_1-3R)c,\\
v_o'&=Y_o+a_1c,\qquad Y_o'=-v_o-(a_1-3R)h.
\end{aligned}
$$
Integration with the unit oscillator gives
$$
r_L=r_2(L)=1/(3\pi)+1/6+\pi/8,\qquad
p_L=\lim_{x\to0}(p_2+\log(x)/4)=-23/12+1/(3\pi)+3\pi/16,
$$
$$
h_L=H_o(L)=v_o(L)=\sqrt3(1/\sqrt\pi-\sqrt\pi/4),\qquad y_L=Y_o(L)=\sqrt{3\pi}/4 .
$$

### Encounter coefficients

Now set $x=es$, $B_s=\sqrt{b^2+4s^2}$. With the leading terms still using the current parameters, the corrections on compact $s$ intervals are
$$
\begin{aligned}
p/e&\to P_i=s/(bB_s),\quad F\to f_0=-b/B_s^3,\\
(r-1-eb)/e^2&\to G_i=r_L-B_s/(4b),\\
(\Delta^2/e^2-B_s^2)/e&\to M=2bG_i+4bs^2,\\
(\alpha-1)/e&\to a_i=3l/2-1/(4B_s).
\end{aligned}
$$
For the radius limit subtract $1+eR$ first. At $x=eS_0$ its scaled second-order residual differs from that at a fixed small $\eta>eS_0$ by at most $C[\eta(1+|\log\eta|)+1/(1+S_0)]$ by section 1. Thus its large-$s$ matching value is $r_L$. Integration of $-P_i$ gives $G_i$ since $D_0=-1/(2b)$. The formula for $P_i$ follows by integration from $p(L)=0$.

For the shooting corrections the vertical inner density is $1/(4B_s)-s^2/B_s^3$ with integral $1/8$. The radial inner density before the logarithmic subtraction is
$$
P_{\rm in}=1/B_s-(G_i+2s^2)/B_s^3+3bM/(2B_s^5)+a_i f_0 .
$$
Use $\operatorname{FP}\int P_{\rm in}=\lim_{R'\to\infty}(\int_0^{R'}P_{\rm in}\,ds-\log(R')/4)$. Equivalently subtract $s/(4(1+s^2))$ inside the integral. The outer radial contribution is $p_L-\log(L)/4$, cancelling the $\log L$ from the integrated subtraction.

## 5. Column corrections in the encounter

The limits of $(H+h)/e$ and $(Y+h)/e$ are respectively
$$
H_i=h_L-1/(4B_s),\qquad Y_i=H_i+b^2/(4B_s^3).
$$
Indeed the inner forcing in $H'$ relative to the reference is $-s/B_s^3$ and the extra term in $Y'$ is $3b^2s/B_s^5$. The matching constants are both $h_L$. For either derivative the forcing difference from the reference is bounded by $C(e+e^2/\rho^2)$, so that the scaled change between $\eta$ and $eS_0$ is $O(\eta+1/(1+S_0))$. This justifies taking the matching value from the outer solution. Integrating the position equations from the endpoint now gives
$$
(Z-es)/e^2\to Z_1=(3l/2-h_L)s,\qquad
(u-es)/e^2\to U_1=Z_1+A-s/(4B_s).
$$
For the velocity column put $I=-1/B_s^3+3b^2/B_s^5$. Integrating the localized impulse gives $J_v\to\int_s^\infty I(\sigma)d\sigma=d-s/(b^2 B_s)-s/B_s^3$. The displacement satisfies
$$
(v-1)/e\to V_i=v_o(L)+(B_s-2s)/(4b^2)-1/(4B_s).
$$
The same matching estimate holds for $v'$ by the bound on $J_v-c$. Integrating the limiting impulse twice contributes $\int_s^\infty(\sigma-s)I(\sigma)d\sigma$.

After subtraction, the inner densities for the two entries are therefore
$$
\begin{aligned}
A_i={}&-f_0^2s^2/4-P_i f_0s/2-(P_i^2-D_0^2)/4-3b^3s^2/B_s^5\\
&+3b^2 B_s^{-5}[s(Z_1+U_1)+s^2(a_i+2G_i/b-5M/(2B_s^2))],\\
d_i={}&I(a_i+V_i)+3M/(2B_s^5)+6bG_i/B_s^5-15b^2M/(2B_s^7)-3b^3/B_s^5-f_0^2/4 .
\end{aligned}
$$
The $D_0^2/4$ removes the overlap of the ordinary position integrand. The cubic terms are the residual of the geometric cancellation in section 2.

## 6. Evaluation and order conversion

[constant.py](constant.py) records the full outer densities. In particular $Z_o$ is the coefficient of $e^2$ in $I_Z$, and $A_o$ is the coefficient of $e$ in $I_A$ at fixed $x>0$. The separated position kernel is $O(e^2)$ there. [exactparts.py](exactparts.py) integrates by beta integrals and their derivatives, elementary moments, and the substitution $s=b(1/y-y)/4$ on the half-line. The latter gives the radial endpoint correction $\log(4/b)/4$ after removing $1/(4y)$. Symbolic results and numerical quadrature agree.

| Contribution | Value |
|---|---:|
| $\int Z_o$ | 0.107010399068755 |
| $\operatorname{FP}\int P_{\rm in}$ | 1.362691814105101 |
| $\int A_o$ | −0.477492121511157 |
| $\int A_i$ | 0.261862544652581 |
| $\int d_i$ | −3.502882805434212 |

Set $p_c=p_L+\operatorname{FP}\int P_{\rm in}$ and $Z_c=\int Z_o+1/8$. Solving the two shooting equations for the coefficients of $e$ after removing $eN$ gives
$$
\lambda_c=-2(p_c+Z_c)/(3\pi),\qquad D_c=-Z_c-3\pi\lambda_c/4.
$$
In $\mathcal A,\mathcal D$ the corresponding coefficients are
$$
\begin{aligned}
A_c&=3D_0\lambda_c+(3l+3\pi D_0/4)D_c+\int A_o+\int A_i+A(h_L-1/(4b)),\\
d_c&=y_L+\int d_i-2\lambda_c/b^3 .
\end{aligned}
$$
The last term in $A_c$ accounts for dividing by $-H(L)$. Explicitly,
$$
\begin{aligned}
A_c={\sqrt3\over61440\sqrt\pi}\big[&
-51200-16256\pi+7200\pi^2-1080\pi^3+135\pi^4\\
&+7680\log(48\pi)+720\pi^2\log(16/(3\pi))\big],\\
d_c={\sqrt{3\pi}\over256}&[-72\pi-64+16\log(48\pi)+3\pi^2].
\end{aligned}
$$
Finally the arcsine contributes only $O(e)$ beyond its linear approximation in the order formula, while the second-order product terms cost $O(eN^2)=o(1)$. Hence
$$
\boxed{K_c=-1-\frac{K_0}{2}(A_c/A+d_c/d)=0.5532631797132532416983\ldots .}
$$
The $-1$ is from the order convention. The two-scale limit gives $o(1)$ after the constant. I have no explicit rate bound on that final residual. See the numerical comparison.
