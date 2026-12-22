# Why the local transition order scales like the inverse square root of mass fraction

Preliminary derivation · 21 December 2026

For the exterior retrograde branch at its vertical doubling, the small-mass calculation gives

$$
\boxed{\lim_{\mu\downarrow 0}\sqrt\mu\,q_*(\mu)
=\frac{\pi}{2\sqrt{(3\pi/8)\left(-1+9\pi^2/128+3\pi/8\right)}}
=1.54973580207310\ldots .}
$$

The number follows from the equations, with no fitted constants. Two effects matter. The vertical and radial position variations agree through first order in $\sqrt\mu$ at the selected crossing. Their residual mismatch is proportional to $\mu$. A short close pass contributes a finite term to that mismatch and sets the limiting radial velocity response. The angle is proportional to the square root of the mismatch.

This is a local asymptotic argument. It selects a solution near the limiting orbit and uses the same resonance convention as the previous investigation. Identification with the continued finite-mass branch is numerical. Global arrival from L₂, monotonicity over the full mass range, and an error bound for rounding to an integer are separate questions.

## 1. Work at fixed angle

Use the normalized circular restricted problem. In primary-centered rotating coordinates write

$$
x+\mu=-r\cos\phi,\qquad y=r\sin\phi,\qquad
\Delta^2=(r-1)^2+2r(1+\cos\phi).
$$

The orbit travels clockwise from opposition to conjunction. Put $p=\dot r$, $w=\dot\phi-1$, $\ell=r^2w$ and $\omega=1+w$. Then

$$
U=\frac{1-\mu}{r}+\mu\left(\frac1\Delta+r\cos\phi\right),\qquad
\mathcal H=\tfrac12 p^2+\frac{\ell^2}{2r^2}+\ell-U .
$$

The indirect term accounts for the acceleration of the primary. The constant omitted from the rotating Hamiltonian has no effect. Along the planar orbit

$$
\dot p=F=rw^2+U_r,\qquad
\dot\ell=\mu r\sin\phi\,(\Delta^{-3}-1),\qquad
\ddot Z=-k Z,\quad k=(1-\mu)/r^3+\mu/\Delta^3.
$$

Here $Z$ is a vertical variation with initial data $(1,0)$. Start with $p(0)=0$. At the first crossing $\phi(T)=\pi$, require $p(T)=Z(T)=0$. Reflection gives the planar orbit with vertical half-trace $-1$. The branch of interest passes outside the secondary, so $r(T)>1$.

## 2. The encounter sets the scale of the orbit

Write $\epsilon=\sqrt\mu$, $t=\phi/2$, $L=\pi/2$, $x_c=L-t$. Dots below still denote physical nondimensional time derivatives. The conversion to angle time multiplies derivatives by $\alpha=2/\omega$.

Use initial data $\ell(0)=1+\epsilon\lambda$ and $r(0)=1+\epsilon(2\lambda+D)$. Away from conjunction the first-order solution is

$$
\begin{aligned}
r &= 1+\epsilon R+o(\epsilon), &R&=2\lambda+D\cos t,\\
p &= \epsilon P_1+o(\epsilon), &P_1&=-D\sin t,\\
w &= 1+\epsilon W_1+o(\epsilon), & W_1&=-3\lambda-2D\cos t,\\
F &= \epsilon F_1+o(\epsilon), & F_1&=-D\cos t .
\end{aligned}
$$

Indeed $R''+R=2\lambda$ to this order. Write $b=2\lambda>0$. A passage at distance $b\epsilon$ lasts order $\epsilon$, with radial acceleration of order one. Its impulse can balance the order-$\epsilon$ incoming radial speed. This balance motivates the scaling.

In the layer $x_c=\epsilon s$, $\Delta/\epsilon\to\sqrt{b^2+4s^2}$. The radial impulse to conjunction, divided by $\epsilon$, tends to

$$
-\int_0^\infty\frac{b\,ds}{(b^2+4s^2)^{3/2}}=-\frac1{2b}.
$$

The vertical position at the crossing sees a weaker effect. Variation of constants for $(Z,\dot Z)$ at fixed angle gives the first-order endpoint equations

$$
\frac{p(T)}{\epsilon}\to-D-\frac1{4\lambda},\qquad
\frac{Z(T)}{\epsilon}\to\int_0^L\left(\frac{W_1}2+3R\cos^2t\right)dt
=\frac{3\pi\lambda}{4}+D .
$$

The extra vertical forcing is weighted by both the unperturbed vertical position and the Green function at the crossing. Its position effect is $O(\epsilon^2\log(1/\epsilon))$. Setting the two limits to zero determines

$$
\lambda_0=\frac1{\sqrt{3\pi}},\quad
b_0=\frac2{\sqrt{3\pi}},\quad D_0=-\frac{3\pi\lambda_0}4.
$$

In particular $T=L+o(\epsilon)$ because $\int_0^L W_1\,dt=0$ at this root.

### Control of the singular endpoint

Here are details of the limiting shooting argument. Take a small closed parameter ball about $(\lambda_0,D_0)$. On a fixed interval ending before conjunction, ordinary smooth dependence gives the outer solution. On the remaining short interval keep $(r-1)/\epsilon$ bounded away from zero. Then $\Delta$ is comparable to $x_c+\epsilon$. In the equations for $p/\epsilon$ and $(\ell-1)/\epsilon$, the secondary terms are bounded up to constants by

$$
\frac{\epsilon^2}{(x_c+\epsilon)^3}
+\frac{\epsilon}{x_c+\epsilon}+\epsilon,\qquad
\frac{\epsilon x_c}{(x_c+\epsilon)^3}+\epsilon
$$

respectively. Their integrals are bounded uniformly. The remaining scaled forces have at most linear growth on bounded sets to leading order. Thus the scaled velocities stay bounded, and the change of scaled radius over the short interval is bounded by a constant times its length. Choosing that length small closes the positive-gap assumption, since the outer scaled radius approaches $2\lambda>0$. The radius limit is uniform up to the endpoint. Splitting at a fixed multiple of $\epsilon$ and then increasing that multiple gives the stated impulse. In the angular momentum equation the accumulated change in scaled momentum is $O(\epsilon/(x_c+\epsilon))$.

For the vertical system $\mu/\Delta^3$ has bounded integral. Applying variation of constants to the difference from $(\cos t,-\sin t)$, its forcing on the reference solution has integral $O(\epsilon)$ since $\cos t\le x_c$. The difference is uniformly $O(\epsilon)$ by the integral inequality. In the endpoint position integral the extra factor $\cos t$ gives the logarithmic bound above. These estimates are uniform on the parameter ball. The limiting two-component shooting function has a simple zero with Jacobian determinant $3\pi/2$ in the variable order $(\lambda,D)$. Uniform convergence preserves its nonzero boundary degree on any sufficiently small fixed ball, giving nearby zeros for small positive $\epsilon$. This argument needs no uniqueness assertion at finite mass.

## 3. Cancel the common radial and vertical motion

At fixed energy and fixed angle let $u=\delta r$ and $v=\delta p$. Eliminate $\delta\ell=(Fu-pv)/\omega$ and differentiate the angle-time equations. Expressing the result along the base orbit in physical time gives

$$
\dot u=\alpha_h u+\beta v,\quad \dot v=\gamma u-\alpha_h v,
$$

$$
\alpha_h=\frac{2pw}{r\omega}-\frac{pF}{r^2\omega^2},\qquad
\beta=1+\frac{p^2}{r^2\omega^2},\qquad
\gamma=-3w^2+U_{rr}+\frac{4wF}{r\omega}-\frac{F^2}{r^2\omega^2}.
$$

The useful change of variable is $Y=v+P u$ with $P=p/r$. It is the identity at both symmetric endpoints. Define $B=P^2/\omega^2$ and

$$
\begin{aligned}
G &= P\left(\frac{w-1}{\omega}-\frac{F/r+P^2}{\omega^2}\right),\\
\mathcal R &= \frac{(r+\cos\phi)^2}{\Delta^5}
-\frac{r+\cos\phi}{r\Delta^3}+\frac{\cos\phi}{r},\\
E &= \frac{2(w-1)F}{r\omega}-\frac{F^2}{r^2\omega^2}
+2GP+BP^2+3\mu\mathcal R .
\end{aligned}
$$

Direct substitution gives $\dot u=G u+(1+B)Y$, $\dot Y=(-k+E)u-GY$. Thus the entire leading vertical frequency is common to both systems. In particular the following identity is exact for the radial position column with initial data $(u,Y)=(1,0)$.

$$
\frac{d}{d\tau}(Z Y-\dot Z u)
=E Zu-G(ZY+\dot Z u)-B\dot Z Y ,
$$

where $\tau$ is nondimensional physical time. The left integral is $-\dot Z(T)u(T)$ at the selected zero. Cartesian section coordinates reverse the radial sign at opposition only, so the first horizontal diagonal entry is $a=-u(T)$.

## 4. Evaluate the two columns

The coefficients of the transformed first-order equations have uniformly bounded integrals, including the encounter. For the position column the difference from $(\cos t,-\sin t)$ is uniformly $O(\epsilon)$ by the same reference-solution estimate as for the vertical column. In particular $|Z|+|u|\le C(x_c+\epsilon)$. Put $g=r-1$ and $J=1+\cos\phi=2\cos^2t$.

Divide the Wronskian integral by $\epsilon^2$. First separate $3g^2 Zu/\Delta^5$. All other terms admit the outer limit under the integral. For example $|F|\le C[\epsilon+\epsilon^3/(x_c+\epsilon)^3]$. Multiplication by $Zu$ controls $F^2/\epsilon^2$ and multiplication by $ZY+\dot Zu$ controls $G/\epsilon^2$. In $\mathcal R$ the remaining numerators are $2gJ+J^2$ and $g+J$, with $J=O(x_c^2)$. The resulting weighted terms are bounded. The outer limit of the regular part of $\mathcal R$ is $\cos(2t)-1/(8\cos t)$.

These bounds also give $u(T)=O(\epsilon^2)$ since the separated term has bounded scaled integral and $\dot Z(T)\to-1$. In the layer both $Z/\epsilon$ and $u/\epsilon$ consequently tend to $s$ by integrating back from the endpoint. The separated inner integral is dominated by a constant times $(1+s)^{-3}$ in the rescaled variable. It contributes

$$
3\int_0^\infty\frac{b_0^2s^2}{(b_0^2+4s^2)^{5/2}}\,ds=\frac18 .
$$

With $c=\cos t$, $h=\sin t$ the four ordinary integrals over $[0,L]$ are

| Integrand | Integral |
|---|---:|
| $(W_1 F_1-F_1^2/4)c^2$ | $-1/2+63\pi^2/1024$ |
| $2P_1(W_1/2-F_1/4)ch$ | $-1/4+9\pi^2/512$ |
| $-P_1^2 h^2/4$ | $-9\pi^2/1024$ |
| $3\cos(2t)c^2-3c/8$ | $3\pi/8-3/8$ |

Adding the inner term yields

$$
-a/\mu\to A=-1+9\pi^2/128+3\pi/8=0.872053804547768\ldots .
$$

For the other column start at $(0,1)$. Its outer limit is $(\sin t,\cos t)$ and its position tends uniformly to one in the layer on compact $s$ intervals. The velocity just before the layer tends to zero in the matching limit. In $-k+E$ only two impulse terms survive. The second diagonal in Cartesian coordinates has the same endpoint sign reversal as the first, so

$$
-d\to\int_0^\infty\left[-\frac1{(b_0^2+4s^2)^{3/2}}
+\frac{3b_0^2}{(b_0^2+4s^2)^{5/2}}\right]ds
=\frac1{2b_0^2}=\frac{3\pi}8.
$$

## 5. Convert stability to order

The fixed-energy half-map preserves area. Reflection makes the full horizontal half-trace $H=2ad-1$. The selected resonance has $H=-\cos(\pi/(q_*+1))$, giving

$$
q_*+1=\frac{\pi}{2\arcsin\sqrt{ad}},\qquad
ad=\frac{3\pi}{8}A\mu+o(\mu).
$$

This proves the stated leading limit within the local scaling regime. Dropping just the $1/8$ contribution while retaining the correct velocity impulse would give 1.67438 instead. The finite-mass numerical checks and formal next correction are separate from this leading argument.
