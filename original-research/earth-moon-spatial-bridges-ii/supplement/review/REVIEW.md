# Mathematical review and independent numerical checks

22 December 2026 · Internal, AI-assisted review

## Which implications survive scrutiny?

- The trace inversion follows from a symplectic two-dimensional block on the Jacobi section. Fixing the Jacobi constant before differentiating is essential. A raw fixed-time x derivative alone does not give the asserted index. The paper explicitly introduces the crossing and energy corrections.
- The lift requires an oriented anchor and a connected elliptic interval. The arccosine by itself leaves two signs and an integer ambiguity. Sampling supports the anchor assignment without certifying the whole band. The horizontal resonance choice and the branch direction remain separate hypotheses outside the proved neighborhood.
- The local proof at q = 14 needs the quadratic cancellation and the divided vertical derivative, since a reflection in u has not been established. The proof uses a primitive fifteenth root, and the vertical shear is nonzero. The explicit interval bounds apply to the root and Taylor coefficients. The implicit-function neighborhood has no reported numerical radius. No validated long continuation follows from this calculation.
- Keeping the displacement and velocity contributions separate in the close passage recovers the finite 1/8 contribution to the former. The leading term is sensitive to this contribution. The order conversion uses a natural logarithm in 1/√μ, with the constant −1 retained. Changing to log(1/μ) would halve the logarithmic coefficient.

## A separate evaluation of the finite terms

The direct calculation in densities.py uses the unexpanded fixed-angle variations. It integrates the regularized outer correction with DOP853, subtracting the logarithmic velocity term, and evaluates the four residual densities after the leading terms are removed. It evaluates the encounter on a half-line and uses split Gaussian quadrature. It shares the proposed asymptotic fields, so it checks the algebra and integration without proving uniform remainder estimates.

| Nodes | ε for coefficient extraction | K₀ | K₁ | Kc |
|---:|---:|---:|---:|---:|
| 72 | 10⁻²² | 1.5497358020731014 | −0.2686224521389172 | 0.553263179709533 |
| 128 | 10⁻²⁵ | 1.5497358020731014 | −0.2686224521389172 | 0.553263179713253 |

Both agree with the symbolic constant within 4 × 10⁻¹². The two resolutions vary together. Their difference is a sensitivity check and gives no rigorous quadrature enclosure.

## Three new masses outside the original comparison

The Cartesian calculation differentiates the public OEL force symbolically, checks sampled force and Hessian values, solves the vertical and planar conditions, and reconstructs the horizontal trace by time reversal. The Newton guesses use the earlier 10⁻¹⁸ root scaled toward the circular limit. No cutoff coefficients enter the orbit solves. The symbolic expression uses smooth point-mass distances. The minimum sampled expansion-center distance exceeds 2 × 10⁻¹¹, above the implementation floor of 10⁻¹². This is a diagnostic, with no interval enclosure between centers.

We used 65-digit decimal arithmetic, 62-digit matrix solves and Taylor orders 56, 62 and 70. The first diagnostic expected the absolute cutoff spread to be below 10⁻²² and failed at 10⁻²¹ mass. We added order 70 and retained all three results. The largest difference was 2.034 × 10⁻²⁰ order at q near 4.90 × 10¹⁰. The smallest three-term residual was 6.282 × 10⁻¹⁰. Thus the numerical spread was less than four parts in 10¹¹ of that residual. The subsequent check uses a post hoc relative diagnostic, documented here to avoid presenting it as a prospective acceptance test. A shared systematic error remains possible.

Solving a three-by-three system with columns 1/ε, log(1/ε), 1 and no fixed coefficients gives 1.5497358020731012743, −0.26862245604704024 and 0.5532632699980778. The discrepancies in the latter two terms are approximately 3.91 × 10⁻⁹ and 9.03 × 10⁻⁸. Three observations leave no degrees of freedom for a fit test. The residuals in Table 3 compare against analytical values computed before the new runs.

## Response to the separate reader

The [first review summary](SECOND-READER.md) covers the original mathematical notes. The order18 folder also contains the **order-14** local calculation. The original notes are retained as working derivations. These qualifications apply to the earlier derivations.

**Invertibility.** A bound ‖I − MJ‖ < 1 already implies MJ invertible by the Neumann series, hence both square matrices invertible. The two-by-two determinant plays a different role in the short-family equations. For an explicit independent check, [invertibility.py](../order18/invertibility.py) uses the three-by-three interval determinant on the box and exact rational arithmetic for the binary values of the preconditioner. It gives 3.46787 < det J < 3.46848 and 0.28833608 < det M < 0.28833610. Both exclude zero. This addresses the fixed-point concern.

**Spectral isolation.** On the section extended by the Jacobi level, the derivative of the vertically reflected return at the coincidence is block triangular with the additional eigenvalue 1. Its planar eigenvalues are λ and its conjugate, λ = exp(14πi/15). The vertical block has both eigenvalues +1 after reflection. The distance of λ from its conjugate is 2 sin(π/15) > 0.415. Its distance from +1 is 2 cos(π/30) > 1.98. Disks of radius 0.1 about each of the two simple roots are disjoint, exclude +1 and contain no other fifteenth roots of unity. Continuity of the spectral projections gives one simple eigenvalue in each disk near the coincidence. At the short junction the derivative of the mixed path at fixed mass in u has height derivative O(√δ), energy derivative tending to zero and x derivative tending to one. Its limiting projection on the horizontal pair is therefore nonzero. Applying the projection to the tangent fixed by the fifteenth iterate forces the continued pair to be the same fifteenth roots. This argument supplies no explicit size of the spectral neighborhood.

**Location of the junction.** The reviewer raises a distinction between the minimum and the junction. By definition u = x − xₛ(z,μ), and after dividing the vertical equation the energy is unique. Thus u = 0 on the mixed closure identifies the repeated short solution exactly, regardless of the horizontal minimum. The minimizing point of z² = h(u,δ) can be shifted by O(δ). Centering at that minimum is useful for the normal form only. The figure uses the leading terms and does not assert equality of these locations for finite δ.

**Remainder and branch choice.** The proposed expansion should be read along any sequence of shooting zeros confined to the original small neighborhood of the limiting simple zero. The degree argument alone cannot prove selection of a particular global continuation. In the angle convention w = φ̇ − 1, ω = 1 + w. Opposition reverses both radial section coordinates and conjunction preserves both, so a = −u(T), d = −Jᵥ(T) in the notation of the finite-term calculation.

For the splitting lemma, if a common bound |fε| ≤ C[ε(1+|log(ε+x)|) + ε²/(ε+x)²] really holds along the sequence, it is sufficient with the two pointwise limits. In the outer portion x ≥ √ε the quotient by ε is dominated by C′(1+|log x|). In the inner portion x = εs up to s = 1/√ε the integral of the first term is O(√ε(1+|log ε|)). The remaining tail from s = R is at most C/(1+R). More generally, in the intermediate interval Rε ≤ x ≤ η the scaled integral is bounded by C′[η(1+|log η|) + 1/(1+R)] for ε small. This excludes a missing overlap mass. For the radial subtraction, integration of εx/[4(ε²+x²)] gives ε[log(1/ε)+log L]/4 + O(ε³) at fixed L. The outer finite part contributes −log L/4, cancelling the convention-dependent term. Uniqueness is unnecessary if all estimates and limits apply along every admissible sequence.

## Revision of the local argument

The initial reader asked whether the bound and both limits hold for every subtracted density as the shooting parameters vary. The [current appendix](LOCAL-THEOREM.html) supplies the estimates. The preliminary arguments in the older notes have been superseded for the three-term statement.

| Objection | Resolution |
|---|---|
| Existence without isolation | Section 2 extends the initial parameters to a fixed complex polydisk, keeps squared distance in a right half-plane, and obtains a uniform bound on the holomorphic shooting error. Cauchy estimates yield a locally invertible derivative and contraction. This proves uniqueness in the stated scaled neighborhood. |
| Possible hidden term in the Wronskian | Section 3 first bounds its endpoint without assuming a limiting coefficient. Section 4 then weights the exact geometry, clock and force errors by the two position columns. |
| Overlap and an arbitrary logarithmic cutoff | Section 5 bounds the omitted interval by two independently small terms and shows where the two occurrences of log L cancel. |
| Unjustified encounter integration constants | Section 6 estimates derivatives of the matching remainders, fixing their values from the outer solution. Section 7 retains the moving impact parameter in the singular subtractions until they cancel. |
| Evaluation of the coefficients | Section 8 evaluates the five finite integrals. [Exact symbolic checks](algebra.py) use separate moment recurrences and verify the resulting coefficients. These checks test algebra, not the estimates in the proof. |

The revised theorem applies for sufficiently small positive μ in a fixed scaled neighborhood. The statement supplies an o(1) error in the continuous order. It gives no numerical onset of that asymptotic regime, no rounding guarantee, no global path to Earth–Moon and no general L₂ connection theorem. The internal review is separate from external peer review.

## Second-pass disposition

The [reader's follow-up](SECOND-PASS.md) found no substantive coefficient error and requested several clarifications before treating the proof as complete. The current appendix incorporates them.

- §1 pulls back the symplectic form on the fixed Jacobi section and tracks the signs of both Cartesian columns.
- §2 fixes the complex parameters to radii $l/16$ and chooses the bootstrap margin $l/8$. The squared distances and their connecting segment stay in the right half-plane, so both principal roots use a single holomorphic branch.
- §5 first proves a conditional integration lemma. The uniform bound implies the limsup majorant independently of the explicit limiting functions. §§5–7 compute the pointwise limits without applying that lemma. §8 then applies it.
- §7 displays the angular momentum correction $e/(2B_e)$ and shows how it produces $1/B_s$ after division of the smooth acceleration by $e$.

The report predates these final clarifications. No further approval by the reader or external referee is implied.
