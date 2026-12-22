# Closing the first interval between the two verified chains

Use the [previous enclosure method](../wide/METHOD.md), [shooting equations](../certify/PROOF.md) and their arithmetic assumptions throughout. The time recurrence, fixed mass, dyadic predictor format, degree-five state and degree-two variational bounds are unchanged. The field identity against the pinned public OEL derivative and the earlier manifests were rechecked. No new simulation scenario is involved.

## Route and validation

The two fixed normals are built from the same weighted chords 75–76 and 135–136 as before. A label j denotes a plane through the archived vector at j. Fractional labels use the binary64 interpolation in the previous guess function. Those vectors select a section. They need not solve the equations. generate.py produces fitted.py from the previous regular verifier, changing the initial radii, optional predictor recentering, retry count and file key precision. The accepted inequalities are the same.

We use 52 panels from 120 to 125 with the first normal. The other chain uses 204 panels starting with a panel spanning 124.96875–125.03125 and ending at 145. Each branch in a panel lies within the small correction box about its predictor and is unique in its larger derivative box. A strict derivative defect bound proves regularity in the chosen section. Every full panel has the required 100 quarter-turns per half-period. At an ordinary join the two ends use exactly the same plane. verify.py requires one solution box inside the other derivative box in all 1,498 components with a maximum ratio below 0.999. The largest observed ratio was below 0.925. The attachment tests use the archived panels 119.875–120 and 145–145.125 directly.

## Changing the section

At 125 two auxiliary fixed solves use the same archive vector and different normals. Each predictor is constant, checked explicitly. An additional auxiliary panel spans 124.984375–125.015625 in the first normal. In both directions, for a fixed orbit x with component uncertainty e, project into a target panel with normal d and endpoints L and R using

    t = 2 d·(x − L) / (d·(R − L)) − 1.

The denominator must exceed 10⁻⁶. The 85-digit decimal projection uses an added absolute uncertainty of 10⁻¹⁹ in the numerator, plus the product of |d| and e, relative padding and a final conversion allowance of 10⁻¹⁵ in t. The full range must lie in |t| < 1/2. Bound prediction changes using the absolute derivative coefficient sum and the parameter uncertainty. Add the source uncertainty and 10⁻¹² for evaluation rounding. The resulting vector must fit inside the target derivative box. The dummy variable is exactly zero.

For the required forward join, the end of the 52nd panel coincides with the first fixed solve by the same-plane test. That orbit projects strictly inside the first panel of the second chain. Uniqueness there identifies the same solution. The reverse check maps the second fixed solve into the auxiliary panel. Both fixed solves also pass the corresponding same-normal projection checks. Cauchy's estimate bounds the derivative of the analytic correction by twice its radius in the central half-disc. The projected derivatives have positive lower bounds there, ensuring consistent orientation. The four tests are in switch.json.

## Locating the reversal

Use the previous turn basis and decimal reference. With p = R(v − reference), the coordinate of interest is (p₁ − p₂)/2. The entire focus panel 125.3984375–125.4140625 uses the second normal. turning.py forms the degree-five projection polynomial with 85-digit decimal accumulations, then uses 45-digit interval arithmetic. Its error e is the absolute row applied to the validated component correction radii, plus 10⁻⁶⁰. On |t| ≤ 1/2 the errors in the first and second derivatives are at most 2e and 8e by Cauchy's estimate. The second derivative stays negative, and the first derivative has opposite strict signs at the ends. Bisection with signed interval evaluations isolates the unique maximum there. The reported fractional label is the affine interpolation of the panel labels at that parameter.

On the two exterior pieces of that panel and all other panels we verify projection upper bounds below the lower bound at the candidate maximum. We subdivide ambiguous bounds into 64 bins per unit-disc diameter. Away from the focus panel we use the larger derivative radii and an additional absolute 10⁻¹¹ for binary64 projection errors. The checked coefficient magnitudes after subtracting the reference are below one and the absolute projection row sum is below 0.5. The previous product-sum error allowance and reference rounding fit inside this margin. These checks establish the unique largest value on the selected connection. Lesser local extrema elsewhere are not excluded.

The section formula in levels.py gives the Jacobi integral. Its derivative on the central half of the focus panel uses the enclosed state and the polynomial derivatives widened by twice the component correction radii. Both derivative statements use the local parameter t. We also test that C is negative on every added panel. The larger interval of guaranteed C values follows from connectedness and the previous end bounds, without assuming global monotonicity.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
