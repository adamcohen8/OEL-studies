# Rounding bound for the grouped residual

This supplements [the graph argument](../finish49/METHOD.md). The new step in quadratic.py, lines 92–97 is a convolution with cancellation. The argument below treats the computed preconditioner coefficients as the exact binary inputs to the test. They need not be exact inverse coefficients. Their defect is separately tested on the tube.

## A componentwise majorant

Let m = 1499, let P₀ through P₃ be the m by m binary matrices and U₀ through U₁₁ the m-vectors of residual centers. For an output row a put

    Rₐₖ = Σᵢ₊ⱼ₌ₖ Σᵦ Pᵢ[a,b] Uⱼ[b]
    Sₐ = Σᵦ (Σᵢ |Pᵢ[a,b]|)(Σⱼ |Uⱼ[b]|)
    Eₐ = Σᵦ (Σᵢ |Pᵢ[a,b]|) r[b].

Here r bounds the uncertainty in U on the entire unit disk. Thus the exact defect in row a is at most Σₖ|Rₐₖ| + Eₐ. We need to cover rounding before taking absolute values, including when R is very small.

Use binary64, round to nearest, unit roundoff ε = 2⁻⁵³, finite intermediates and the conventional dot product model. For n rounding operations along a single summand’s path, expansion of the product of factors 1+δ with |δ|≤ε gives relative weight change bounded by γₙ = nε/(1−nε). This statement concerns the weight of each original product. It requires no relative accuracy in a cancelled sum. At most 4m = 5996 products contribute to any one k. In the scalar check each contribution encounters one multiplication and at most 5996 additions, including the first addition to zero. In the original implementation the dot products have length m, followed by at most four accumulations. Under ordinary binary64 dot products with any binary reduction tree or fused multiply-add these also fit this budget. The separate scalar implementation removes that library assumption for the grouping step.

By the triangle inequality, summed across k the central error is at most γ₆₀₀₀ Sₐ plus a tiny absolute floor. Each (i,j,b) contributes to exactly one k. There is no factor of 15 multiplying S. Taking absolute values is 1-Lipschitz and summing the 15 magnitudes is a positive reduction. In particular γ₆₀₀₀ < 6.67 × 10⁻¹³. The original 10⁻⁹ S allowance and the alternative 10⁻¹⁰ S allowance both exceed this.

For clarity, let D denote the exact sum of absolute values of the *computed* 15 coefficients. In the scalar check the positive sums and products forming D + E + 10⁻¹⁰ S + F u, including the stored decimal factor, have fewer than 2000 rounding operations on any term's path. The same bound holds for the original positive cost calculation with 10⁻⁹. Allowing for the final multiplier, addition, and division in the scalar check still leaves fewer than 2000. Thus the prefactor 1.000001 in that check covers their possible downward error since 1.000001(1−γ₂₀₀₀)>1. The original positive cost has prefactor 1.00001. Neither calculation subtracts the majorant after grouping.

The scalar test checks that the magnitudes of P, U, r, F and u are below 10⁴⁰ and min u > 10⁻⁵⁰. Products and sums therefore stay far below overflow. Even allowing 10⁻³⁰⁰ absolute error per elementary operation near underflow, fewer than 10⁶ operations per row, and up to two subsequent multipliers of size 10⁴⁰, the accumulated additive error before division is below 10⁻²¹³. The 10⁻⁶⁰ additive term covers this with ample slack, including any underflow of the final quotient after rescaling by u. These bounds rely on the arithmetic assumptions of the original proof.

## Recheck without grouped BLAS products

[contractions.py](../../tools/contractions.py) reconstructs the residual from each compensated panel's saved flow output and predictor. It recomputes the section equation exactly in integers with common denominator 2⁴⁰⁰ for each binary input, checking divisibility, then rounds once to binary64. For the other rows, subtraction of the target state and addition of the low word have errors bounded by 10⁻¹⁴ times the resulting magnitude plus the absolute low word, up to the existing absolute floor. This follows by reversing the two rounding factors to bound the intermediate difference by the final magnitude plus the low word. The raw flow radius is separately padded.

[regroup.cpp](../../tools/regroup.cpp) accumulates the products directly into 15 bins, reversing the order of the 1499 columns. It independently accumulates S, E and F u and uses the new 10⁻¹⁰ guard. The output is the upper test ratio against the same positive correction vector u. Every row must remain below 0.99. This demonstrates sufficiency of the saved tubes and preserves all endpoint inclusions. It shares the derivative majorant F, the underlying flow arithmetic and the construction of the approximate inverse with the earlier check.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
