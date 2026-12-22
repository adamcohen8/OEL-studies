# First mathematical review

This summary covers the initial Codex review of the working derivations, before revision. It records the issues to check against the [response](REVIEW.md) and the [current proof](LOCAL-THEOREM.md).

The leading orbit, half-pass impulse, vertical endpoint condition, Wronskian reduction and localized 1/8 contribution agreed with the independent calculation. The initial notes did not yet establish uniform control of the subtracted densities in the overlap region or isolate the scaled shooting root. Agreement of the coefficients with high-precision solutions cannot establish those bounds.

For the order-14 calculation the review asked for an explicit invertibility argument, isolation of the horizontal eigenpair on the extended section, and a distinction between the junction and the minimum of the height profile. The [local argument](../order18/derivation.md) and the [determinant check](../order18/invertibility.py) address these issues.
