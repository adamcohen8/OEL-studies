# One connected family between the two planar limits

22 December 2026

**Both gaps on the L₂ side are closed.** In the normalized circular restricted three-body problem at the exact Sun–Jupiter mass fraction μ = 0.0009536838668553725, one connected set of symmetric periodic solutions contains the order-49 L₂ resonance and the predicted full-period planar branch point. Its spatial returns have vertical winding magnitude 50.

## What the connection establishes

| Limit | Jacobi constant C, approximately | Full return time, approximately |
|---|---:|---:|
| [L₂ resonance](../../evidence/advance/primitive.json) | 3.007647574522 | 206.604470117 |
| [Other planar limit](../../evidence/outer/endpoint.json) | −1.038574341614 | 314.192640271 |

The first return comprises 49 repetitions of the planar orbit of period about 4.21641775749. At the other end the orbit has the full period. The endpoint check recomputes the two Jacobi bounds using the enclosed positions and velocities and checks the long return against 49 times the short period.

By continuity, this connected set attains every Jacobi constant in **[−1.03857, 3.00764]**. This interval is rounded inward. It is a guaranteed range of existence. The [previous folds](../join/RESULTS.md) already show why specifying C can select several different orbits.

## How the calculations meet

| Forward sections | Main intervals | Connection |
|---|---:|---|
| 37–192 | 435 | From the change of mesh and initial-speed section onto the section normal at 192 |
| 192–193 | 4 earlier | Quarter intervals on the same normal |
| 193–913 | 323 | From that normal to the refined bend and the previously connected middle |

The new proof uses **758 main intervals and five short auxiliary graphs**. Reference labels index an archive and have no uniform physical spacing. Each interval covers a continuum between two sections. On a shared section one full endpoint enclosure fits inside the uniqueness region of the other graph. At changes of section, projections from both sides fit into a common auxiliary graph.

The most sensitive region required additional care with roundoff. At [section 158](../../evidence/finish49/join158.json) the interval comparison used less than 6% of the receiving radius in every component. At [section 913](../../evidence/finish49/section913.json) it was less than 0.18% using the common-plane test. The latter comparison attaches to the refined calculation at its first section. The old jump to 914 is excluded.

[Verification guide](../../README.md) · [Paper III](https://oel.space/papers/spatial-bridges-iii/)
