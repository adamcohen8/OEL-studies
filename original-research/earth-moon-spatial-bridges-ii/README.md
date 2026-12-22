# When Does a Spatial Bridge Meet a Shorter Spatial Orbit?

**Adam Cohen · Orbital Engineering Lab · December 2026**

[Read Paper II online](https://oel.space/papers/spatial-bridges-ii/) · [PDF](paper.pdf) · [3D explorer](https://oel.space/papers/spatial-bridges-ii/explore/) · [Mass calculator](https://oel.space/papers/spatial-bridges-ii/#mass) · [Paper I](../earth-moon-spatial-bridges/) · [Paper III](../sun-jupiter-spatial-bridges-iii/)

For Earth–Moon, the local calculation puts the change at order **14.133**. Following the selected families shows that order 14 reaches the plane and order 15 meets 16 repetitions of a shorter spatial orbit. Paper II tests how that prediction changes with mass and follows order 18 through a 19-fold junction.

## Explore the evidence

| Question | Start here |
|---|---|
| What happens when the smaller body’s mass changes? | [702 computed cutoffs](supplement/mass-law/table.csv) · [Half-orbit states](supplement/mass-law/curve.json) · [Mass inputs](supplement/mass-law/inputs.json) · [Calculator](supplement/mass-law/predictor.py) |
| Which orbits are shown in the explorer? | [66 displayed solutions](supplement/order18/explorer.csv) · [Shooting meshes and data format](supplement/order18/) · [Recorded prediction](supplement/order18/PROTOCOL.md) |
| Where does the order-14 transition occur? | [Read the local argument](https://oel.space/papers/spatial-bridges-ii/transition/) · [Derivation and code](supplement/order18/derivation.md) · [Interval certificate](supplement/order18/certificate.json) |
| Why does the cutoff scale like the inverse square root of mass fraction? | [Read the small-mass proof](https://oel.space/papers/spatial-bridges-ii/proof/) · [Proof source](supplement/review/LOCAL-THEOREM.md) · [Symbolic checks](supplement/review/algebra.py) |
| What was independently checked? | [Numerical replay record](supplement/review/REPLAY.md) · [Mathematical review and revisions](supplement/review/REVIEW.md) |

## Check a local copy

From this folder in a checkout of OEL Studies, run the following with Python 3.11 and assertions enabled. These commands need only the standard library.

```sh
python3 supplement/check.py
python3 supplement/mass-law/predictor.py 0.01215058560962404 0.025
```

The first command verifies the [file inventory](supplement/SHA256SUMS) and tests saved results. The second compares Earth–Moon with a mass fraction close to an integer cutoff. The calculator defers classification within 0.02 of an integer. See Table 2 for the direct solution at 0.025.

The [reproduction guide](supplement/README.md) covers recomputation of the 702 cutoffs with [OEL 1.0.0](https://github.com/adamcohen8/orbital-engineering-lab/releases/tag/v1.0.0), interval checks, and symbolic verification. It describes which continuation results are archived and which can be regenerated from this folder.

The local proofs have limited domains. A cutoff alone cannot establish a global connection from L₂. The long paths are numerical results. Adam Cohen directed the study with assistance from OpenAI Codex. The mathematical reviews were internal and AI-assisted. The paper has not undergone external peer review.
