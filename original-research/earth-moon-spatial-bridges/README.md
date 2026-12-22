# Vertical Winding and Higher-Order Spatial Bridges in the Earth–Moon Three-Body Problem

**Adam Cohen · Orbital Engineering Lab · November 2026**<br>
Edition 1.3.1 · Original research · AI-assisted · No external peer review reported

[Read Paper I online](https://oel.space/papers/spatial-bridges/) · [Explore order 12 in 3D](https://oel.space/papers/spatial-bridges/explore/) · [PDF][paper] · [Paper II](../earth-moon-spatial-bridges-ii/) · [Paper III](../sun-jupiter-spatial-bridges-iii/)

[Download S1–S4](https://github.com/adamcohen8/OEL-studies/releases/tag/earth-moon-spatial-bridges-v1.3.1) · [Browse the supplements][guide] · [Catalog sources](CATALOGS.md)

Can a small orbit near the Moon and a large orbit around both Earth and Moon belong to the same family? In the Earth–Moon circular restricted three-body model, we found a continuous sequence of three-dimensional periodic orbits connecting those two limits.

![Three members of the order-12 family, with the two planar limits on either side of a spatial orbit][figure]

Each panel shows a different orbit. Moving across the figure means changing the initial conditions. A spacecraft flying the middle orbit would repeat that orbit.

## What the calculations establish

| Result | Evidence | Scope |
| --- | --- | --- |
| Eight families leave the L₂ Lyapunov family at orders 5 through 12. Each has one more vertical oscillation than its starting order. | [Numerical continuation from both ends][s1] | The endpoint forecasts for orders 9 through 12 were recorded before tracing the families. |
| The complete order-12 family connects twelve repetitions of one planar orbit to two repetitions of another. The spatial orbits make 13 vertical turns over their shortest period. | [Computer-assisted proof using CAPD][s2] | All 42 intervals were checked and replayed locally. Independent reproduction remains open. |
| Vertical winding rules out some proposed connections. | [Lean proofs of the winding criteria][s3] and [selected order-12 checks][s4] | Lean covers the endpoint families and selected interior regions. The full connection relies on the CAPD proof. |

## Reconstruct Figure 1 with OEL

Start with S1.zip from [the supplement inventory][guide] and the [OEL 1.0.0 release][oel]. With the native Rust backend, NumPy, SciPy and Matplotlib installed, run this command from the extracted supplement using a fresh output directory.

```sh
python order12-example/run_order12.py --output order12-output
```

The example starts from a JPL planar orbit, follows the spatial family and checks both ends. The [numerical guide][s1] includes instructions for the signed macOS installation. The [proof guide][s2] describes the separate interval calculation.

## Research roles and verification

Adam Cohen directed this study. OpenAI Codex assisted with literature review, research design, code, mathematical review, writing and figures. OEL supplied the dynamics. The numerical cross-checks use a separate integration method with the same force law. The order-12 connection relies on the computer-assisted interval proof. The Lean projects cover selected results.

[How to replay the comparisons](guides/Reproduction.md) · [Version history](HISTORY.md)

[paper]: Higher-Order%20Spatial%20Bridges.pdf
[guide]: SUPPLEMENTS.md
[figure]: figure-1.png
[s1]: guides/S1.txt
[s2]: guides/S2.md
[s3]: guides/S3.md
[s4]: guides/S4.md
[oel]: https://github.com/adamcohen8/orbital-engineering-lab/releases/tag/v1.0.0
