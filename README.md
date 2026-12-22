# OEL studies

This repository collects [reproductions of published orbital mechanics results](reproductions/) and [original research](original-research/) using Orbital Engineering Lab. Each reproduction has a standalone workspace with the inputs, OEL version, replay command and numerical comparison.

Orbital Engineering Lab (OEL) is the simulation engine used in these studies. Its source, documentation and installation instructions are available in the [public OEL repository](https://github.com/adamcohen8/orbital-engineering-lab).

## Original research

**Spatial Bridges III** · [Counting Periodic Orbits at One Jacobi Constant](https://oel.space/papers/spatial-bridges-iii/) — Adam Cohen. Follow the Sun–Jupiter order-49 family and compare the return times of three or six distinct orbits at one Jacobi constant. [Study files](original-research/sun-jupiter-spatial-bridges-iii/) · [Downloads](https://github.com/adamcohen8/OEL-studies/releases/tag/spatial-bridges-iii-v1.0.0)

**Spatial Bridges II** · [When Does a Spatial Bridge Meet a Shorter Spatial Orbit?](https://oel.space/papers/spatial-bridges-ii/) — Adam Cohen. Change the secondary mass fraction to estimate the transition order and explore the order-18 family. [Study files](original-research/earth-moon-spatial-bridges-ii/)

**Spatial Bridges I** · [Vertical Winding and Higher-Order Spatial Bridges in the Earth–Moon Three-Body Problem](https://oel.space/papers/spatial-bridges/) — Adam Cohen. Trace the order-12 connection from the Moon’s vicinity to an orbit around both primaries. [Study files](original-research/earth-moon-spatial-bridges/) · [Downloads](https://github.com/adamcohen8/OEL-studies/releases/tag/earth-moon-spatial-bridges-v1.3.1)

[Cooperative Spacecraft Docking with Time-Limited Readiness Guarantees](https://oel.space/papers/docking/) examines when receiver timing can certify a docking approach. The workspace includes the paper, supplement and offline evidence checks. [Study files](original-research/cooperative-docking/)

[One-exposure recovery bounds after the 2024 Juice lunar flyby](https://oel.space/papers/juice/) — Adam Cohen. A 4.4° square centered on the least-squares prediction misses a compatible orbit. Moving the boresight by 0.20557° covers the nominal family at a 2.00″ observation-error cap. [Study files](original-research/juice-lunar-flyby-recovery/)

## Reproductions

| Paper and workspace | Question | Verified replay |
| --- | --- | --- |
| [Schaub & Alfriend (2001), *J₂ Invariant Relative Orbits for Spacecraft Formations*](reproductions/schaub-alfriend-2001/) | How much does initializing a formation in mean orbital elements reduce relative phase drift over 45 orbits? | OEL 1.1.0 measured a **305.5×** reduction in the paper’s 48° example, consistent with Figures 3B and 4B. |
| [Chesley et al. (2014), *Orbit and bulk density of the OSIRIS-REx target Asteroid (101955) Bennu*](reproductions/chesley-2014-bennu/) | Can optical and radar astrometry recover Bennu’s inward orbital drift? | GRSS with an OEL 1.1.0 cross-check gives **−282.90 ± 1.48 m/year** using an independent optical selection. The paper reports −284 ± 1.5 m/year. |
| [Izzo (2015), *Revisiting Lambert’s Problem*](reproductions/izzo-2015-lambert/) | Can two one-revolution transfers connect the same endpoints in 550 days? | Both branches closed within 0.22 m at the finer integration step. The minimum flight time was 479.07047 days. |
| [Vallado et al. (2006), *Revisiting Spacetrack Report #3*](reproductions/vallado-2006-vanguard/) | Can OEL reproduce the archived 72-hour Vanguard 1 trajectory? | Across 13 epochs the submitted Python trajectory missed the 1 m and 1 mm/s limits. The default Rust backend met both. |
| [Werner & Scheeres, *Exterior Gravitation of a Polyhedron*, Fig. 15](reproductions/werner-scheeres-cube-gravity/) | Where does replacing a homogeneous cube with one spherical mass distort gravity? | 54.03% at the face center. The sampled 0.1% crossing was 2.9092 side lengths. The vector-error interpretation matched the sampled published contours. |
| [Burns, Lamy & Soter (1979), *Radiation Forces on Small Particles in the Solar System*](reproductions/burns-lamy-soter-1979-dust-drag/) | How long does sunlight take to draw a circular dust orbit inward? | The circular estimate gives **400.494 R²/β years**, within 0.13% of Eq. (50). Full trajectories test where the approximation breaks down. |
| [Einstein (1915), *Explanation of the Perihelion Motion of Mercury*](reproductions/einstein-1915-mercury-perihelion/) | How much does solar relativity advance Mercury’s perihelion? | The paired trajectories give **+42.98 arcseconds per Julian century**, matching the paper’s rounded +43. |
| [Wisdom, Peale & Mignard (1984), *The Chaotic Rotation of Hyperion*](reproductions/wisdom-peale-mignard-1984-hyperion/) | Which spin states coexist on an eccentric Saturn-centered orbit? | A broad chaotic region coexists with regular spin states. A paper-guided search recovered the 9/4 island. |
| [Goldreich & Peale (1966), *Spin-orbit coupling in the solar system*](reproductions/goldreich-peale-1966-mercury-spin-capture/) | How often does a despinning Mercury enter 3:2 resonance in the constant-angular-lag model? | The averaged estimate was 17.83% against the quoted 16%. Two perihelion launches each captured 0/6 orientations, and an aphelion launch captured 1/6. |

## Replay the first reproduction

Install the pinned OEL version using the study’s instructions. The verified setup used Apple Silicon, CPython 3.11 and the signed OEL 1.1.0 core release. The replay runs locally with OEL and Python’s standard library, without a model API key. [Installation and replay instructions](reproductions/schaub-alfriend-2001/README.md#replay)

With the OEL launcher on your path, download just the study and run it:

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/adamcohen8/OEL-studies.git
cd OEL-studies
git sparse-checkout set reproductions/schaub-alfriend-2001
cd reproductions/schaub-alfriend-2001
python3 reproduce.py
```

The script prints the signed phase drifts and their reduction factor, then writes them with a pass flag for each case to `outputs/replay-*/comparison.json`. The 30° argument-of-perigee case reproduces the paper’s example. The 75° case tests whether its conclusion holds when that one input changes. Both use a 48° inclination. [Measurement method and reference values](reproductions/schaub-alfriend-2001/README.md#measurement-and-comparison)

## How we check a reproduction

1. **Define the claim.** Choose a specific figure, table or conclusion. Record the physical assumptions, units, reference values and acceptable numerical differences. A value estimated from a plotted curve carries less precision than a tabulated value.
2. **Check OEL’s capabilities.** Identify which steps OEL supports, including how the initial conditions are prepared. If an essential capability is missing, pause the study to decide whether it warrants a general OEL feature or a study-specific bridge.
3. **Observe the analyst.** Give GPT-6.2 Sol the problem and withhold the reference answer. Document what the model chose, what the host supplied and what OEL computed. In the first study, for example, the host prepared the starting states and Sol chose simulation settings and measured the drift.
4. **Verify the public workspace.** Replay the simulation from the paper’s folder using the pinned engine. Compare the measured result with the reference and report the scope of agreement and any discrepancies. When a study leads to an OEL improvement, its workspace pins the exact tested development version and immutable revision.
