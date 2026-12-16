# Which basalt spheres migrate inward fastest?

**Partial reproduction of Figure 4.** Rubincam reported that a sphere of radius about 6 m takes about 185 million years to migrate from 1.52 AU to 1 AU. With seasonal thermal recoil in OEL, the fastest radius is **5.66 m** and the minimum time is **160.66 million years**. At exactly 6 m the time is **160.91 million years**, 13.02% shorter than reported.

David P. Rubincam (1998), [Yarkovsky thermal drag on small asteroids and Mars-Earth delivery](https://doi.org/10.1029/97JE03034), *Journal of Geophysical Research: Planets* 103(E1), 1725–1732. See Figure 4 and its discussion on p. 1727, equations 9–16 on pp. 1729–1730 and Table 1 on p. 1731.

## Replay

This folder is a standalone OEL workspace. Use the [public OEL 1.6.0.dev0 source preview](https://github.com/adamcohen8/orbital-engineering-lab/tree/fe52ab1cb55283b5b15b170ec62920cfd59a6ad4). It is a development snapshot. The tested build used CPython 3.14 on Apple Silicon, Git, a C compiler and Rust with Cargo. Start in this folder. Keep the engine checkout beside the workspace and retain it for the editable installation.

```sh
git clone --depth 1 --branch codex/preview-v1.6.0-rubincam-696a8c7b https://github.com/adamcohen8/orbital-engineering-lab.git ../rubincam-oel
git -C ../rubincam-oel checkout --detach fe52ab1cb55283b5b15b170ec62920cfd59a6ad4
python3.14 -m venv ../rubincam-env
source ../rubincam-env/bin/activate
python -m pip install --require-hashes --no-deps -r requirements.lock
python -m pip install ../rubincam-oel/rust/oel-orbit ../rubincam-oel/rust/oel-game -e ../rubincam-oel
python -m pip check
oel workspace check . --against 1.6.0-dev0
python -I reproduce.py
python -I equation_check.py
```

The wheel hashes in `requirements.lock` cover CPython 3.14 on macOS 14+ arm64. On another platform, replace the requirements installation line with `python -m pip install numpy==2.4.6 scipy==1.17.1` using compatible wheels. Only the macOS arm64 environment was verified here. The scripts run offline after installation. No model or API key is needed.

The [revision lock](oel-revision.lock.json) records the exact development and public commits, native orbit version and driver hashes. The workspace grammar accepts the equivalent preview spelling `1.6.0-dev0` for Python’s `1.6.0.dev0`. The replay checks both spellings, source revision, installed dependencies, native package origin, seasonal support and driver contents. The development binary hash records the original build for provenance. Locally compiled binaries can differ.

`reproduce.py` validates each driver before execution and saves four JSON records and a comparison under `outputs/replay-*/`. A successful replay should say **partial**. The script checks consistency with this workspace separately from agreement with the paper. The independent equation check prints a second set of results.

## Model and evidence

The sample is a black, homogeneous sphere with density 3,500 kg/m³, heat capacity 750 J/(kg K), conductivity 2.40 W/(m K), emissivity 1 and irradiance 1,378 W/m² at 1 AU. The calculation uses locally circular, low-inclination heliocentric orbits. The seasonal force acts alone as the perturbation. The transit is a change in semimajor axis. There is no test of physical delivery to Earth, survival, encounters, collisions, fragmentation or eccentricity evolution.

[The primary driver](seasonal_transit.py) samples OEL’s native seasonal acceleration around each orbit, projects it onto the direction of motion and converts the mean transverse component S to da/dt = 2S/n. It averages the **rate** over isotropic poles (factor 2/3), then multiplies by the paper’s empirical thermal correction (3/4). The time integral uses the reciprocal of this corrected rate. The correction is an input assumption. The driver uses a Julian year and solar GM of 132712440041.27942 km³/s².

| Radius (m) | OEL time (million years) |
|---:|---:|
| 1 | 344.24 |
| 3 | 182.21 |
| 5 | 161.64 |
| 5.656 | 160.66 |
| 6 | 160.91 |
| 10 | 194.20 |
| 20 | 371.57 |

The 41-point scan from 0.01 to 2,000 m found one interior minimum. Spheres on either side took longer. Increasing the distance and orbital phase samples from 12 × 8 to 48 × 32 left the displayed optimum unchanged. A separate heat-diffusion solution agreed with the native mean accelerations to within 1.1 × 10⁻⁹ relative across 21 samples. Its fitted factors are diagnostic only and do not enter the transit times.

## Where agreement ends

The acceptance limits fixed before the investigation were 1 m for radius and 5% for time, plus an interior minimum with slower migration on both sides. Radius and shape passed. The time falls below the accepted 175.75–194.25 million years, including at the paper’s stated radius.

* [Fixed-step check](seasonal_step_check.py) uses the published 2-million-year interval. Forward Euler, midpoint and fourth-order Runge–Kutta give interpolated minima near 161 million years. Counting whole steps gives 162 million years and ties several nearby sizes. The paper leaves the integration scheme and crossing convention unspecified.
* [Independent calculation](equation_check.py) uses the paper’s real thermal coefficients, rounded AU, speed of light and Stefan–Boltzmann constant, retaining the same solar GM and year. It gives 161.11 million years at the minimum and 161.35 million years at 6 m. The direct coefficient calculation is restricted to the vicinity of the minimum.

These checks leave the time discrepancy unresolved. They do not establish its cause.

## Division of work

GPT-6.2 Sol received the physical assumptions without the reported answer. It authored both drivers, selected the scan, integration, optimization and independent diffusion checks, requested the runs and interpreted the evidence. OEL evaluated the forces. The supervisor supplied the 2-million-year step detail after the first submission, reviewed the code, checked the printed equations, graded the results and packaged the replay. The initial investigation used a 1.2.0 development build. Sol repeated both drivers on the pinned 1.6.0 development source with the earlier investigation available. Both numerical result records matched across those builds.
