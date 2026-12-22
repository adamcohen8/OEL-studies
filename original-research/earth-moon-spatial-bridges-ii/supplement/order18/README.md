# Order-18 data and explorer

[Open the interactive figure](https://oel.space/papers/spatial-bridges-ii/explore/) · [Return to Paper II](../../) · [Reproduction guide](../README.md)

[Explorer table](explorer.csv) lists the slider positions in display order. Integer members are zero-based row numbers in [18-114.npz](18-114.npz). The period in days is the displayed lap. Multiply by `copies` for the period on the long family. Maximum height is the largest sampled absolute value of z in kilometres.

| Preset | Data | Copies |
|---|---|---:|
| A · L₂ departure | [Planar state and period](departure.json) | 18 |
| B · High arc | Row 599 of the 114-arc mesh | 1 |
| C · Spatial junction | [Short orbit](forecast.json), fields `short.xz` and `short.period` | 19 |
| D · Planar return | [Planar limit](planar18-114.npz), half the full period | 2 |

## Read the shooting data

Use NumPy with `allow_pickle=False`. Both meshes use the rotating Earth–Moon barycentric frame, μ = 0.01215058560962404, 389703.264829278 km per length unit and 382981.289129055 s per time unit. Velocities use length units per time unit.

| File | Stored values |
|---|---|
| [18-114.npz](18-114.npz) | `members`, 2,084 rows with 114 arcs each |
| [18-133.npz](18-133.npz) | `members`, 1,064 rows with 133 arcs each on a second mesh |
| [planar18-114.npz](planar18-114.npz) and [planar18-133.npz](planar18-133.npz) | `limit` and seven nearby `spatial` rows for each mesh |

Each row begins with x, z, y velocity and quarter-period τ. The first state is (x, 0, z, 0, y velocity, 0). Reshape the remaining values into N−1 rows of (x, y, z, x velocity, y velocity, z velocity) for the other arc starts. The arc duration is τ/N. Each row specifies one solution. Row numbers across the two meshes are unrelated. Use [matched comparisons](compare.json) for cross-mesh checks.

Run `python3 mesh.py` from this directory with NumPy to check dimensions, section data and displayed periods against the files. This reads the stored solutions without propagating them. See [the audit](audit18.json) for integration residuals and [the switch record](switch18.json) for the junction comparison.

## Two different orders

The study also investigated the order-14 transition at this stage. The [interval calculation](derivation.md), CAPD sources and certificate in this directory concern order 14. They do not certify the order-18 path. The original forecast script is preserved for its checksum and requires the full research environment.
