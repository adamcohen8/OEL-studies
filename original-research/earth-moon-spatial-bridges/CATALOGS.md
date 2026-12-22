# Catalog sources and replay

The paper uses three independent catalogs. Figure 1, Figure 4 and the archived L₂, L₃ and retrograde endpoint checks work offline with the documented OEL environment. Catalog scans require additional inputs. Use a scratch copy of S1 for those scans.

## NASA/JPL Solar System Dynamics

[Three-Body Periodic Orbits](https://ssd.jpl.nasa.gov/tools/periodic_orbits.html), [API version 1.0](https://ssd-api.jpl.nasa.gov/doc/periodic_orbits.html). Data retrieved on 21 December 2026 for replication. Each response matched the original study after restoring JSON key order. The original study used the same numerical inputs.

S1 contains the model scales and five triples of x, positive y velocity and period used to interpolate within the order-12 resonance bracket. These are starting values for the OEL correction. The archived profiles, trajectories and checks are study outputs. Full API responses are excluded.

| Optional input | File to save | Rows |
|---|---|---:|
| [Earth–Moon L₂ Lyapunov](https://ssd-api.jpl.nasa.gov/periodic_orbits.api?sys=earth-moon&family=lyapunov&libr=2) | l2.json | 4,298 |
| [Earth–Moon L₃ Lyapunov](https://ssd-api.jpl.nasa.gov/periodic_orbits.api?sys=earth-moon&family=lyapunov&libr=3) | l3.json | 5,498 |
| [Earth–Moon distant retrograde](https://ssd-api.jpl.nasa.gov/periodic_orbits.api?sys=earth-moon&family=dro) | dro.json | 10,998 |

Open only the links you need, one at a time, and save the JSON files in one directory. Follow the [SSD API fair use policy](https://ssd-api.jpl.nasa.gov/doc/index.php). From the extracted S1 root run the applicable command.

```sh
python import_jpl.py /path/to/downloads l2
python import_jpl.py /path/to/downloads dro
python import_jpl.py /path/to/downloads l3
```

The importer works locally. It restores the original field order and formatting, verifies the SHA-256 recorded in `jpl-sources.json` and writes only matching files to the paths used by the scripts. It refuses incompatible data and leaves existing files intact. If the upstream catalog changes, use an API 1.0 snapshot matching the recorded digest or limit the replay to the bundled examples. No catalog download runs in the web reader.

## Franz and Russell

C. J. Franz and R. P. Russell, [Database of Planar and Three-Dimensional Periodic Orbits and Families Near the Moon](https://doi.org/10.1007/s40295-022-00361-9), Journal of the Astronautical Sciences 69, 1573–1612 (2022). See also [C. J. Franz, master’s thesis, The University of Texas at Austin (2021)](https://doi.org/10.26153/tsw/42161).

The [version 1.0 database](https://doi.org/10.5281/zenodo.6411980) and readers carry the GNU General Public License version 3 or later. The original notice and license text accompany this guide in the S1 folder `notices/franz-russell/`. This edition reports aggregate comparisons, identifiers and study-corrected states. It omits the database streams, individual match lists, nearest-row lists and the uncorrected catalog seed. The original comparison hashes identify the full local replay outputs. The scripts regenerate those outputs from the upstream materials.

The supplied extractor emits one complete raw DEFLATE stream per ZIP entry. A multipart copy must contain every piece of each stream in the order recorded in `reproduction/catalog-inputs.json`. Concatenate the pieces as bytes before decompression or pass every XZ path in order as supported by the scripts. Verify the SHA-256 of the joined compressed stream. A single partial file cannot reproduce the comparison.

## Restrepo and Russell

R. L. Restrepo and R. P. Russell, [A database of planar axisymmetric periodic orbits for the solar system](https://doi.org/10.1007/s10569-018-9844-6), Celestial Mechanics and Dynamical Astronomy 130, 49 (2018). Obtain the [database and accompanying license](https://sites.utexas.edu/russell/publications/code/podatabase/) from the authors. S1 records the table identities, checksums and comparison results. The original eight tables and MATLAB readers are excluded.
