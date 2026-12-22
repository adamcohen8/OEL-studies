# Spatial Bridges II · Reproduction guide

[Read the paper](https://oel.space/papers/spatial-bridges-ii/) · [Study overview](../README.md) · [Continuation replay record](review/REPLAY.md)

Run the commands below from this supplement directory. Start in the extracted supplement folder with Python 3.11, assertions enabled. Work in a copy for recalculations that write output. No network is used during the checks. Run the inventory check first.

## Saved evidence with the standard library

```sh
python3 check.py
python3 mass-law/predictor.py 0.01215058560962404 0.025
```

The checker verifies SHA-256 inventories, the order formula from the diagonal entries, interpolation, independently integrated diagnostics, local bounds, reverse switches and both order-18 meshes. It reads archived diagnostics. It does not recreate the long paths. Hashes bind files to this collection, without establishing a date or authorship. The local forecast inventories record precisely which items were frozen. The 2.5% pair was added after the original five. The archived order-18 forecast.py is included to verify its original hash and imports the larger study tree.

The curve table gives the mass fraction, Jacobi constant, horizontal half-trace, diagonal entries, continuous cutoff and maximum half-crossing residual. In curve.json, v gives x, positive y velocity and half period on the negative-x section. The seven-digit and longer numbers in the files are working precision. Interpolation has an empirical 0.02-order caution region. Use direct solves at boundaries.

## Orbit calculation with public OEL

```sh
python3 recompute.py
```

Activate the public OEL 1.0.0 release with its native RKF78 implementation, NumPy and SciPy. The code checks the public CR3BP module against audit.json. It uses only the mass grid and one common initial estimate to solve for all 702 half orbits, then compares with the saved curve. The reference length and time scale the OEL interface at every mass. All paper results use normalized units. The local run with Python 3.11.18, NumPy 2.4.6 and SciPy 1.17.1 recovered the same cutoffs with maximum symmetry residual below 9.77 × 10⁻¹⁵. Numerical equality on other platforms is not assumed.

## Local proof from stored section enclosures

```sh
(cd order18 && python3 certificate.py && python3 controls.py && python3 invertibility.py)
```

This requires NumPy. It writes regenerated versions of the two JSON certificates. The input .dat files are interval enclosures, with the alternate third derivative calculation stored separately. The final script directly checks both three-by-three determinants. The checker propagates fixed-point bounds, checks inclusion and signs, repeats the calculation with alternate enclosures, and challenges it with three deliberate perturbations. See order18/derivation.md. In that folder the label 18 refers to the original study stage. The certificate concerns **order 14**.

For new enclosures, build point.cpp and section.cpp against CAPD with the same native interval options as the study environment. Compiler settings were C++17, -O2, -frounding-math, -ffp-contract=off and -D__USE_NATIVE__. Build metadata are in order18/environment.json. With those binaries in order18 the commands there are

```sh
./point < tight0.in > final0.dat
./section 2 < tight.in > final2.dat
./section 3 < tight.in > final3.dat
./section 3 18 < tight.in > alternate.dat
```

CAPD itself and the OEL distribution are separate dependencies. The supplied enclosures permit checking the downstream proof independently of the CAPD build.

## Analytical checks

Open [the analytical appendix](review/LOCAL-THEOREM.html) for the current proof, with offline MathML. The [source](review/LOCAL-THEOREM.md), [response](review/REVIEW.md), [first review summary](review/SECOND-READER.md) and [second review summary](review/SECOND-PASS.md) document the argument and review. The older derivations record the first calculation.

Run the symbolic check independently of the orbital data with the following command.

```sh
python3 review/algebra.py
```

This checks the shear, the encounter and fixed-angle coefficient algebra, endpoint values, and all five finite integrals using exact moment recurrences. See [the output](review/algebra.log). The analytic estimates and limit arguments are mathematical proofs for inspection, outside the scope of this script.

```sh
(cd finite-part && python3 exactparts.py && python3 compare.py)
python3 review/densities.py
python3 review/limits.py
```

Use SymPy and mpmath, plus NumPy and SciPy for the numerical quadrature. The first two commands evaluate the coefficients and compare them with earlier Cartesian solves. The third writes densities.json. The fourth uses the new saved Cartesian roots. To recompute those roots with the same pinned OEL module, run the following in a working copy. The step parameters scale the distance-dependent Taylor step.

```sh
python3 review/extend_test.py 56 0.052 19 20 21
python3 review/extend_test.py 62 0.047 19 20 21
python3 review/extend_test.py 70 0.041 19 20 21
python3 review/limits.py
```

## Scope

The full OEL continuations depend on the parent research tree, symmetry solvers, initial seeds and native runtime. They were rerun locally. This compact package includes their diagnostics and comparison digests, along with [both order-18 meshes](order18/README.md). The other large continuation arrays and the full continuation drivers are outside this package. The per-file replay inventory also includes copied inputs such as seeds and forecasts. Counting all matches as fresh solves would overstate the test. The numerical checks support only the statements in the manuscript. There is no rigorous global path certificate.
