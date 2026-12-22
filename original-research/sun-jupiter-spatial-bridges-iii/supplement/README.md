# Verifying Spatial Bridges III

[Paper and figures](https://oel.space/papers/spatial-bridges-iii/) · [Results](notes/finish49/RESULTS.md) · [Internal review](notes/review49/REVIEW.md) · [Numerical archives](https://github.com/adamcohen8/OEL-studies/releases/tag/spatial-bridges-iii-v1.0.0)

Run in a disposable copy of this supplement with assertions enabled. The checks write derived records to `evidence/review49/`. Use Python 3.11 or later. The publication checks used CPython 3.11.18, NumPy 2.4.6 and SciPy 1.17.1 on Apple Silicon. The figure checks need only NumPy. The native checks use C++17 and IEEE binary64 with round-to-nearest arithmetic. Keep fast math and automatic multiply-add contraction disabled. The two flow evaluators also require MPFR and GMP with their development headers.

## Check both figures without downloading any archives

From this directory, run the following in a shell with NumPy installed.

```sh
cd evidence
python -B ../tools/boxes.py
python -B ../tools/foldcheck.py
```

The first command checks all 210 six-orbit and 243 three-orbit time brackets, and compares the time ranges across the continuous intervals. Both lists of tightened brackets should be empty. Expect 144,562 and 133,491 overlapping pairs and strictly positive gaps. The second check uses derivatives near the folds, bounds the square-root coefficient, and checks the third orbit at each end. See the [details](notes/review49/DETAILS.md).

[Figure 1](data/return-times.csv) gives C followed by the lower and upper bounds for passes A, B and D. [Figure 2](data/six-returns.csv) gives C followed by six pairs in increasing order. Times are full returns in normalized units. Read bounds as exact decimals. Figure 1 uses outward rounding, including the 25 entries discussed in the [review](notes/review49/REVIEW.md).

The compact file `figure-inputs.npz` contains the first four predictor rows and radii for 226 panels. The rows represent initial x, initial vertical velocity, initial tangential velocity and half-return time. Powers start at degree zero. The tools enclose values with fixed-point integers on a grid of spacing 2⁻²⁰⁰. They assume the supplied graph bounds, including the refined radii for the folds. Repeating the checks after extraction also compares these compact inputs with the full panels.

## Verify the archive contents

Download all eleven ZIP files from the [versioned release](https://github.com/adamcohen8/OEL-studies/releases/tag/spatial-bridges-iii-v1.0.0) into a new `archives` folder in this directory. Allow about 11 GB for downloads and extraction together. The repository includes [SHA256SUMS](SHA256SUMS) for the archives and a [per-file inventory](inventory.tsv) with sizes in bytes and SHA-256 digests.

```sh
(cd archives && shasum -a 256 -c ../SHA256SUMS)
for archive in archives/*.zip; do unzip -q "$archive" || exit 1; done
cd evidence
python -B ../tools/inventory.py
python -B ../tools/sign4.py
python -B ../tools/seams.py
```

Expect 4,050 verified files, determinant signs −, +, −, 758 ordinary joins and five changes of section. Each join requires strict inclusion. The [section check](tools/seams.py) also tests exact reproduction of archived floating-point section widths. Numerical libraries that change the dot-product reduction order can give different low bits. Investigate a failed assertion before relying on the result.

## Check all 763 new graphs

Run the following from `supplement/evidence` after extraction. The shared library name below is the name expected by the Python loader. Use `-shared -fPIC` in place of `-dynamiclib` on Linux.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -dynamiclib ../tools/regroup.cpp -o review49/regroup.dylib
python -B ../tools/contractions.py
```

This reconstructs each stored residual, checks winding and tube inclusion, and applies the [scalar accumulation test](notes/review49/ROUNDING.md) to the 758 new main graphs and five auxiliary graphs. The largest observed ratio was approximately 0.9899100564 against a cutoff of 0.99. The [original report](notes/finish49/RESULTS.md) records a slightly different bound using its original accumulation method.

To recompute the flow enclosures at the saved predictors and radii, use the same working directory. Ensure the compiler and dynamic loader can locate MPFR and GMP.

```sh
for k in guard1 guard2; do
  c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off "../tools/$k.cpp" -lmpfr -lgmp -o "review49/$k" || exit 1
done
python -B ../tools/flow.py sample 0 1
python -B ../tools/flow.py rest 0 1
```

These batches contain 253 and 510 inputs. The tool compares the output byte for byte, which is sensitive to the toolchain. The last two arguments select a zero-based slice and the number of slices. For a short test use `sample 0 253` and `rest 0 510` to check one file from each batch.

## How the evidence fits together

The [final connection](notes/finish49/METHOD.md) and [review](notes/review49/DETAILS.md) describe how the arguments combine. The earlier notes below document intermediate stages. Statements about open gaps there describe what was known at that stage. The final report supersedes them.

- The [shooting equations](notes/certify/PROOF.md), [extension](notes/extend/PROOF.md), [middle sections](notes/middle/METHOD.md) and [time integration](notes/wide/METHOD.md) establish the coordinates and enclosure methods.
- The [long continuation](notes/long/METHOD.md), [reversal](notes/gap/METHOD.md), [planar limit](notes/outer/METHOD.md) and [resonance](notes/advance/METHOD.md) supply earlier parts of the route.
- The [bend](notes/reach/METHOD.md), [first fold](notes/span/METHOD.md), [three passes](notes/join/METHOD.md) and [six returns](notes/climb/METHOD.md) support the multiplicity arguments.

The archives preserve the numerical inputs to these arguments. Paths in the inventory follow the calculation stages. Earlier reference arrays are under `upstream/`. The tools take the older certificates, the field identity and the computed predictor data as inputs. They do not regenerate the original continuation search or repeat every older proof stage. The conclusions depend on the stated arithmetic, interval algorithms and model assumptions.
