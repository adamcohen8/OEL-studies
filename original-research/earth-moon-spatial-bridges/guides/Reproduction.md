# Reproduction sources

The scripts use the public OEL v1.0.0 environment described in the
supplement README. Run these examples in a scratch copy. Continuation
commands write nodes and receipts into their own working tree. The
supplement-level `verify_l2.py --all-checkpoints` replays Table 1 from the
archived data. The comet ancestry, convergence and primitive-period
checks have commands in `../referee-checks/README.md` inside S1.
`verify_endpoints.py` replays the planar endpoints behind Tables 3 and 4.

The archived checks above and the Figure 1 example work offline.
For the full L₂ scan and catalog comparison, first import the L₂ response
as described in [Catalog sources](../CATALOGS.md). For the DRO survey and
reverse or catalog checks, import the DRO response before copying the folder.

From the extracted supplement, set up a fresh working directory.

```sh
cp -R reproduction l2-rebuild
cp l2/jpl-earth-moon-l2-lyapunov.json l2-rebuild/l2-lyapunov/
cp l2/higher-orders/predictions.json l2-rebuild/l2-lyapunov/higher-orders/
cd l2-rebuild
export PYTHONPATH="$PWD:$PWD/l2-lyapunov:$PWD/l1-lyapunov:$PWD/continuation-followup:$PWD/p3dro-resonance-survey:$PWD/winding-discovery:$PWD/prior-art${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
```

The planar profile and resonance table are included. To regenerate
them, run `python l2-lyapunov/l2_scan.py`. The following forward and
reverse commands use the retained research settings.

```sh
python l2-lyapunov/l2_trace.py 5 6 axial --attempts 1350 --tag q5-k6-axial-1-long
python l2-lyapunov/l2_trace.py 6 7 xz --attempts 1450 --tag q6-k7-xz-1-long
python l2-lyapunov/l2_trace.py 7 8 axial --attempts 720
python l2-lyapunov/l2_trace.py 8 9 xz --attempts 1080 --tag q8-k9-xz-1-long
python l2-lyapunov/l2_endpoints.py q5-k6-axial-1-long q6-k7-xz-1-long q7-k8-axial-1
python l2-lyapunov/l2_endpoints.py q8-k9-xz-1-long --output remote-endpoints-q8.json
python l2-lyapunov/l2_reverse.py q5-k6-axial-1-long
python l2-lyapunov/l2_reverse.py q6-k7-xz-1-long
python l2-lyapunov/l2_reverse.py q7-k8-axial-1
python l2-lyapunov/l2_reverse.py q8-k9-xz-1-long --endpoints remote-endpoints-q8.json
python l2-lyapunov/l2_predict.py 9
python l2-lyapunov/l2_resume_order9.py
python l2-lyapunov/l2_predict.py 10
python l2-lyapunov/l2_endpoints.py q9-k10-axial-1-full-chart q10-k11-xz-1 --output remote-endpoints-predictions.json
python l2-lyapunov/l2_reverse.py q9-k10-axial-1-full-chart --endpoints remote-endpoints-predictions.json
python l2-lyapunov/l2_reverse.py q10-k11-xz-1 --endpoints remote-endpoints-predictions.json
python l2-lyapunov/higher-orders/run_predictions.py 11
python l2-lyapunov/higher-orders/resume.py q11-k12-axial-1 --anchor 570
```

The order-11 reverse continuation starts in the original shooting chart.
The full-node chart resumes that trace to the overlap interval.

```sh
python l2-lyapunov/higher-orders/check_endpoint.py q11-k12-axial-1-full-chart --planar-bracket-radius 1e-7 --seed-reverse-only
python l2-lyapunov/higher-orders/resume.py q11-k12-axial-1-full-chart-reverse --anchor 106 --until-jacobi -.4
python l2-lyapunov/higher-orders/check_endpoint.py q11-k12-axial-1-full-chart --planar-bracket-radius 1e-7 --reverse-chart q11-k12-axial-1-full-chart-reverse-full-chart
python l2-lyapunov/higher-orders/run_predictions.py 12
python l2-lyapunov/higher-orders/check_endpoint.py q12-k13-xz-1
```

For the spatial catalog comparison, use a separate scratch copy containing
the archived L2 nodes. From the extracted supplement run:

```sh
cp -R reproduction catalog-recheck
cp -R l2/. catalog-recheck/l2-lyapunov/
cd catalog-recheck
export PYTHONPATH="$PWD:$PWD/l2-lyapunov:$PWD/l1-lyapunov:$PWD/continuation-followup:$PWD/p3dro-resonance-survey:$PWD/winding-discovery:$PWD/prior-art${PYTHONPATH:+:$PYTHONPATH}"
python extract_catalog.py /path/to/public-franz-russell.zip raw-catalog
python l2-lyapunov/l2_catalog.py raw-catalog raw-catalog/xz-00.deflate --output comparison.json --names \
  q5-k6-axial-1-long q6-k7-xz-1-long q7-k8-axial-1 q8-k9-xz-1-long \
  q9-k10-axial-1-full-chart q10-k11-xz-1 \
  higher-orders/q11-k12-axial-1-full-chart higher-orders/q12-k13-xz-1
```

The extractor writes the whole XZ stream to `xz-00.deflate`. If using
split XZ inputs, replace that argument in both catalog commands with all
pieces in the order in `catalog-inputs.json`, including the first piece.
The digest applies to the concatenated compressed bytes.
The public archive and exact entry hashes appear in `catalog-inputs.json`.
The L2 replay covers the x–z file and both axial files, with 7,102,116
rows in total. The search stops at the first remote planar bracket in each
forward trace and uses both reversing phases where applicable. The
program converts lunar-centered km and km/s to the catalog's normalized
barycentric state and matches at the catalog mass ratio. It reflects
negative vertical amplitudes and converts half or quarter periods to
each shooting chart. It samples cubic interpolants at 24,001 points, uses
chart bounds padded by (0.006, 0.008, 0.01, 0.4) with time in TU, applies a
2e-4 candidate distance after the first 12 candidates, and recorrects in
the catalog normalization. A match requires a scaled gap below 1e-8 and
a local correction below 2.5e-4. The summary and the SHA-256 of the full rerun are in
`catalog-replay.json`. It recovers 2,200 rows for the sixfold branch and
zero for the other seven within this search.

The archived DRO and P3DRO endpoints and verification outputs are checked
by the supplement's `verify_endpoints.py`. The original survey driver
and commands for the first three DRO–P3DRO cases are included in
`p3dro-resonance-survey/`. Those cases require the published catalog only
for the spatial catalog matching phase.

[Franz–Russell source archive](https://doi.org/10.5281/zenodo.6411980)

The archived order-21 and order-24 DRO traces have separate replay
entry points. In the scratch reproduction directory with the same
PYTHONPATH as above, run:

```sh
python winding-discovery/audit_21_terminal.py
python winding-discovery/reverse_21.py
python winding-discovery/reverse_verify.py
python winding-discovery/catalog_xz.py raw-catalog/xz-00.deflate --unexpected-21
```

Run the extractor above in this scratch directory before the final command.
The final command requires the complete public XZ stream. It compares the
order-21 trace in both x–z phases. The Restrepo–Russell receipt with
table names, hashes and the closest candidate is supplied separately
under `../cases/`.
