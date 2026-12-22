# Continuation replay record

The full study used the public OEL 1.0.0 source archive with SHA-256 `b0070c8ba420ae9299e0b8a10c6747f4310d02994b5869408787fd3b5a3b17f7`. This record describes the original reruns. See the [public replay instructions](../README.md) for the checks that work with these files.

The first replay rebuilt the endpoint cases, the order-16 and 17 forecasts, paths and switches, and the changed-mass runs. It recovered all 36 endpoint products listed as regenerated in audit.json. The order-18 run reproduced all 13 comparable JSON/NPZ products. The interval rebuild matched all six .dat and JSON files. The alternate third derivative run is wider. All 841 comparisons overlapped and the checker rejected all three perturbed inputs.

The mass run used saved L₂ departure seeds with their winding replayed and regenerated the curve, interpolant, predictions and fourteen continuation paths. For Sun–Jupiter order 50 the first 1,800-attempt budget stopped at 1,765 members, too far for the switch comparison. The comparison correctly failed. Continuing from the last two nodes produced the expected 2,202 members. All fourteen passed the new audit. Maximum recorded independent join was 4.60 × 10⁻¹³ or less. Maximum reverse match was below 6.11 × 10⁻¹⁰ and the largest flat residual among the final two offsets was below 2.56 × 10⁻¹³.

| Run | Archived members | Replay members | Archived diagnostic | Replay diagnostic |
|---|---:|---:|---:|---:|
| μ = 0.010, q = 15, flat residual | 731 | 723 | 3.79e−14 | 6.63e−14 |
| μ = 0.015, q = 13, reverse gap | 657 | 646 | 8.25e−10 | 3.94e−10 |

The archive restarted these two paths at early energy turns. The final driver uses the updated stopping test throughout. Their node arrays, histories, comparison records and the aggregate audit consequently differ. Both classifications agree. Of 77 compared mass files 70 were identical, including all local curve and calculator products. This comparison includes inputs and outputs. See [the replay inventory](../replay-hashes.json) for individual digests. The compact supplement uses the fresh diagnostics.
