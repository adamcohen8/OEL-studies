# Spatial bridges supplement inventory

Edition 1.3.1 · 21 December 2026 · Adam Cohen, Orbital Engineering Lab

Choose a file below or open [the full release](https://github.com/adamcohen8/OEL-studies/releases/tag/earth-moon-spatial-bridges-v1.3.1). To check all four files, download them and [SHA256SUMS](https://github.com/adamcohen8/OEL-studies/releases/download/earth-moon-spatial-bridges-v1.3.1/SHA256SUMS) into the same directory. On macOS run `shasum -a 256 -c SHA256SUMS` in the download directory. On Linux use `sha256sum -c SHA256SUMS`.

| File | Bytes | SHA-256 |
|---|---:|---|
| [S1.zip](https://github.com/adamcohen8/OEL-studies/releases/download/earth-moon-spatial-bridges-v1.3.1/S1.zip) | 30,245,366 | `177bbe237a05b8b1d2e74c297be284ea074066e1d9ddb23dd991ca4ca15a400c` |
| [S2.zip](https://github.com/adamcohen8/OEL-studies/releases/download/earth-moon-spatial-bridges-v1.3.1/S2.zip) | 661,315,696 | `55b55cdb2f1ba1139a8bee1a652797ddf15c6b3d32edb6f508ca3f3d6dd76c41` |
| [S3.zip](https://github.com/adamcohen8/OEL-studies/releases/download/earth-moon-spatial-bridges-v1.3.1/S3.zip) | 10,633 | `176ca8c887fd5ea14974f87230850360207f9493261712ca0c747edc02038991` |
| [S4.zip](https://github.com/adamcohen8/OEL-studies/releases/download/earth-moon-spatial-bridges-v1.3.1/S4.zip) | 163,950,150 | `463685c28644e4b274f3198b7e32e132a0a809bc03dbfea8c952e79931d85f33` |

For the numerical figure, start with S1 alone. For the computer-assisted proof, follow the [S2 replay guide](guides/S2.md). Some historical exploratory scripts in S2 refer to temporary build paths. The documented entry point is `replay_s2.py`.

## What changed

S1 contains smaller numerical inputs, source credits, verified import instructions and aggregate catalog results. The endpoint guide now identifies Tables 3 and 4. Table 2 documents the proof. The [reproduction guide](guides/Reproduction.md) distinguishes a complete XZ entry from a split stream.

S2, S3 and S4 retain the exact archive bytes from set 1.3. Their internal version labels refer to that set. The order-12 shooting archive in S1 is unchanged. S2 bundles [CAPD 6.1.0](https://github.com/CAPDGroup/CAPD/tree/37057e5899bccaa6cd5701057b7e6ea5e232ef8b), including upstream notices and licenses inside the source archive. Keep these intact. The Lean projects retain the original Lean and mathlib pins.

[Catalog credits and retrieval](CATALOGS.md) · [Franz–Russell notice](notices/franz-russell/license.txt) · [GPL text](notices/franz-russell/gpl-3.0.txt)
