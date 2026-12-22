# Counting Periodic Orbits at One Jacobi Constant

**Adam Cohen · Orbital Engineering Lab · 22 December 2026**
Spatial Bridges III · Edition 1.0.0 · Original research

[Read the interactive paper](https://oel.space/papers/spatial-bridges-iii/) · [PDF](paper.pdf) · [Three orbits](https://oel.space/papers/spatial-bridges-iii/#three) · [Six orbits](https://oel.space/papers/spatial-bridges-iii/#six) · [Paper I](../earth-moon-spatial-bridges/) · [Paper II](../earth-moon-spatial-bridges-ii/)

Two return times agree to six decimal places. Could they describe the same orbit from different starting points? The paper combines vertical winding with bounds on return times to distinguish geometric orbits, even when the recorded return might cover an orbit more than once.

In the normalized Sun–Jupiter circular restricted three-body problem at exactly μ = 0.0009536838668553725, the computer-assisted argument connects the order-49 L₂ planar limit to a second planar limit. The connected set reaches every Jacobi constant from −1.03857 through 3.00764.

| Jacobi constant C | Lower bound on distinct periodic orbits | Download |
| --- | --- | --- |
| −1.0150556955 ≤ C ≤ −1.0146606753 | Three on the connected set | [81 interior samples](supplement/data/return-times.csv) |
| −0.973431 ≤ C ≤ −0.973414 | Six in the model, five confirmed on that set | [35 samples](supplement/data/six-returns.csv) |

Whether orbit 3 of Figure 2 belongs to that set remains open. The counts cover the stated intervals, including between samples. They do not assert uniqueness, give a count for the gap between intervals, or establish the same behavior at other mass fractions.

## Evidence and review

Start with the [verification guide](supplement/README.md). The small checks require only this folder, Python and NumPy. The [eleven numerical archives](https://github.com/adamcohen8/OEL-studies/releases/tag/spatial-bridges-iii-v1.0.0) support deeper checks.

- [Connection and scope](supplement/notes/finish49/RESULTS.md) and [proof method](supplement/notes/finish49/METHOD.md)
- [Three-orbit comparison](supplement/notes/join/RESULTS.md) and [the extra bend and six orbits](supplement/notes/climb/RESULTS.md)
- [Internal mathematical review](supplement/notes/review49/REVIEW.md), [independent checks](supplement/notes/review49/DETAILS.md) and [rounding argument](supplement/notes/review49/ROUNDING.md)

OpenAI Codex assisted with computation and drafting. A separate Codex agent participated in the internal review using shared evidence. The paper has not undergone external peer review.
