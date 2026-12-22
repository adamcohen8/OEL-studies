"""Read the order-18 meshes and compare the displayed periods. Requires NumPy."""
import csv
import json
from pathlib import Path
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
base = Path(__file__).resolve().parent
def read(name):
    return json.loads((base / name).read_text())

audit = read("audit18.json")
for n in (133, 114):
    name = f"18-{n}"
    with np.load(base / f"{name}.npz", allow_pickle=False) as data:
        rows = data["members"]
    with np.load(base / f"planar{name}.npz", allow_pickle=False) as data:
        end, nearby = data["limit"], data["spatial"]
    width = 4 + 6 * (n - 1)
    assert rows.shape == (audit[name]["count"], width)
    assert end.shape == (width,) and nearby.shape == (7, width)
    for a in (rows, nearby, end):
        assert np.isfinite(a).all() and (a[..., 3] > 0).all()
    np.testing.assert_allclose(end[:4], audit[name]["section"], atol=1e-12, rtol=0)
    assert abs(end[3] * 4 - audit[name]["T"]) < 1e-12
    print(name, len(rows), "planar limit T =", 4 * end[3])

# The 114-arc arrays are the source of integer member IDs.
special = {"start": (read("departure.json")["period"], 18),
           "junction": (read("forecast.json")["short"]["period"], 19),
           "return": (2 * end[3], 2)}
with (base / "explorer.csv").open(newline="") as f:
    table = list(csv.DictReader(f))
assert len(table) == len({r["member"] for r in table}) == 66
assert [table[i]["member"] for i in (0, 17, 35, 65)] == ["start", "599", "junction", "return"]
for i, r in enumerate(table):
    member = r["member"]
    if member in special:
        period, copies = special[member]
    else:
        assert 0 <= int(member) < len(rows)
        period, copies = 4 * rows[int(member), 3], 1
    assert i == int(r["slider"]) and copies == int(r["copies"])
    assert abs(period * 382981.289129055 / 86400 - float(r["days"])) < 1e-10
print("All 66 explorer periods match")
