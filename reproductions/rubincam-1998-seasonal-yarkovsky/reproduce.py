"""Verify the engine, replay the two experiments and grade Figure 4."""
import hashlib
from importlib.metadata import distribution, version
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from urllib.parse import urlsplit
from urllib.request import url2pathname

from packaging.version import Version
import oel_rust_orbit
import sim
from sim.installation.workspace import load_workspace

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def verify():
    lock = json.loads((HERE / "oel-revision.lock.json").read_text())
    engine = load_workspace(HERE)["engine"]
    require(engine["locked_version"] == lock["manifest_version"] and
            engine["requirement"] == "==" + lock["manifest_version"] and
            Version(engine["locked_version"]) == Version(lock["version"]), "Workspace lock mismatch")
    root = Path(sim.__file__).resolve().parents[1]

    def git(*args):
        return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()

    require(Path(git("rev-parse", "--show-toplevel")).resolve() == root,
            "Use the editable OEL source installation described in the README")
    revision = git("rev-parse", "HEAD")
    require(revision in (lock["public_commit"], lock["development_commit"]), "Wrong OEL commit")
    require(not git("status", "--porcelain", "--untracked-files=no") and
            not git("ls-files", "--others", "--exclude-standard", "--", "sim", "rust"),
            "Expected an unchanged source checkout")
    for name, expected in [("orbital-engineering-lab", lock["version"]),
                           ("oel-rust-orbit", lock["native_orbit_version"]),
                           ("numpy", "2.4.6"), ("scipy", "1.17.1")]:
        require(version(name) == expected, f"Expected {name} {expected}, found {version(name)}")
    metadata = distribution("oel-rust-orbit").read_text("direct_url.json")
    require(metadata, "Build the native orbit package from this checkout")
    url = urlsplit(json.loads(metadata)["url"])
    require(url.scheme == "file" and Path(url2pathname(url.path)).resolve() == root / "rust/oel-orbit",
            "Native orbit package must come from the pinned OEL checkout")
    require(oel_rust_orbit.PlanetaryPlan.supports_seasonal_yarkovsky, "Seasonal force unavailable")
    for name, digest in lock["driver_sha256"].items():
        require(hashlib.sha256((HERE/name).read_bytes()).hexdigest() == digest, f"Changed driver: {name}")
    return revision


def invoke(driver, phase):
    # Use an isolated interpreter and expose just this directory for the companion import.
    code = ("import runpy,sys; p=sys.argv.pop(1); sys.path.append(p); "
            "sys.argv=sys.argv[1:]; runpy.run_path(sys.argv[0],run_name='__main__')")
    data = subprocess.check_output([sys.executable, "-I", "-B", "-c", code, str(HERE),
                                    str(HERE / driver), phase], cwd=HERE)
    return json.loads(data)


def main():
    revision = verify()
    outputs = HERE / "outputs"
    outputs.mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(dir=outputs, prefix="replay-"))

    def replay(stem):
        for phase in ("validate", "run"):
            data = invoke(stem + ".py", phase)
            require(data["native_component"] == "seasonal_yarkovsky", "Unexpected force")
            if phase == "validate":
                require(data["validated"] is True, "Validation failed")
            (dest / f"{stem}-{phase}.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        return data

    primary = replay("seasonal_transit")
    steps = replay("seasonal_step_check")["geometries"]
    radius, time = primary["best_R_m_T_Myr_coarse_mid_fine"][-1]
    six = next(row for row in steps["native"]["integer_and_reference_rows"] if row[0] == 6)
    interior = (len(primary["global_brackets_m"]) == 1 and
                primary["global_brackets_m"][0][0] < radius < primary["global_brackets_m"][0][1]
                and all(t > time for r, t in primary["grid"]))
    checks = {"interior_minimum": interior, "radius_within_1_m": abs(radius - 6) <= 1,
              "minimum_time_within_5_percent": abs(time / 185 - 1) <= .05,
              "time_at_6_m_within_5_percent": abs(six[1] / 185 - 1) <= .05}
    result = dict(engine_commit=revision, best_radius_m=radius, minimum_Myr=time,
                  time_at_6_m_Myr=six[1], difference_at_6_m_percent=100*(six[1]/185-1),
                  rounded_AU_minimum=primary["source_geometry_best_R_m_T_Myr"],
                  first_full_step_Myr={g: {m: v["first_hit_Myr"] for m, v in x["minima"].items()}
                                       for g, x in steps.items()},
                  reference={"radius_m": 6, "time_Myr": 185}, checks=checks,
                  reproduction="full" if all(checks.values()) else
                  "partial" if interior and checks["radius_within_1_m"] else "unconfirmed")
    report = json.dumps(result, indent=2, allow_nan=False)
    (dest / "comparison.json").write_text(report + "\n")
    print(report)
    print((dest / "comparison.json").relative_to(HERE))
    require(abs(radius - 5.655727) < .001 and abs(time - 160.656667) < .001 and
            abs(six[1] - 160.908595) < .001 and interior and
            all(t == 162 for group in result["first_full_step_Myr"].values() for t in group.values()),
            "Replay differs from the checked calculation")


if __name__ == "__main__":
    main()
