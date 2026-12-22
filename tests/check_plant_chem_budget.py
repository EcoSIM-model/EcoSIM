"""Check the plant chemical budget and group rules in a one-year EcoSIM run.

Requires numpy and netCDF4. Run from the repository root, for example:
  python3 tests/check_plant_chem_budget.py --executable build/<config>/drivers/ecosim/ecosim.f90.x \
      --workdir /tmp/ecosim-plant-chem-check

The work directory must not exist. Inputs are read-only. The case (default: the
dryland maize example) runs twice in scratch folders: once with three test
chemicals, X_1 (immobile), X_2 (N-like) and X_3 (mobile, entering grain), and
once with none. The check passes when
  - both runs complete with no ENDRUN, which also means the model's hourly
    column and plant chemical balance checks passed;
  - in an hourly history tape, in every column, each chemical's pools plus
    its cumulative losses, minus its cumulative net gains by erosion and by
    water from neighbouring columns, stay at their first-hour total within
    --rel-tol. The tape is written in double precision (hist_ndens=1), so this
    also bounds slow leaks accumulating over the year;
  - all history fields other than plant chemical ones are bitwise identical in
    the two runs, so the chemicals do not feed back on the rest of the model;
  - every chemical is taken up, pools stay finite and non-negative, X_1 never
    reaches grain, X_3 never enters root or canopy nodules, and, in every
    column where harvest removed carbon off site (ECO_HVST_C_col rose), X_2
    and X_3 reach grain and the harvests remove the grain chemical. Harvest
    is detected from carbon, not from the chemical removal being checked, so
    a regression that sends grain chemical to litter instead fails.
The default 365 days covers planting and harvest of the dryland maize; a run
ending before planting fails the uptake check. --days 730 adds the soybean
of the rotation, whose root nodules take up X_1 and X_2. Both runs take about two
minutes together on an arm64 Mac. No reference baselines are used or updated.
"""

import argparse
import json
from pathlib import Path
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from netCDF4 import Dataset


ROOT = Path(__file__).resolve().parents[1]
CHEMS = ("X_1", "X_2", "X_3")
PLANT_CHEM = """
&plant_chem
plant_chem_num=3
plant_chem_name='X_1','X_2','X_3'
plant_chem_group=1,2,3
plant_chem_tscf=0.3,0.7,1.0
plant_chem_solubility=1.0,50.0,1000.0
plant_chem_soil_init=10.0,10.0,10.0
plant_chem_remob=0.0,0.5,0.0
plant_chem_myco_exch=0.05,0.0,0.0
plant_chem_grain_frac=0.0,0.0,1.0
/
"""
# Pools that together hold all of a chemical in a column, and cumulative losses from it.
POOLS = ("SoilChemDisol", "SoilChemPrecip", "LitrChemInorg", "DOMChem", "SOMChem",
         "LitrChem", "RootChem", "ShootChem", "StandDeadChem")
LOSSES = ("DisolChemLossCum", "DOMChemLossCum", "ChemRemovCum")
GAINS = ("SoilChemErosCum", "ChemLatGainCum")   # cumulative net gains by erosion and from neighbour columns, <0 a loss
OTHER = ("RootChemUptk", "GrainChem", "NodulChem")
HARVEST_C = "ECO_HVST_C_col"   # harvested C removed off site this year, reset each year [gC m-2]


def setting(text, key, value):
    pattern = rf"(?m)^(\s*{key}\s*=)[^\n]*"
    updated, count = re.subn(pattern, lambda match: match[1] + value, text)
    if count != 1:
        raise ValueError(f"Expected one {key} assignment, found {count}")
    return updated


def field(name, chem):
    return f"{name}_{chem}_col"


def read(path, names):
    """Return each field as an array of (time, column)."""
    with Dataset(path) as ds:
        return {n: np.ma.filled(np.ma.asarray(ds[n][:], dtype=float), np.nan).reshape(len(ds[n]), -1)
                for n in names}


def nonchem_differences(left, right):
    differences = []
    with Dataset(left) as a, Dataset(right) as b:
        a.set_auto_maskandscale(False)
        b.set_auto_maskandscale(False)
        names = [n for n in a.variables if not any(f"_{c}_" in n for c in CHEMS)]
        missing = [n for n in names if n not in b.variables]
        if missing:
            differences.append({"missing_in_no_chem_run": missing})
        for name in names:
            if name in missing:
                continue
            x, y = a[name][:], b[name][:]
            equal = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind in "fc"
                                             else np.array_equal(x, y))
            if not equal:
                differences.append({"variable": name})
    return differences


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--namelist", type=Path, default=ROOT / "examples/run_dir/dryland/dryland.namelist")
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--days", type=int, default=365)
    parser.add_argument("--rel-tol", type=float, default=1.e-10,
                        help="history budget tolerance relative to the chemical's first-hour total")
    args = parser.parse_args()
    executable = args.executable.resolve(strict=True)
    namelist = args.namelist.resolve(strict=True)
    work = args.workdir.resolve()
    source = namelist.read_text()
    if "&plant_chem" in source:
        parser.error("the case namelist already defines plant chemicals")
    if re.search(r"(?m)^\s*hist_ndens\s*=", source):
        parser.error("the case namelist already sets hist_ndens")

    def absolute_input(match):
        value = match[1].rstrip()  # Fortran trims trailing blanks in filenames.
        candidate = namelist.parent / value
        return "'" + str(candidate.resolve()) + "'" if candidate.is_file() else match[0]
    source = re.sub(r"'([^'\n]+)'", absolute_input, source)
    if float(re.search(r"(?m)^\s*delta_time\s*=\s*([\d.]+)", source)[1]) != 3600:
        parser.error("this check requires hourly timesteps")
    for key, value in {"stop_option": "'ndays'", "stop_n": str(args.days),
                       "rest_opt": "'never'", "rest_frq": "1"}.items():
        source = setting(source, key, value)
    hours = args.days * 24

    # Hourly double-precision tape of every chemical field, beside the case's own tape.
    names = [field(n, c) for c in CHEMS for n in POOLS + LOSSES + GAINS + OTHER] + [HARVEST_C]
    chem_text = setting(source, "hist_nhtfrq", "-24,1")
    chem_text = setting(chem_text, "hist_mfilt", f"3650,{hours}")
    chem_text = re.sub(r"(?m)^(\s*hist_mfilt\s*=[^\n]*\n)", lambda m: m[1] + "hist_ndens=2,1\n",
                       chem_text, count=1)
    fincl2 = ",\n".join(",".join(f"'{n}'" for n in names[i:i + 3]) for i in range(0, len(names), 3))
    chem_text = re.sub(r"(?m)^(\s*hist_mfilt\s*=[^\n]*\n)",
                       lambda m: m[1] + "hist_fincl2=" + fincl2 + "\n", chem_text, count=1)
    chem_text = re.sub(r"(?m)^&bbgcforc", PLANT_CHEM.strip() + "\n\n&bbgcforc", chem_text, count=1)
    if "&plant_chem" not in chem_text:
        raise ValueError("Could not add the &plant_chem group")
    work.mkdir(parents=True, exist_ok=False)

    def run(name, text):
        folder = work / name
        folder.mkdir()
        (folder / "case.namelist").write_text(text)
        with (folder / "run.log").open("w") as log:
            status = subprocess.run([str(executable), "case.namelist"], cwd=folder,
                                    stdout=log, stderr=subprocess.STDOUT).returncode
        log_text = (folder / "run.log").read_text(errors="replace")
        steps = re.findall(r"wrote out restart data at nstep\s*=\s*(\d+)", log_text)
        # ENDRUN can return status zero; check the log as well.
        return {"folder": folder, "status": status, "endrun": "ENDRUN" in log_text,
                "last_restart_nstep": int(steps[-1]) if steps else None}

    with ThreadPoolExecutor(max_workers=2) as pool:
        chem_run, base_run = pool.map(lambda item: run(*item), (("chem", chem_text), ("no_chem", source)))
    report = {"executable": str(executable), "namelist": str(namelist), "days": args.days,
              "rel_tol": args.rel_tol, "runs": {}, "checks": {}, "budget": {}, "groups": {}}
    for key, result in (("chem", chem_run), ("no_chem", base_run)):
        report["runs"][key] = {k: str(v) if isinstance(v, Path) else v for k, v in result.items()}
    steps = [r["last_restart_nstep"] for r in (chem_run, base_run)]
    completed = all(r["status"] == 0 and not r["endrun"] and r["last_restart_nstep"] for r in (chem_run, base_run)) \
        and steps[0] == steps[1]
    report["checks"]["both_runs_completed_without_endrun"] = bool(completed)
    if not completed:
        return finish(work, report)

    daily = sorted(chem_run["folder"].glob("*.ecosim.h0.*.nc"))
    hourly = sorted(chem_run["folder"].glob("*.ecosim.h1.*.nc"))
    other = [base_run["folder"] / p.name for p in daily]
    report["checks"]["history_files_found"] = bool(len(daily) == 1 and hourly and other[0].exists())
    if not report["checks"]["history_files_found"]:
        return finish(work, report)

    differences = nonchem_differences(daily[0], other[0])
    report["nonchem_differences"] = differences[:20]
    report["checks"]["nonchem_history_identical_without_chemicals"] = not differences

    # The hourly tape starts a new file each year; the names sort in time order.
    parts = [read(path, names) for path in hourly]
    data = {n: np.concatenate([part[n] for part in parts]) for n in names}
    budget_ok, finite_ok, uptake_ok = True, True, True
    for c in CHEMS:
        stock = sum(data[field(n, c)] for n in POOLS)
        out = sum(data[field(n, c)] for n in LOSSES) - sum(data[field(n, c)] for n in GAINS)
        total = stock + out                                   # (time, column)
        scale = np.maximum(np.abs(total[0]), np.finfo(float).tiny)
        drift = np.max(np.abs(total - total[0]), axis=0) / scale
        pools = np.array([data[field(n, c)] for n in POOLS + OTHER])
        finite = bool(np.isfinite(total).all() and np.isfinite(pools).all() and (pools >= 0).all())
        uptake = np.nansum(data[field("RootChemUptk", c)], axis=0)
        report["budget"][c] = {"first_hour_total_g_m2": total[0].tolist(),
                               "max_relative_drift": float(np.max(drift)),
                               "max_relative_drift_by_column": drift.tolist(),
                               "hourly_samples": int(len(total)),
                               "cumulative_uptake_g_m2": uptake.tolist()}
        budget_ok &= bool(np.max(drift) <= args.rel_tol and len(total) == hours)
        finite_ok &= finite
        uptake_ok &= bool(uptake.sum() > 0 and np.nanmax(data[field("RootChem", c)] + data[field("ShootChem", c)]) > 0)
    report["checks"]["budget_closed_every_hour"] = budget_ok
    report["checks"]["pools_finite_and_nonnegative"] = finite_ok
    report["checks"]["every_chemical_taken_up"] = uptake_ok

    # Group rules, per column.
    grain = {c: np.nanmax(data[field("GrainChem", c)], axis=0) for c in CHEMS}
    removed = {c: data[field("ChemRemovCum", c)][-1] for c in CHEMS}
    nodule = {c: np.nanmax(data[field("NodulChem", c)], axis=0) for c in CHEMS}
    # Harvest from carbon: any hourly rise of the yearly harvested C (the yearly
    # reset is a fall). Independent of the chemical removal checked below.
    harvest_c = np.sum(np.maximum(0., np.nan_to_num(np.diff(data[HARVEST_C], axis=0))), axis=0)
    cols = harvest_c > 0                                  # columns with a harvest
    harvested = bool(np.any(cols))
    report["groups"] = {"peak_grain_g_m2": {c: v.tolist() for c, v in grain.items()},
                        "peak_nodule_g_m2": {c: v.tolist() for c, v in nodule.items()},
                        "removed_g_m2": {c: v.tolist() for c, v in removed.items()},
                        "harvested_c_g_m2": harvest_c.tolist(),
                        "harvest_reached": harvested}
    report["checks"]["immobile_never_in_grain"] = bool(np.all(grain["X_1"] == 0))
    report["checks"]["mobile_never_in_nodules"] = bool(np.all(nodule["X_3"] == 0))
    if harvested:
        report["checks"]["nlike_and_mobile_reach_grain"] = bool(np.all(grain["X_2"][cols] > 0)
                                                                and np.all(grain["X_3"][cols] > 0))
        # Grain chemical falls only at harvest; summed over harvests it should match the removal,
        # which must be positive in every harvested column.
        dropped = {c: np.sum(np.maximum(0., -np.diff(data[field("GrainChem", c)], axis=0)), axis=0) for c in CHEMS}
        report["groups"]["grain_dropped_g_m2"] = {c: v.tolist() for c, v in dropped.items()}
        report["checks"]["harvest_removes_grain_chemical"] = bool(all(
            np.all(removed[c][cols] > 0) and np.all(np.abs(removed[c] - dropped[c])[cols] <= 0.01 * dropped[c][cols])
            for c in ("X_2", "X_3")))
    return finish(work, report)


def finish(work, report):
    (work / "plant_chem_budget.json").write_text(json.dumps(report, indent=2) + "\n")
    failed = [k for k, v in report["checks"].items() if not v]
    print(json.dumps({"checks": report["checks"], "budget": report["budget"], "groups": report["groups"]}, indent=2))
    print(f"{'FAIL: ' + ', '.join(failed) if failed else 'PASS'}; {work / 'plant_chem_budget.json'}")
    return int(bool(failed))


if __name__ == "__main__":
    raise SystemExit(main())
