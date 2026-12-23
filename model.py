from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp, trapezoid

BUNDLED = Path(__file__).parent / "inputs"
TISSUES = pd.read_csv(BUNDLED / "tissues.csv", float_precision="round_trip").set_index("tissue")
VOLUMES = pd.read_csv(BUNDLED / "volumes.csv").set_index(["tissue", "cell_type"]).volume_um3.to_dict()
SPECS = {s.Index: s for s in TISSUES.itertuples()}
CENTRAL = 3.126 - sum(TISSUES.plasma_L)
MG = {"mg": 1, "mg/kg": 71, "mg/m2": np.sqrt(71 * 170 / 3600)}


def allocate(path, target, scenario="primary"):
    if isinstance(path, pd.DataFrame):
        df, path = path.copy(), target
    else:
        df = pd.read_csv(path, float_precision="round_trip")
    if not {"tissue", "cell_type", "cells"} <= set(df):
        raise ValueError("Expected tissue, cell_type and cells in the expression CSV.")
    for col in ["gene_name", "target"]:
        if col in df and not df[col].astype(str).str.upper().eq(target.upper()).all():
            raise ValueError(f"{path} must contain only {target}.")
    for col in ["tissue", "cell_type"]:
        df[col] = df[col].fillna("").astype(str).str.strip().str.lower()
        if df[col].eq("").any():
            raise ValueError(f"Blank {col} in {path}")
    if df.duplicated(["tissue", "cell_type"]).any():
        raise ValueError("Aggregate duplicate tissue and cell type pairs first.")
    if "volume_um3" not in df:
        df["volume_um3"] = [VOLUMES.get((t, c), VOLUMES.get(("*", c)))
                            for t, c in zip(df.tissue, df.cell_type)]
    direct = "copies_per_cell" in df
    ppm = "bulk_ppm" if scenario == "primary" and "bulk_ppm" in df else f"ppm_{scenario}"
    if direct and ({"nCPM", "bulk_ppm", "ppm_primary", "ppm_lower", "ppm_upper"} & set(df)
                   or scenario != "primary"):
        raise ValueError("Use copies_per_cell alone with the primary setting.")
    if not direct and "bulk_ppm" in df and "ppm_primary" in df:
        raise ValueError("Use bulk_ppm or scenario columns, not both.")
    for col in ["cells", "volume_um3"] + (["copies_per_cell"] if direct else ["nCPM", ppm]):
        if col not in df:
            raise ValueError(f"Missing {col} in {path}")
        df[col] = pd.to_numeric(df[col])
        x = df[col]
        bad = ~np.isfinite(x) | (x <= 0 if col in ("cells", "volume_um3") else x < 0)
        if bad.any():
            raise ValueError(f"Check {col} for {df.loc[bad, 'cell_type'].tolist()} in {path}")

    parts = []
    for name, g in df.groupby("tissue", sort=False):
        if name == "rest" or name not in TISSUES.index:
            raise ValueError(f"Unsupported tissue {name}")
        s = TISSUES.loc[name]
        f_cell = 1 - s.f_v - s.f_isf
        volume = g.volume_um3.to_numpy() * np.where(g.cell_type.str.contains("adipocyte"), 4/177, 1)
        weights = volume * g.cells.to_numpy()
        weights = weights / weights.sum()
        copies_per_nM = volume * 1e-15 * 1e-9 * 6.02214076e23 / f_cell
        if direct:
            copies = g.copies_per_cell.to_numpy()
            local = copies / copies_per_nM
        else:
            if g[ppm].nunique() != 1:
                raise ValueError(f"Provide one {ppm} value for all rows of {name}.")
            rna = g.nCPM.to_numpy()
            if g[ppm].iloc[0] <= 1e-3 or rna.sum() <= 1e-4:
                print(f"Transport only for {name} (insufficient bulk or RNA signal)")
                continue
            density = 200 * f_cell + 60 * s.f_v + 40 * s.f_isf
            bulk = g[ppm].iloc[0] * (density * 1e3 / 50000)
            local = bulk * rna / (weights @ rna)
            if not np.isclose(weights @ local, bulk, rtol=1e-10, atol=0):
                raise ValueError(f"Bulk reconstruction failed in {name}")
            copies = local * copies_per_nM
        if local.max() > 0:
            parts.append(g[["tissue", "cell_type"]].assign(
                volume_fraction=weights, isf_nM=local / s.f_isf, copies=copies))
    if not parts:
        raise ValueError(f"No target-positive tissue in {path}")
    result = pd.concat(parts, ignore_index=True)
    missing = sorted(set(TISSUES.index) - set(result.tissue) - {"rest"})
    if missing:
        print("No target binding in " + ", ".join(missing))
    return result


def free_drug(total, receptor, kss):
    b = kss + receptor - total
    root = np.sqrt(np.maximum(b*b + 4*kss*total, 0))
    if np.ndim(total) == 0:
        if receptor <= 0:
            return total
        return 2*kss*total / (b + root) if b >= 0 else (root - b) / 2
    return np.maximum(0, np.where(b >= 0, 2*kss*total / (b + root + 1e-300), (root - b) / 2))


def simulate(cells, p, dose, days=60, repeat=False):
    deg, internal, access = p["K_DEG"], p["K_INT"], p["F_ACCESS"]
    kss = p["Kd"] + internal / p["K_ON"]
    initial, organs = [0.0], []
    for name in dict.fromkeys([*cells.tissue, *TISSUES.index]):
        g = cells[cells.tissue == name]
        r0 = g.isf_nM.to_numpy() * access if len(g) else np.zeros(1)
        w = g.volume_fraction.to_numpy() if len(g) else np.ones(1)
        organs.append((len(initial), SPECS[name], g, w / w.sum(), r0))
        initial.extend([0., 0., *r0])

    def rhs(t, y, rate):
        dy = np.empty_like(y)
        venous = lymph = 0.
        for i, s, _, w, r0 in organs:
            cv, total = y[i:i+2]
            receptors = np.maximum(y[i+2:i+2+len(w)], 0)
            free = free_drug(total, w @ receptors, kss)
            bound = receptors * free / (kss + free + 1e-15)
            influx = s.lymph * (1 - s.sigma_v) * cv
            drain = s.lymph * 0.8 * free
            exchange = s.PS * (cv - free)
            back = (s.flow - s.lymph) * cv - s.flow * y[0]
            dy[i] = (-back - influx - exchange) / s.plasma_L
            dy[i+1] = (influx + exchange - drain) / s.isf_L - internal * (bound @ w)
            dy[i+2:i+2+len(w)] = deg*r0 - deg*(receptors - bound) - internal*bound
            venous += back
            lymph += drain
        dy[0] = (rate + venous + lymph - p["CL_0"]*y[0]) / CENTRAL
        return dy

    events = [(0, dose, p["LOADING_INFUSION_H"] / 24)]
    if repeat:
        for day in np.arange(p["INTERVAL_DAYS"], days, p["INTERVAL_DAYS"]):
            events.append((day, p["DOSE"], p["INFUSION_H"] / 24))
    nmol = MG[p["unit"]] / p["MW"] * 1e6
    floor = 1e-9 * max(1e-3, max(e[1] for e in events) * nmol / CENTRAL)
    state = np.array(initial)
    times, states = [], []
    for j, (start, amount, duration) in enumerate(events):
        end = events[j+1][0] if j+1 < len(events) else days
        if j+1 < len(events) and start + duration > end:
            raise ValueError("Overlapping infusions")
        if duration == 0:
            state[0] += amount * nmol / CENTRAL
        stop = min(start + duration, end)
        for a, b, rate in [(start, stop, amount*nmol/duration if duration else 0), (stop, end, 0)]:
            if b <= a:
                continue
            grid = np.linspace(a, b, max(10, int((b-a)*10)))
            sol = solve_ivp(rhs, (a, b), state, args=(rate,), t_eval=grid, method="Radau",
                            rtol=1e-6, atol=np.maximum(abs(state)*1e-4, floor), max_step=min(0.5, b-a))
            if not sol.success:
                raise RuntimeError(sol.message)
            first = 0 if not times or duration == 0 else 1
            times.append(sol.t[first:])
            states.append(sol.y[:, first:])
            state = sol.y[:, -1].copy()
    t, y = np.concatenate(times), np.hstack(states)
    rows = []
    for i, s, g, w, r0 in organs:
        if g.empty:
            continue
        pool = w @ np.maximum(y[i+2:i+2+len(w)], 0)
        free = free_drug(y[i+1], pool, kss)
        fraction = pool * free / (kss + free) / (w @ r0)
        auc = trapezoid(fraction, t)
        copies = g.copies * access
        amount = r0 * w * s.isf_L
        rows.append(g[["tissue", "cell_type"]].assign(
            baseline_copies=copies, R0_ISF_nM=r0, volume_fraction=w,
            peak_bound_pct=100*fraction.max(), hit_peak=copies*fraction.max(),
            burden_nmol_day=amount*auc, internalised_per_cell=internal*copies*auc,
            static_nmol_day=amount*days))
    d = pd.concat(rows, ignore_index=True)
    for field, rank in [("hit_peak", "hit_rank"), ("burden_nmol_day", "burden_rank"),
                        ("baseline_copies", "static_copies_rank"), ("static_nmol_day", "static_burden_rank")]:
        d[rank] = d[field].rank(ascending=False, method="min").astype(int)
    d["quadrant"] = quadrant(d.hit_peak, d.burden_nmol_day)
    d["static_quadrant"] = quadrant(d.baseline_copies, d.static_nmol_day)
    return d, t, y[0]*p["MW"]/1e6


def quadrant(hit, burden):
    h, b = hit >= hit.quantile(.75), burden >= burden.quantile(.75)
    return np.select([h & b, h, b], ["Q1", "Q2", "Q4"], default="Q3")
