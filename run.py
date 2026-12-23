import argparse
import tomllib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from threadpoolctl import threadpool_limits

from model import BUNDLED, MG, allocate, simulate
from plot import burden_hit
from prepare import sources


def check(p, doses, repeat):
    if p["unit"] not in MG:
        raise ValueError("Use mg, mg/kg or mg/m2.")
    positive = [*doses, p["Kd"], p["MW"], p["K_ON"], p["F_ACCESS"]]
    nonnegative = [p["K_DEG"], p["K_INT"], p["CL_0"], p["LOADING_INFUSION_H"]]
    if repeat:
        positive.extend([p["DOSE"], p["INTERVAL_DAYS"]])
        nonnegative.append(p["INFUSION_H"])
    if (not np.isfinite(positive + nonnegative).all() or min(positive) <= 0
            or min(nonnegative) < 0 or p["F_ACCESS"] > 1):
        raise ValueError("Check doses, infusion times, kinetics and F_ACCESS in drugs.toml.")


def clinical_errors(cells, drug, p):
    obs = pd.read_csv(BUNDLED / "clinical.csv")
    errors = {}
    for r in obs[obs.drug == drug].itertuples():
        if r.dose_unit != p["unit"]:
            raise ValueError("Clinical data and drug dose units must match.")
        _, t, c = simulate(cells, dict(p, LOADING_INFUSION_H=r.infusion_h), r.dose, 30)
        keep = (c >= .001*c.max()) & (t <= r.t_last_day)
        t, c = t[keep]*24, c[keep]
        tail = t >= t[-1]*2/3
        slope = -np.polyfit(t[tail], np.log(c[tail]), 1)[0]
        auc = trapezoid(c, t) + (c[-1]/slope if slope > 0 else 0)
        errors.setdefault(r.source, []).append([c.max()/r.cmax_ug_ml, auc/r.auc_ug_h_ml])
    lines = []
    for source, ratios in errors.items():
        cmax, auc = np.exp(np.abs(np.log(ratios)).mean(axis=0))
        lines.append(f"- {source} ({len(ratios)} doses) · Cmax AAFE {cmax:.4f}, AUC∞ AAFE {auc:.4f}")
    return lines


def report(d, ref):
    lines = [f"## {ref.drug} – {ref.target} · {ref.dose:g} {ref.dose_unit}",
             f"\n{len(d)} compartments · F_ACCESS {ref.F_ACCESS:g} · "
             f"Q75 hit {d.hit_peak.quantile(.75):.6g} per cell · "
             f"Q75 burden {d.burden_nmol_day.quantile(.75):.6g} nmol·day",
             "\n| Tissue | Cell type | Peak hit | Rank | Burden | Rank | Q |",
             "|---|---|---:|---:|---:|---:|---|"]
    selected = (d.quadrant == "Q1") | (d.hit_rank <= 3) | (d.burden_rank <= 3)
    selected |= d.cell_type.str.contains("cardiomyocyte|keratinocyte|distal convoluted|podocyte")
    for r in d[selected].sort_values("hit_rank").itertuples():
        lines.append(f"| {r.tissue} | {r.cell_type} | {r.hit_peak:.6g} | {r.hit_rank} | "
                     f"{r.burden_nmol_day:.6g} | {r.burden_rank} | {r.quadrant} |")
    return lines + [""]


def main():
    drugs = tomllib.loads((BUNDLED.parent / "drugs.toml").read_text())
    parser = argparse.ArgumentParser(description="Simulate IV antibody target engagement.")
    parser.add_argument("--drugs", nargs="+", choices=drugs, default=["cetuximab", "trastuzumab"])
    parser.add_argument("--expression", type=Path, help="One target CSV for one selected drug")
    parser.add_argument("--data-dir", type=Path, default=BUNDLED.parent / "data",
                        help="Folder containing raw, processed, external and study")
    parser.add_argument("--inputs", choices=["auto", "raw", "processed", "study", "bundled", "raw-v5"],
                        default="auto", help="Force a source or detect the original data layout")
    parser.add_argument("--scenario", choices=["primary", "lower", "upper"], default="primary")
    parser.add_argument("--dose", type=float, help="Run only this initial dose in the drug's unit")
    parser.add_argument("--repeat", action="store_true", help="Use the maintenance schedule")
    parser.add_argument("--days", type=float, default=60)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if len(args.drugs) > 2 or len(set(args.drugs)) != len(args.drugs):
        parser.error("Select one drug or two different drugs for a map.")
    if len(args.drugs) > 1 and (args.expression or args.dose is not None):
        parser.error("Select one drug with --drugs when using --expression or --dose.")
    if not np.isfinite(args.days) or args.days <= 0:
        parser.error("Use a positive simulation duration.")

    if args.expression and args.inputs != "auto":
        parser.error("Use --expression on its own without --inputs.")
    if not args.data_dir.is_dir() and args.data_dir != BUNDLED.parent / "data":
        parser.error(f"Data folder not found: {args.data_dir}")
    if (args.data_dir / "hpa").is_dir() and not (args.data_dir / "raw").is_dir():
        parser.error("Pass the data folder containing raw/, not raw/ itself.")
    genes = {drugs[name]["target"] for name in args.drugs}
    inputs = sources(args.data_dir, genes, args.inputs, args.scenario, args.expression)
    regimen = "repeat" if args.repeat else "single"
    label = "_".join(args.drugs) + f"_{args.scenario}_{regimen}"
    if args.inputs != "auto":
        label += "_" + args.inputs
    elif any(name.startswith("raw /") for name, _ in inputs.values()):
        label += "_raw"
    if args.expression:
        label += "_" + args.expression.stem
    if args.dose is not None:
        label += f"_{args.dose:g}"
    if args.days != 60:
        label += f"_{args.days:g}d"
    out = args.out or Path("results") / label
    notes = [f"# Key numbers · {regimen} · days 0–{args.days:g} · {args.scenario}",
             "\nPeak hit is bound receptors per cell. Burden is in nmol·day. "
             "The cell tables include Q1, the top three on either axis and selected comparators.\n"]
    tables, panels = [], []
    for name in args.drugs:
        p = drugs[name].copy()
        target = p["target"]
        source_name, source = inputs[target]
        cells = allocate(source, target, args.scenario)
        p["F_ACCESS"] = p.get("F_ACCESS_" + args.scenario, p["F_ACCESS"])
        ref = args.dose if args.dose is not None else p["LOADING_DOSE"]
        doses = [ref] if args.repeat or args.dose is not None else sorted({ref, *p.get("doses", [])})
        check(p, doses, args.repeat)
        print(f"{name} / {target} · {source_name} · {len(doses)} condition(s)", flush=True)
        overview = ["| Dose | Cmax (µg/mL) | AUC₀–T (µg·h/mL) | Total burden | Q1 cells | Static Q agreement |",
                    "|---:|---:|---:|---:|---:|---:|"]
        for dose in doses:
            d, t, c = simulate(cells, p, dose, args.days, args.repeat)
            auc = trapezoid(c, t*24)
            d = d.assign(drug=name, target=target, dose=dose, dose_unit=p["unit"], regimen=regimen,
                         sim_days=args.days, scenario=args.scenario, reference_dose=dose == ref,
                         F_ACCESS=p["F_ACCESS"], plasma_cmax_ug_ml=c.max(), plasma_auc_0_T_ug_h_ml=auc)
            tables.append(d)
            agreement = (d.quadrant == d.static_quadrant).mean()
            overview.append(f"| {dose:g} | {c.max():.5g} | {auc:.6g} | {d.burden_nmol_day.sum():.6g} | "
                            f"{sum(d.quadrant == 'Q1')} | {agreement:.2%} |")
            if dose == ref:
                panels.append(d)
                notes.extend(report(d, d.iloc[0]))
                notes.append(f"Input `{source_name}` · Initial infusion {p['LOADING_INFUSION_H']:g} h.\n")
        if args.repeat:
            notes.append(f"Maintenance {p['DOSE']:g} {p['unit']} every {p['INTERVAL_DAYS']:g} days.\n")
        notes.extend(overview + [""])
        study_pair = (name, target) in {("cetuximab", "EGFR"), ("trastuzumab", "ERBB2")}
        if (study_pair and not args.repeat and args.dose is None and not args.expression
                and source_name.startswith(("raw /", "study /", "inputs/"))):
            notes.extend(clinical_errors(cells, name, p) + [""])

    out.mkdir(parents=True, exist_ok=True)
    burden_hit(panels, out)
    keys = ["drug", "target", "dose", "dose_unit", "regimen", "reference_dose", "tissue", "cell_type",
            "hit_peak", "hit_rank", "burden_nmol_day", "burden_rank", "quadrant"]
    data = pd.concat(tables, ignore_index=True)
    data[keys + [c for c in data if c not in keys]].to_csv(out / "key_numbers.csv", index=False)
    (out / "key_numbers.md").write_text("\n".join(notes), encoding="utf-8")
    print(out)


if __name__ == "__main__":
    with threadpool_limits(limits=1, user_api="blas"):
        try:
            main()
        except (ValueError, FileNotFoundError, KeyError) as error:
            raise SystemExit(f"Input error — {error}") from None
