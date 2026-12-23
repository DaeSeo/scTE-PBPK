import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FixedLocator, LogFormatterMathtext, LogLocator, NullFormatter
from matplotlib.transforms import Bbox

COLORS = {"skin": "#D97F3E", "liver": "#4A936B", "lung": "#3B7EA1",
          "kidney": "#7D63A6", "heart": "#C4454D"}
QUADS = {"Q2": "High Hit,\nLow Burden", "Q1": "High Hit,\nHigh Burden",
         "Q3": "Low Hit,\nLow Burden", "Q4": "Low Hit,\nHigh Burden"}
NAMES = {"kupffer cells": "Kupffer cells", "nk-cells": "NK cells",
         "alveolar cells type 1": "Alveolar type I", "alveolar cells type 2": "Alveolar type II",
         "renal collecting duct principal cells": "Collecting duct principal",
         "renal connecting tubule cells": "Connecting tubule",
         "distal convoluted tubule cells": "Distal tubule"}
KEYS = {"EGFR": ["cardiomyocytes", "distal convoluted tubule cells", "podocytes"],
        "ERBB2": ["renal connecting tubule cells", "distal convoluted tubule cells", "podocytes"]}
BOLD = {"EGFR": ["basal keratinocytes", "suprabasal keratinocytes", "distal convoluted tubule cells"],
        "ERBB2": ["cardiomyocytes"]}


def labels(ax, subset, tag):
    if subset.empty:
        return
    target = subset.target.iloc[0]
    selected = subset[(subset.quadrant == "Q1") | subset.cell_type.isin(KEYS.get(target, []))]
    renderer = ax.figure.canvas.get_renderer()
    unit = ax.figure.dpi / 72
    points = ax.transData.transform(subset[["burden_nmol_day", "hit_peak"]].to_numpy())
    boxes = [tag.get_window_extent(renderer)]
    dots = [Bbox.from_extents(x-4.8*unit, y-4.8*unit, x+4.8*unit, y+4.8*unit) for x, y in points]
    leaders = []
    for row in selected.sort_values("burden_nmol_day").itertuples():
        cell = row.cell_type
        label = NAMES.get(cell, cell.removesuffix(" cells").capitalize())
        if cell == "fibroblasts" or (selected.cell_type == cell).sum() > 1:
            label += f" ({row.tissue.title()})"
        label = textwrap.fill(label, 16)
        xy = (row.burden_nmol_day, row.hit_peak)
        style = dict(fontsize=6.7, weight="bold" if cell in BOLD.get(target, []) else "normal",
                     va="center", ha="center", linespacing=1.05, color="#0F172A")
        temp = ax.text(*xy, label, **style)
        rect = temp.get_window_extent(renderer)
        temp.remove()
        x, y = ax.transData.transform(xy)
        w, h = rect.width/2 + 1.8*unit, rect.height/2 + 1.4*unit
        grid = np.arange(-105, 106, 1.5) * unit
        u, v = np.meshgrid(grid+x, grid+y)
        valid = (u-w > ax.bbox.x0) & (u+w < ax.bbox.x1) & (v-h > ax.bbox.y0) & (v+h < ax.bbox.y1)
        for b in boxes + dots:
            valid &= (u+w < b.x0) | (u-w > b.x1) | (v+h < b.y0) | (v-h > b.y1)
        if not valid.any():
            print(f"No space for {cell} ({row.tissue}). See key_numbers.csv.")
            continue
        dx, dy = u[valid]-x, v[valid]-y
        dist = np.hypot(dx, dy)
        nearest = np.argsort(dist)[:1500]
        dx, dy = dx[nearest], dy[nearest]
        score = dist[nearest] / unit
        steps = np.linspace(.04, .98, 32)
        lx, ly = x + dx[:, None]*steps, y + dy[:, None]*steps
        for b in boxes + dots:
            if not b.contains(x, y):
                crosses = (lx > b.x0) & (lx < b.x1) & (ly > b.y0) & (ly < b.y1)
                score += crosses.any(axis=1) * (90 if b in boxes else 18)
        for a, b in leaders:
            side = dx*(b[0]-y) - dy*(a[0]-x)
            cross = side*(dx*(b[-1]-y) - dy*(a[-1]-x)) < 0
            side = (a[-1]-a[0])*(y-b[0]) - (b[-1]-b[0])*(x-a[0])
            score += 70 * (cross & (side*(side + (a[-1]-a[0])*dy - (b[-1]-b[0])*dx) < 0))
            score += 90 * ((abs(x+dx[:, None]-a) < w) & (abs(y+dy[:, None]-b) < h)).any(axis=1)
        best = score.argmin()
        px, py = x + dx[best], y + dy[best]
        ax.annotate(label, xy, xytext=(dx[best]/unit, dy[best]/unit), textcoords="offset points",
                    arrowprops=dict(arrowstyle="-", color="#64748B", lw=.65,
                                    shrinkA=0, shrinkB=4), zorder=5, **style)
        boxes.append(Bbox.from_extents(px-w, py-h, px+w, py+h))
        leaders.append((lx[best], ly[best]))


def ticks(axis, bounds, high):
    lo, hi = np.log10(bounds)
    powers = np.arange(np.ceil(lo + (.20 if high else 0)), np.floor(hi - (0 if high else .20))+1)
    axis.set_major_locator(FixedLocator(10.**powers))
    axis.set_major_formatter(LogFormatterMathtext())
    axis.set_minor_locator(LogLocator(subs=np.arange(2, 10)*.1, numticks=15))
    axis.set_minor_formatter(NullFormatter())


def burden_hit(panels, out):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica",
                         "Liberation Sans", "DejaVu Sans"], "pdf.fonttype": 42, "text.color": "#0F172A"})
    n = len(panels)
    fig = plt.figure(figsize=(7.2*n, 7.2), dpi=120, facecolor="white")
    grid = fig.add_gridspec(1, n, left=.12/n, right=1-.04/n, top=.875, bottom=.15, wspace=.185)
    all_rows = pd.concat(panels)
    xmax = max(2500, 2.15*all_rows.burden_nmol_day.max())
    ymax = 10**np.ceil(np.log10(max(all_rows.hit_peak.max(), 1e-15))+.35)
    for i, data in enumerate(panels):
        r = data.iloc[0]
        b = data.burden_nmol_day.quantile(.75)
        h = data.hit_peak.quantile(.75)
        positive = data[(data.hit_peak > 0) & (data.burden_nmol_day > 0)]
        if positive.empty:
            raise ValueError("No positive values for a logarithmic map.")
        zero_split = b == 0 or h == 0
        if zero_split:
            b = b or positive.burden_nmol_day.min()/2
            h = h or positive.hit_peak.min()/2
            print("Zero Q75. Positive points are shown above a display break. See CSV for zero values.")
        xmin, ymin = min(.001, b/10), min(20, h/10)
        visible = positive[(positive.burden_nmol_day >= xmin) & (positive.hit_peak >= ymin)]
        sub = grid[i].subgridspec(2, 2, width_ratios=[1, 1.92], height_ratios=[1.82, 1],
                                  wspace=.045, hspace=.045)
        for j, (q, caption) in enumerate(QUADS.items()):
            right, bottom = j % 2 == 1, j >= 2
            ax = fig.add_subplot(sub[j], xscale="log", yscale="log")
            ax.set_xlim((b, xmax) if right else (xmin, b))
            ax.set_ylim((ymin, h) if bottom else (h, ymax))
            ticks(ax.xaxis, ax.get_xlim(), right)
            ticks(ax.yaxis, ax.get_ylim(), not bottom)
            ax.tick_params(which="both", bottom=bottom, labelbottom=bottom, left=not right,
                           labelleft=not right, labelsize=8.3, colors="#1E293B")
            ax.grid(which="major", color="#E2E8F0", lw=.65)
            for side, spine in ax.spines.items():
                if side in ("left" if right else "right", "top" if bottom else "bottom"):
                    spine.set(linestyle="--", color="#64748B", linewidth=.85)
                else:
                    spine.set(color="#334155", linewidth=.9)
            mark = dict(transform=ax.transAxes, clip_on=False, color="#475569", lw=.95)
            if bottom:
                ax.plot(np.array([-.016, .016]) + int(not right), [-.022, .022], **mark)
            if not right:
                ax.plot([-.022, .022], np.array([-.016, .016]) + int(bottom), **mark)
            part = visible[visible.quadrant == q]
            ax.scatter(part.burden_nmol_day, part.hit_peak, s=44, color=part.tissue.map(COLORS).tolist(),
                       edgecolor="white", linewidth=.65, alpha=.93, zorder=4, clip_on=False)
            x, y = (.96 if right else .045), (.05 if bottom else .96)
            if q == "Q3" and len(part):
                pts = ax.transAxes.inverted().transform(ax.transData.transform(
                    part[["burden_nmol_day", "hit_peak"]].to_numpy()))
                x, y = min([(.045, .05), (.955, .05), (.045, .96)],
                           key=lambda pt: np.all(abs(pts-pt) < [.38, .18], axis=1).sum())
            tag = ax.text(x, y,
                          q if i else f"{q}: {caption}", transform=ax.transAxes,
                          ha="right" if x > .5 else "left", va="bottom" if y < .5 else "top",
                          fontsize=7.8, weight="bold", color="#475569", linespacing=1.15)
            labels(ax, part, tag)

        pos = grid[i].get_position(fig)
        cx = (pos.x0 + pos.x1)/2
        target = "HER2" if r.target == "ERBB2" else r.target
        unit = {"mg/m2": "mg m$^{-2}$", "mg/kg": "mg kg$^{-1}$", "mg": "mg"}[r.dose_unit]
        drug = r.drug.replace("_", " ").capitalize()
        schedule = "Single dose" if r.regimen == "single" else "Repeat dosing, initial dose"
        fig.text(cx, .894, f"{drug}–{target} Normal-Tissue Engagement\n"
                 f"{schedule}: {r.dose:g} {unit} (0–{r.sim_days:g} d)", ha="center", weight="bold", fontsize=10.5)
        split = "zero Q75, positive values only" if zero_split else "split at Q75"
        fig.text(cx, .087, f"Tissue Burden (0–{r.sim_days:g} d, nmol·day, log₁₀ scale, {split})",
                 ha="center", weight="bold", fontsize=9)
        fig.text(pos.x0-.087/n, .513, "Cellular Hit\n(Peak bound receptors/cell, log₁₀ scale)",
                 rotation=90, ha="center", va="center", weight="bold", fontsize=9)
        if n > 1:
            fig.text(.012+.497*i, .941, "ab"[i], weight="bold", fontsize=15.5)
    handles = [plt.Line2D([], [], marker="o", linestyle="", color=c, label=t.title())
               for t, c in COLORS.items() if t in set(all_rows.tissue)]
    fig.legend(handles=handles, ncol=len(handles), loc="lower center", bbox_to_anchor=(.5, .013),
               frameon=False, fontsize=9, handletextpad=.25)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"burden_hit.{ext}", dpi=300)
    plt.close(fig)
