#!/usr/bin/env python3
"""Figure 4: joint evaluation in the temperature-water activity plane.

Draws the ice line (Murphy & Koop 2005), the single-axis records of
population growth (-15 C; a_w = 0.635), the cell-division value (0.585),
growth of Planococcus halocryophilus at -15 C, the seasonal path of
Arctic sea-ice brine, saturated CaCl2 brine (Don Juan Pond), modeled
Mars brines and the vitrification range of cells in contact with ice.

The Mars brine points were read from the earlier version of this figure,
which plotted values from Rivera-Valentin et al. (2020); check them
against that source before reuse.

Run:  python fig4_temperature_water_activity.py
Writes fig4_temperature_water_activity.png beside this script.
"""
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import life_space_calculations as L  # noqa: E402

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})

NAVY, ICEBLUE, MARS, DJP, GREY = "#1F4E79", "#2E7DBF", "#B5530C", "#7B2D8E", "#6B6B6B"
T_REC, AW_REC, AW_DIV = -15.0, 0.635, 0.585

fig, ax = plt.subplots(figsize=(5.83, 3.64))
fig.subplots_adjust(left=0.105, right=0.985, bottom=0.13, top=0.975)
xmin, xmax, ymin, ymax = -80, 30, 0.15, 1.02

T = np.linspace(xmin, 0, 400)
aw = np.array([L.aw_ice(t) for t in T])
ax.fill_between(T, aw, ymax, facecolor="none", edgecolor="#B5B5B5", hatch="////", linewidth=0, zorder=1)

# region inside the single-axis records and below the ice line
Tb = np.linspace(T_REC, 0, 200)
awb = np.array([L.aw_ice(t) for t in Tb])
xs = np.concatenate([[T_REC], Tb, [0, xmax, xmax, T_REC]])
ys = np.concatenate([[AW_REC], awb, [ymax, ymax, AW_REC, AW_REC]])
ax.add_patch(Polygon(np.column_stack([xs, ys]), closed=True, facecolor="#E6ECF4", edgecolor="none", zorder=0))

ax.axvspan(-26, -10, color="#DDDDDD", zorder=0.5, lw=0)
ax.text(-18, 0.21, "vitrification", rotation=90, ha="center", va="bottom", color="#555555", fontsize=7)

ax.axvline(T_REC, color=NAVY, ls=(0, (4, 3)), lw=1.0, zorder=2)
ax.axhline(AW_REC, color=NAVY, ls=(0, (4, 3)), lw=1.0, zorder=2)
ax.axhline(AW_DIV, color=GREY, ls=(0, (1, 2)), lw=1.0, zorder=2)
ax.text(29, AW_REC + 0.008, r"growth record, $a_{\mathrm{w}}$ = 0.635", ha="right", va="bottom", color=NAVY, fontsize=7)
ax.text(29, AW_DIV - 0.008, r"cell division, $a_{\mathrm{w}}$ = 0.585", ha="right", va="top", color=GREY, fontsize=7)
ax.text(T_REC - 1.0, 1.005, "\u221215 \u00b0C", ha="right", va="top", color=NAVY, fontsize=7)

ax.plot(T, aw, color=NAVY, lw=1.6, zorder=4)
p0 = ax.transData.transform((-50, L.aw_ice(-50)))
p1 = ax.transData.transform((-44, L.aw_ice(-44)))
ang = np.degrees(np.arctan2(p1[1] - p0[1], p1[0] - p0[0]))
ax.text(-49, L.aw_ice(-49) + 0.045, "ice line", rotation=ang, color=NAVY, fontsize=7,
        ha="center", va="bottom", rotation_mode="anchor")

# seasonal path of sea-ice brine along the ice line
Ts = np.linspace(-35, -2, 100)
ax.plot(Ts, [L.aw_ice(t) for t in Ts], color=ICEBLUE, lw=5, alpha=0.35, solid_capstyle="round", zorder=3)
for a, b in ((-24, -29), (-10, -5)):
    ax.annotate("", xy=(b, L.aw_ice(b)), xytext=(a, L.aw_ice(a)),
                arrowprops=dict(arrowstyle="-|>", color=ICEBLUE, lw=1.2, mutation_scale=9), zorder=5)
ax.text(3, 1.0, "sea-ice brine:\nwinter cooling,\nspring warming", color="#1D5E94", fontsize=8, va="top", ha="left")

# measured growth on the ice line (P. halocryophilus; medium freezes near -16 C)
aw_p = L.aw_ice(-16.5)
ax.plot([T_REC], [aw_p], marker="*", ms=10, mfc="white", mec="black", mew=1.0, zorder=6, ls="none")
ax.annotate(r"growth of $\it{P.\ halocryophilus}$", xy=(T_REC, aw_p), xytext=(3, 0.818), fontsize=7,
            ha="left", va="center", arrowprops=dict(arrowstyle="-", color="black", lw=0.6, shrinkA=1, shrinkB=5), zorder=6)
ax.text(6, 0.735, "within the\nsingle-axis records", color=NAVY, fontsize=8, va="center", ha="left")

# Don Juan Pond: saturated CaCl2 brine at 25 C and near its eutectic (Toner et al. 2017)
djp = np.array([[25.0, 0.28], [-50.0, 0.61]])
ax.plot(djp[:, 0], djp[:, 1], color=DJP, ls=(0, (1, 2)), lw=1.2, zorder=3)
ax.plot(djp[:, 0], djp[:, 1], marker="s", ms=6, color=DJP, ls="none", zorder=6)
ax.text(25, 0.235, "Don Juan Pond\n(saturated CaCl$_2$)", color=DJP, fontsize=8, ha="right", va="top")

# modeled Mars brines (read from the earlier figure; Rivera-Valentin et al. 2020)
mars = np.array([[-68.2, 0.80], [-63.2, 0.77], [-67.2, 0.56], [-75.2, 0.52], [-56.2, 0.21], [-48.2, 0.24]])
ax.add_patch(Polygon(mars[[0, 1, 5, 4, 3]], closed=True, facecolor="#F3E1D3", edgecolor="#E7C3A6", lw=0.8, zorder=2.5))
ax.plot(mars[:, 0], mars[:, 1], "o", color=MARS, ms=5, zorder=6)
ax.text(-77, 0.40, "Mars\nbrines", color=MARS, fontsize=8, ha="left", va="center")

ax.text(-58, 0.985, "no liquid stable\nagainst ice", color="#444444", fontsize=8, ha="center", va="top",
        bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="none"))
ax.set_xlim(xmin, xmax)
ax.set_ylim(ymin, ymax)
ax.set_xlabel("Temperature (\u00b0C)")
ax.set_ylabel(r"Water activity, $a_{\mathrm{w}}$")
ax.set_yticks(np.arange(0.2, 1.01, 0.1))
fig.savefig(HERE / "fig4_temperature_water_activity.png", dpi=400)
