"""Draws the five figures from the result tables (PDF, SVG, EPS and 600 dpi TIFF/PNG)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RES, REP, FIG = ROOT / "results", ROOT / "data/reported", ROOT / "figures"
FIG.mkdir(exist_ok=True)
ACC, DARK, MID, LIGHT = "#2F6690", "#2b2b2b", "#7a7a7a", "#c9c9c9"
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Inter", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
    "font.size": 7.5, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": DARK, "text.color": DARK, "axes.labelcolor": DARK,
    "xtick.color": DARK, "ytick.color": DARK, "lines.linewidth": 0.8, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"})


def panel(ax, s, dx=-34):
    ax.annotate(s, (0, 1), xycoords="axes fraction", xytext=(dx, 6), textcoords="offset points", fontsize=9, va="bottom")


def out(fig, name):
    for ext in ("pdf", "svg", "eps"):
        fig.savefig(FIG / f"{name}.{ext}")
    fig.savefig(FIG / f"{name}.png", dpi=600)
    fig.savefig(FIG / f"{name}.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


# ---------------------------------------------------------------- Figure 1
h = pd.read_csv(REP / "best_change_histograms.csv")
fig = plt.figure(figsize=(7.1, 4.1))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.08], left=0.075, right=0.985, top=0.93, bottom=0.115, wspace=0.72, hspace=0.32)
for i, (who, lab, resp) in enumerate((("NCI reader", "NCI reader", "33/50"), ("first central review", "First central review", "22/50"))):
    ax = fig.add_subplot(gs[i, 0])
    g = h[(h.cohort == "SPRINT") & (h.assessor == who)]
    x = (g.bin_upper + g.bin_lower) / 2
    ax.bar(x, g["count"], width=4.5, color=[ACC if u <= -20 else LIGHT for u in g.bin_upper], linewidth=0)
    ax.axvline(-20, color=DARK, lw=0.6, ls=(0, (3, 2)))
    ax.set(xlim=(12, -57), ylim=(0, 12.5), yticks=[0, 4, 8, 12], xticks=[10, 0, -10, -20, -30, -40, -50])
    ax.set_xticklabels(["10", "0", "−10", "−20", "−30", "−40", "−50"])
    ax.text(0.03, 1.0, f"{lab}\nConfirmed\nresponse {resp}", transform=ax.transAxes, va="top", ha="left", fontsize=7, linespacing=1.35)
    ax.set_ylabel("Participants")
    if i:
        ax.set_xlabel("Best change in target volume (%)")
    else:
        panel(ax, "A")
        ax.tick_params(labelbottom=False)
ax = fig.add_subplot(gs[:, 1])
r = pd.read_csv(RES / "response_rates.csv")


def get(s, p, k):
    return r[(r.study == s) & (r.population == p) & r.reader.str.contains(k)].iloc[0]


groups = [("Selumetinib, children", [("SPRINT, NCI reader", ("SPRINT", "children", "NCI")), ("SPRINT, first central review", ("SPRINT", "children", "first")),
                                     ("SPRINT, second central review", ("SPRINT", "children", "second")), ("Chinese phase 1, investigator", ("Chinese phase 1", "children", "invest")),
                                     ("Chinese phase 1, central review", ("Chinese phase 1", "children", "central")), ("Korean phase 2, institutional", ("Korean phase 2", "children", "inst")),
                                     ("Japanese phase 1, central review", ("Japanese phase 1", "children", "central"))]),
          ("Selumetinib, adults", [("NCI adult trial, NCI reader", ("NCI adult trial", "adults", "NCI")), ("Chinese phase 1, investigator", ("Chinese phase 1", "adults", "invest")),
                                   ("Chinese phase 1, central review", ("Chinese phase 1", "adults", "central")), ("Korean phase 2, institutional", ("Korean phase 2", "adults", "inst")),
                                   ("KOMET, any time, central review", ("KOMET final", "adults", "central")), ("KOMET, by cycle 16, central review", ("KOMET", "adults", "central"))]),
          ("Mirdametinib", [("ReNeu children, central review", ("ReNeu", "children", "central")), ("ReNeu adults, central review", ("ReNeu", "adults", "central")),
                            ("NF106, NCI reader", ("NF106", "16 to 39 years", "NCI"))])]
y, ticks, labs = 0, [], []
for title, items in groups:
    ax.text(-0.02, y, title, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7, style="italic", color=MID)
    y += 1
    for lab, k in items:
        d = get(*k)
        cen = d.reader_class == "central"
        ax.plot([d.lo, d.hi], [y, y], color=ACC if cen else DARK, lw=0.7)
        ax.plot(d.pct, y, "o" if cen else "s", ms=3.6, mfc=ACC if cen else "white", mec=ACC if cen else DARK, mew=0.7)
        ticks.append(y), labs.append(lab)
        y += 1
    y += 0.4
ax.set(ylim=(y - 0.3, -0.6), xlim=(0, 100), xticks=[0, 20, 40, 60, 80, 100], xlabel="Confirmed response rate, % (95% CI)", yticks=ticks)
ax.set_yticklabels(labs)
ax.tick_params(axis="y", length=0)
ax.spines["left"].set_visible(False)
ax.plot(3, -0.05, "o", ms=3.6, mfc=ACC, mec=ACC, clip_on=False), ax.text(6, -0.05, "Central review", va="center", fontsize=7)
ax.plot(43, -0.05, "s", ms=3.6, mfc="white", mec=DARK, mew=0.7), ax.text(46, -0.05, "Trial or local reader", va="center", fontsize=7)
panel(ax, "B", dx=-128)
out(fig, "figure1")

# ---------------------------------------------------------------- Figure 2
o = pd.read_csv(RES / "response_onset.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.1), gridspec_kw=dict(left=0.08, right=0.985, top=0.9, bottom=0.33, wspace=0.78, width_ratios=[1.2, 1]))
sty = {"SPRINT": (DARK, "-", "SPRINT (NCI reader)", 0), "NCI adult trial": (DARK, (0, (4, 2)), "NCI adult trial (NCI reader)", 1.2),
       "ReNeu children": (MID, "-", "ReNeu children (central)", 0), "ReNeu adults": (MID, (0, (4, 2)), "ReNeu adults (central)", 0),
       "KOMET": (ACC, "-", "KOMET (central)", 0)}
for c, (col, ls, lab, dy) in sty.items():
    g = o[(o.cohort == c) & (o.after_cycles <= 24)]
    x = [0] + list(g.after_cycles) + [28]
    yv = [0] + list(100 * g.cumulative / g.n_analysed)
    yv += [yv[-1]] * (len(x) - len(yv))
    a.step(x, yv, where="post", color=col, ls=ls, lw=1.2 if c == "KOMET" else 0.8)
    a.text(28.5, yv[-1] + {"SPRINT": 2.5, "NCI adult trial": 0}.get(c, 0), lab, va="center", fontsize=6.6, color=col if col != MID else "#5f5f5f", linespacing=1.1)
a.axvline(12, color=LIGHT, lw=0.6, zorder=0)
a.text(12.2, 77, "last onset that can be\nconfirmed by cycle 16", fontsize=6.6, color="#5f5f5f", va="top", linespacing=1.15)
a.set(xlim=(0, 28), ylim=(0, 78), xticks=[0, 4, 8, 12, 16, 20, 24], yticks=[0, 20, 40, 60], xlabel="Completed cycles", ylabel="Onset of confirmed response,\n% of participants")
panel(a, "A")
t = pd.read_csv(RES / "adult_nci_confirmed_response_by_cycle.csv")
t = t[t.cycles.isin([4, 8, 12, 16, 24, 36, 60])]
xp = np.arange(len(t))
b.vlines(xp, t.lo, t.hi, color=DARK, lw=0.7)
b.plot(xp, t.pct_of_33, "o", ms=3.8, color=DARK)
b.set(xticks=xp, ylim=(0, 82), yticks=[0, 20, 40, 60, 80], ylabel="Confirmed response in\nNCI adult trial, % (95% CI)", xlim=(-0.4, len(t) - 0.6))
b.set_xticklabels(t.cycles)
b.set_xlabel("Completed cycles")
for k, (lab, col) in enumerate((("Confirmed", "confirmed_cumulative"), ("Under observation", "completed_cycle"), ("Scanned", "scan_available"))):
    yy = -0.30 - 0.075 * k
    b.text(-0.06, yy, lab, transform=b.transAxes, ha="right", va="center", fontsize=6.6)
    for xi, v in zip(xp, t[col]):
        b.text(xi, yy, str(v), transform=b.get_xaxis_transform(), ha="center", va="center", fontsize=6.6)
panel(b, "B")
out(fig, "figure2")

# ---------------------------------------------------------------- Figure 3
fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 3.0), gridspec_kw=dict(left=0.075, right=0.975, top=0.9, bottom=0.2, wspace=0.34, width_ratios=[1.05, 1]))
steps = [("SPRINT\nNCI reader\nany time", get("SPRINT", "children", "NCI")), ("SPRINT\ncentral review\nany time", get("SPRINT", "children", "first")),
         ("KOMET\ncentral review\nany time", get("KOMET final", "adults", "central")), ("KOMET\ncentral review\nby cycle 16", get("KOMET", "adults", "central"))]
acc = pd.read_csv(RES / "reader_window_remainder.csv").set_index("quantity")
for i, (lab, d) in enumerate(steps):
    col = DARK if i < 2 else ACC
    a.vlines(i, d.lo, d.hi, color=col, lw=0.7)
    a.plot(i, d.pct, "s" if i == 0 else "o", ms=4.2, mfc="white" if i == 0 else col, mec=col, mew=0.8)
    a.text(i + 0.1, d.pct, f"{d.pct:.0f}%", va="center", fontsize=7)
for i, (k, lab) in enumerate((("reader_pp", "Reader"), ("remainder_pp", "Remainder"), ("window_pp", "Window"))):
    a.text(i + 0.5, 96, f"{lab}\n{acc.estimate[k]:.0f} points", ha="center", va="top", fontsize=7, linespacing=1.25, color=DARK)
a.set(xlim=(-0.35, 3.5), ylim=(0, 97), yticks=[0, 20, 40, 60, 80], xticks=range(4), ylabel="Confirmed response rate, % (95% CI)")
a.set_xticklabels([s[0] for s in steps], fontsize=6.8)
a.tick_params(axis="x", length=0)
panel(a, "A")
R, Wd = np.meshgrid(np.linspace(0.3, 1, 200), np.linspace(0.4, 1, 200))
Zv = 100 * 21 / 33 * R * Wd
cs = b.contour(R, Wd, Zv, levels=[10, 15, 30, 40, 50], colors=LIGHT, linewidths=0.6)
b.clabel(cs, fmt="%d%%", fontsize=6.6, colors="#5f5f5f", inline_spacing=3, manual=[(0.33, 0.48), (0.56, 0.42), (0.9, 0.52), (0.95, 0.66), (0.92, 0.86)])
c2 = b.contour(R, Wd, Zv, levels=[100 * 14 / 71, 100 * 17 / 71], colors=ACC, linewidths=1.1, linestyles=["-", (0, (4, 2))])
rr = acc.loc["reader_ratio"]
for w, lab, m in ((13 / 21, "NCI adult trial", "s"), (17 / 24, "ReNeu adults", "D"), (14 / 17, "KOMET", "o")):
    b.plot([rr.lo, rr.hi], [w, w], color=DARK, lw=0.6)
    b.plot(rr.estimate, w, m, ms=4, mfc="white" if m != "o" else DARK, mec=DARK, mew=0.8)
    b.text(rr.hi + 0.012, w + 0.0, lab, va="center", fontsize=6.8, bbox=dict(fc="white", ec="none", pad=0.4))
b.set(xlim=(0.3, 1.0), ylim=(0.4, 1.0), xlabel="Reader ratio (central ÷ NCI response rate)", ylabel="Share of responses with\nonset by cycle 12", xticks=[0.4, 0.6, 0.8, 1.0], yticks=[0.4, 0.6, 0.8, 1.0])
b.text(0.42, 1.022, "(observed in KOMET)", fontsize=6.6, color=ACC, va="center", ha="left")
b.annotate("20%", (14 / 71 / (21 / 33), 1.0), xytext=(0, 2), textcoords="offset points", ha="center", va="bottom", fontsize=6.6, color=ACC)
b.annotate("24%", (17 / 71 / (21 / 33), 1.0), xytext=(2, 2), textcoords="offset points", ha="center", va="bottom", fontsize=6.6, color=ACC)
panel(b, "B")
out(fig, "figure3")

# ---------------------------------------------------------------- Figure 4
t = pd.read_csv(RES / "komet_threshold_differences.csv")
fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.7), gridspec_kw=dict(left=0.075, right=0.985, top=0.9, bottom=0.17, wspace=0.28))
a.axvline(20, color=LIGHT, lw=0.6, zorder=0), b.axvline(20, color=LIGHT, lw=0.6, zorder=0)
a.plot(t.threshold, t.pct_sel, "-o", color=ACC, ms=3.4)
a.plot(t.threshold, t.pct_pbo, "-o", color=MID, ms=3.4, mfc="white", mew=0.7, clip_on=False, zorder=5)
a.text(21, 63.5, "Selumetinib (n = 71)", color=ACC, fontsize=7, va="center")
a.annotate("Placebo (n = 74)", (25.4, 1.6), xytext=(27, 22), color="#5f5f5f", fontsize=7, va="center", ha="left", arrowprops=dict(arrowstyle="-", lw=0.4, color=MID, shrinkB=2))
a.set(ylim=(0, 80), yticks=[0, 20, 40, 60, 80], xticks=range(10, 51, 10), xlabel="Minimum reduction in target volume (%)", ylabel="Participants reaching threshold (%)", xlim=(3, 52))
panel(a, "A")
b.axhline(0, color=DARK, lw=0.5)
b.vlines(t.threshold, t.sim_lo, t.sim_hi, color=MID, lw=0.6)
b.vlines(t.threshold, t.lo, t.hi, color=ACC, lw=1.4)
b.plot(t.threshold, t.diff_pp, "o", color=ACC, ms=3.6)
b.set(xticks=range(10, 51, 10), xlabel="Minimum reduction in target volume (%)", ylabel="Selumetinib minus placebo\n(percentage points, 95% CI)", xlim=(3, 52), ylim=(-18, 70), yticks=[-10, 0, 20, 40, 60])
b.set_yticklabels(["−10", "0", "20", "40", "60"])
panel(b, "B")
out(fig, "figure4")

# ---------------------------------------------------------------- Figure 5
v = pd.read_csv(RES / "volume_by_visit.csv")
fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.25), sharey=True, gridspec_kw=dict(left=0.15, right=0.985, top=0.92, bottom=0.31, wspace=0.24))
sets = [[("SPRINT", DARK, "s", "white", -0.35, "SPRINT"), ("KOMET selumetinib", ACC, "o", ACC, 0, "KOMET, selumetinib"), ("KOMET placebo", MID, "o", "white", 0.35, "KOMET, placebo")],
        [("ReNeu children", DARK, "s", "white", -0.25, "ReNeu children"), ("ReNeu adults", ACC, "o", ACC, 0.25, "ReNeu adults")]]
pos = {"SPRINT": (16.5, -34.5), "KOMET selumetinib": (17.5, -5), "KOMET placebo": (5.2, 10.5), "ReNeu children": (11.5, -41.5), "ReNeu adults": (13.4, -15)}
for ax, S, pl in zip(axs, sets, "AB"):
    ax.axhline(0, color=DARK, lw=0.5), ax.axhline(-20, color=LIGHT, lw=0.6, zorder=0)
    for k, (c, col, m, mfc, dx, lab) in enumerate(S):
        g = v[v.cohort == c]
        ax.errorbar(g.after_cycles + dx, g["mean"], yerr=[g["mean"] - g.mean_lo, g.mean_hi - g["mean"]], color=col, marker=m, mfc=mfc, ms=3.6, mew=0.7, lw=0.8, elinewidth=0.7)
        ax.text(*pos[c], lab, fontsize=7, color=col if col != MID else "#5f5f5f", va="center")
        yy = -0.27 - 0.068 * k
        ax.text(1.6, yy, lab.replace("KOMET, ", "KOMET ") if pl == "A" else lab.replace("ReNeu ", "").capitalize(), transform=ax.get_xaxis_transform(), ha="right", va="center", fontsize=6.6)
        for x, n in zip(g.after_cycles, g.n):
            ax.text(x, yy, str(n), transform=ax.get_xaxis_transform(), ha="center", va="center", fontsize=6.6)
    ax.set(xlim=(2.4, 25.6), xticks=[4, 8, 12, 16, 20, 24], xlabel="Completed cycles", ylim=(-50, 14), yticks=[-40, -30, -20, -10, 0, 10])
    ax.set_yticklabels(["−40", "−30", "−20", "−10", "0", "10"])
    panel(ax, pl, dx=-34 if pl == "A" else -10)
axs[0].set_ylabel("Mean change in target volume, % (95% CI)")
out(fig, "figure5")
