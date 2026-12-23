"""Draw the three figures of the project report from the saved results.
Run from the repo root: python corrected/report/make_figures.py"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
import angiogenesis as ag  # noqa: E402
import spheroid as sp      # noqa: E402

BLUE, ORANGE, GREEN, GREY = "#0072B2", "#D55E00", "#009E73", "#777777"
plt.rcParams.update({"font.family": "Segoe UI", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
                     "legend.fontsize": 6.8, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.7, "lines.linewidth": 1.4, "legend.frameon": False, "svg.fonttype": "path"})


def table(name):
    with open(os.path.join(ROOT, "results", name), newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k not in ("cell_line", "parameter")} | {
        k: [r[k] for r in rows] for k in rows[0] if k in ("cell_line", "parameter")}


def save(fig, name):
    fig.savefig(os.path.join(HERE, name), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


def letter(ax, text):
    ax.set_title(text, loc="left", fontweight="bold")


def figure1():
    run = ag.run_nutrient_model(0.0, 0.5, dt=0.1, t_end=100, D=0.2, alpha0=1, n_max=1, v_max=4, D_c=40, L=8,
                                supply_ratio=0.1, cutoff=1e-3, snapshot_steps=[1000])
    fig, axes = plt.subplots(1, 5, figsize=(7.1, 1.5), gridspec_kw={"width_ratios": [1, 1, 1, 0.12, 1.4], "wspace": 0.3})
    for ax, field, title, cmap, top in zip(axes, run["snapshots"][1000], ("a  Tumour", "b  Nutrient", "c  Vessels"),
                                           ("viridis", "Blues_r", "magma"), (0.6, 0.6, 4)):
        im = ax.imshow(field, origin="lower", cmap=cmap, vmin=0, vmax=top)
        ax.axvline(field.shape[1] / 2, color="white", lw=0.8, ls="--")
        ax.set_xticks([]); ax.set_yticks([])
        ax.spines[:].set_visible(False)
        letter(ax, title)
        fig.colorbar(im, ax=ax, shrink=0.75, pad=0.03).outline.set_visible(False)
    d = table("time_course_model06.csv")
    axes[3].set_visible(False)
    ax = axes[4]
    ax.plot(d["t"], d["split_density_active"], color=ORANGE, label="new vessels allowed")
    ax.plot(d["t"], d["split_density_blocked"], color=BLUE, label="new vessels blocked")
    ax.set(xlabel="time", ylabel="mean density", ylim=(0, 0.8)); ax.legend(loc="upper right")
    letter(ax, "d  Density in each half")
    save(fig, "figure1.svg")


def figure2():
    d, b = table("switch_model16.csv"), table("switch_model16_box_check.csv")
    fig, axes = plt.subplots(1, 3, figsize=(7.1, 1.8), gridspec_kw={"wspace": 0.38})
    ax = axes[0]
    ax.plot(d["t"], d["active_mass"], color=ORANGE, label="new vessels")
    ax.plot(d["t"], d["blocked_mass"], color=BLUE, label="no new vessels")
    ax.set(xlabel="time", ylabel="tumour amount"); ax.legend(loc="upper left"); letter(ax, "a  Growth")
    ax = axes[1]
    ax.plot(d["t"], d["active_tumour_far_edge_x"], color=ORANGE, label="new vessels")
    ax.plot(d["t"], d["blocked_tumour_far_edge_x"], color=BLUE, label="no new vessels")
    ax.axhspan(0, 5, color=GREY, alpha=0.3, lw=0); ax.text(300, 7, "existing vessel", ha="right", color="#555555", fontsize=6.8)
    ax.set(xlabel="time", ylabel="outer edge (grid cells)", ylim=(0, 125)); ax.legend(loc="upper left"); letter(ax, "b  Spread into tissue")
    ax = axes[2]
    ax.plot(b["t"], b["blocked_200_mass"], color=GREY, ls="--", label="200 cells (v1.1)")
    ax.plot(b["t"], b["blocked_400_mass"], color=BLUE, label="400 cells")
    ax.plot(b["t"], b["blocked_600_mass"], color="black", ls=":", label="600 cells")
    ax.set(xlabel="time", ylabel="tumour amount", ylim=(0, None)); ax.legend(loc="upper left"); letter(ax, "c  Domain length check")
    save(fig, "figure2.svg")


def figure3():
    sizes, core = [2500, 5000, 10000], table("spheroid_core.csv")
    fig, axes = plt.subplots(1, 4, figsize=(7.1, 2.05), gridspec_kw={"wspace": 0.42})
    for k, (line, first) in enumerate((("983b", 4.0), ("793b", 5.0))):
        days, fine = np.arange(first, 22.0), np.linspace(first, 21, 100)
        mean = sp.load(os.path.join(ROOT, "data", "spheroids", "IncucyteData.csv"), line, sizes, days)[0]
        b = sp.fit("nutrient", days, mean, starts=3)
        curve = sp.nutrient_growth(b["R0"], fine, **b["params"])
        here = np.array(core["cell_line"]) == f"WM{line}"
        for i, (size, color) in enumerate(zip(sizes, (BLUE, ORANGE, GREEN))):
            axes[2 * k].plot(days, mean[:, i], "o", ms=2.2, color=color, label=f"{size:,} cells")
            axes[2 * k].plot(fine, curve[:, i], color=color, lw=1.1)
            pick = here & (core["cells_seeded"] == size)
            axes[2 * k + 1].plot(core["day"][pick], core["measured"][pick], "o", ms=2.8, color=color)
            axes[2 * k + 1].plot(fine, sp.core_fraction(curve[:, i], b["params"]["Rc"]), color=color, lw=1.1)
        axes[2 * k].set(xlabel="day", ylabel="radius (µm)", ylim=(130, 380))
        axes[2 * k + 1].set(xlabel="day", ylabel="dead core / radius", ylim=(-0.03, 1))
        letter(axes[2 * k], f"{'ac'[k]}  WM{line} size"); letter(axes[2 * k + 1], f"{'bd'[k]}  WM{line} core")
    axes[0].legend(loc="lower right", handletextpad=0.1, borderaxespad=0)
    save(fig, "figure3.svg")


if __name__ == "__main__":
    figure1()
    figure2()
    figure3()
