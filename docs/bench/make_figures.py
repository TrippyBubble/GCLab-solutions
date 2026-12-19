"""Draws the README's comparison figures from speed.tsv, accuracy.tsv and agreement.tsv in this folder.

Run from the repository root:  python docs/bench/make_figures.py   (needs matplotlib and Pillow)
"""
import csv, math, pathlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent.parent / ".github" / "readme"
CORAL = "#FF383C"
BLUE, GREY, INK, MUTED, GRID = "#2E5BFF", "#7C8599", "#141A2B", "#5B6478", "#E6E9F0"
for f in ("Inter", "DejaVu Sans"):
    if any(f == x.name for x in font_manager.fontManager.ttflist):
        plt.rcParams["font.family"] = f
        break
plt.rcParams.update({"axes.edgecolor": GRID, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
                     "axes.labelcolor": MUTED, "font.size": 11})

def rows(name):
    with open(HERE / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

def human(s):
    if s < 1e-3: return f"{s*1e6:.2g} µs" if s*1e6 < 10 else f"{s*1e6:.0f} µs"
    if s < 1: return f"{s*1e3:.3g} ms"
    return f"{s:.2f} s"

def legend(fig, x, y):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", ms=9, color=c) for c in (BLUE, GREY)]
    lg = fig.legend(h, ["GCLab", "Reference program"], loc="upper left", bbox_to_anchor=(x, y), ncol=2,
                    frameon=False, fontsize=11, handletextpad=0.3, columnspacing=1.4, borderaxespad=0, borderpad=0)
    lg.get_texts()[0].set_fontweight("semibold")
    lg.get_texts()[1].set_color(MUTED)

def speed():
    data = rows("speed.tsv")
    n = len(data)
    fig, ax = plt.subplots(figsize=(12, 0.72 * n + 1.9), dpi=200)
    fig.subplots_adjust(left=0.33, right=0.85, top=1 - 1.05 / (0.72 * n + 1.9), bottom=0.55 / (0.72 * n + 1.9))
    ax.set_xscale("log")
    for i, r in enumerate(data):
        y = n - 1 - i
        g, ref = float(r["gclab_s"]), float(r["reference_s"])
        ax.plot([g, ref], [y, y], color=GRID, lw=5, solid_capstyle="round", zorder=1)
        ax.scatter([ref], [y], s=95, color=GREY, zorder=2, edgecolor="white", linewidth=2)
        ax.scatter([g], [y], s=95, color=BLUE, zorder=3, edgecolor="white", linewidth=2)
        ax.text(g / 1.6, y, human(g), ha="right", va="center", fontsize=9.5, color=BLUE, fontweight="semibold")
        ax.text(ref * 1.6, y, human(ref), ha="left", va="center", fontsize=9.5, color=MUTED)
        ax.text(-0.02, y + 0.12, r["task"], transform=ax.get_yaxis_transform(), ha="right", fontsize=11.5,
                fontweight="semibold")
        ax.text(-0.02, y - 0.22, f'{r["detail"]} · vs {r["reference"]}', transform=ax.get_yaxis_transform(),
                ha="right", fontsize=9, color=MUTED)
        ax.text(1.02, y, f"{ref / g:.1f}× faster" if ref / g < 10 else f"{ref / g:.0f}× faster",
                transform=ax.get_yaxis_transform(), va="center", fontsize=11.5, fontweight="semibold", color=BLUE)
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_yticks([])
    lo = min(float(r["gclab_s"]) for r in data) / 8
    hi = max(float(r["reference_s"]) for r in data) * 8
    ax.set_xlim(lo, hi)
    ticks = [t for t in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1, 10) if lo <= t <= hi]
    ax.set_xticks(ticks, [{1e-7: "0.1 µs", 1e-6: "1 µs", 1e-5: "10 µs", 1e-4: "0.1 ms", 1e-3: "1 ms",
                           1e-2: "10 ms", 1e-1: "0.1 s", 1: "1 s", 10: "10 s"}[t] for t in ticks])
    ax.minorticks_off()
    ax.grid(axis="x", color=GRID, lw=1)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("time for one task, log scale (shorter is better)", fontsize=10)
    fig.text(0.33, 1 - 0.32 / (0.72 * n + 1.9), "Speed against the programs labs use", fontsize=15,
             fontweight="bold", va="top")
    fig.text(0.85, 1 - 0.42 / (0.72 * n + 1.9), "one thread each", ha="right", va="top", fontsize=9.5, color=MUTED)
    legend(fig, 0.33, 1 - 0.85 / (0.72 * n + 1.9))
    fig.savefig(OUT / "bench-speed.png", facecolor="white")
    plt.close(fig)

def accuracy():
    data = rows("accuracy.tsv")
    panels = []
    for r in data:
        if not panels or panels[-1][0] != r["panel"]:
            panels.append((r["panel"], []))
        panels[-1][1].append(r)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.6), dpi=200)
    fig.subplots_adjust(left=0.03, right=0.975, top=0.70, bottom=0.10, wspace=0.12)
    # Gene finding panels side by side, then the alignment and Tm panels.
    order = [p for p in panels]
    merged = {}
    for title, rs in order:
        key = title.split(":")[0]
        merged.setdefault(key, []).append((title, rs))
    flat = []
    for key, items in merged.items():
        rs = []
        for title, r in items:
            for x in r:
                x = dict(x)
                x["label"] = f'{title.split(": ", 1)[1]} · vs {x["reference"]}'
                rs.append(x)
        flat.append((key, rs))
    for ax, (key, rs) in zip(axes.flat, flat):
        vals = [float(v) for r in rs for v in (r["gclab"], r["reference_value"])]
        span = max(vals) - min(vals)
        pad = max(span * 0.7, 0.025 * max(vals))
        ax.set_xlim(min(vals) - pad, max(vals) + pad)
        n = len(rs)
        for i, r in enumerate(rs):
            y = n - 1 - i
            g, ref = float(r["gclab"]), float(r["reference_value"])
            ax.plot([g, ref], [y, y], color=GRID, lw=5, solid_capstyle="round", zorder=1)
            ax.scatter([ref], [y], s=90, color=GREY, zorder=2, edgecolor="white", linewidth=2)
            ax.scatter([g], [y], s=90, color=BLUE, zorder=3, edgecolor="white", linewidth=2)
            fmt = (lambda v: f"{v:.2f}") if max(vals) > 10 else (lambda v: f"{v:.3f}")
            off = 0.035 * (ax.get_xlim()[1] - ax.get_xlim()[0])
            gl, rl = (g - off, ref + off) if g <= ref else (g + off, ref - off)
            ax.text(gl, y, fmt(g), ha="right" if g <= ref else "left", va="center", fontsize=9.5, color=BLUE,
                    fontweight="semibold")
            ax.text(rl, y, fmt(ref), ha="left" if g <= ref else "right", va="center", fontsize=9.5, color=MUTED)
            ax.text(ax.get_xlim()[0], y + 0.42, r["label"], fontsize=8.8, color=MUTED, va="center")
        ax.set_ylim(-0.6, n - 0.25)
        ax.set_yticks([])
        ax.grid(axis="x", color=GRID, lw=1)
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        better = rs[0]["better"]
        ax.set_title(key, loc="left", fontsize=12.5, fontweight="semibold", pad=20)
        ax.text(0, 1.04, f'{rs[0]["metric"]} ({better} is better)', transform=ax.transAxes, fontsize=9.5,
                color=MUTED)
        ax.tick_params(axis="x", labelsize=9)
    fig.text(0.03, 0.965, "Accuracy against the programs labs use", fontsize=15, fontweight="bold", va="top")
    fig.text(0.975, 0.955, "the axes are zoomed in: the gaps are small", ha="right", va="top", fontsize=9.5,
             color=MUTED)
    legend(fig, 0.03, 0.885)
    fig.savefig(OUT / "bench-accuracy.png", facecolor="white")
    plt.close(fig)

def agreement():
    data = rows("agreement.tsv")
    fig = plt.figure(figsize=(12, 2.55), dpi=200)
    fig.text(0.02, 0.92, "Same answers as the reference programs", fontsize=15, fontweight="bold", va="top")
    w = 0.96 / len(data)
    for i, r in enumerate(data):
        x0 = 0.02 + i * w
        ax = fig.add_axes([x0 + 0.004, 0.06, w - 0.012, 0.68])
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.patch.set_alpha(0)
        for s in ax.spines.values():
            s.set_visible(False)
        from matplotlib.patches import FancyBboxPatch
        ax.add_patch(FancyBboxPatch((0.02, 0.03), 0.96, 0.94, boxstyle="round,pad=0,rounding_size=0.06",
                                    mutation_aspect=2.4, facecolor="#F4F6FB", edgecolor="none", zorder=0))
        ax.text(0.07, 0.78, r["value"], fontsize=21, fontweight="bold", color=BLUE, va="center")
        ax.text(0.07, 0.50, r["what"], fontsize=10.5, fontweight="semibold", va="center")
        if r.get("extra"):
            ax.text(0.07, 0.30, r["note"], fontsize=8.5, color=MUTED, va="center")
            ax.text(0.07, 0.15, r["extra"], fontsize=9.5, color=CORAL, fontweight="semibold", va="center")
        else:
            ax.text(0.07, 0.22, r["note"], fontsize=8.5, color=MUTED, va="center")
    fig.savefig(OUT / "bench-agreement.png", facecolor="white")
    plt.close(fig)

def cores():
    data = rows("cores.tsv")
    n = len(data)
    H = 0.7 * n + 1.9
    fig, ax = plt.subplots(figsize=(12, H), dpi=200)
    fig.subplots_adjust(left=0.31, right=0.83, top=1 - 1.5 / H, bottom=0.55 / H)
    ax.set_xscale("log")
    allv = []
    for i, r in enumerate(data):
        base = (n - 1 - i) * 1.0
        for dy, col, gk, rk, tag in ((0.085, BLUE, "gclab_1", "reference_1", "1 core"),
                                     (-0.085, CORAL, "gclab_n", "reference_n", "4 cores")):
            y = base + dy
            g, ref = float(r[gk]), float(r[rk]); allv += [g, ref]
            ax.plot([g, ref], [y, y], color=GRID, lw=3.5, solid_capstyle="round", zorder=1)
            ax.scatter([ref], [y], s=55, color=GREY, zorder=2, edgecolor="white", linewidth=1.5)
            ax.scatter([g], [y], s=55, color=col, zorder=3, edgecolor="white", linewidth=1.5)
            ax.text(g / 1.22, y, human(g), ha="right", va="center", fontsize=8.2, color=col, fontweight="semibold")
            ax.text(ref * 1.22, y, human(ref), ha="left", va="center", fontsize=8.2, color=MUTED)
            k = ref / g
            ax.text(1.075 if col == BLUE else 1.16, base, f"{k:.1f}×" if k < 10 else f"{k:.0f}×",
                    transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=11.5, fontweight="semibold", color=col)
        ax.text(-0.02, base + 0.12, r["task"], transform=ax.get_yaxis_transform(), ha="right", fontsize=11.5,
                fontweight="semibold")
        ax.text(-0.02, base - 0.2, f'{r["detail"]} · vs {r["reference"]}', transform=ax.get_yaxis_transform(),
                ha="right", fontsize=9, color=MUTED)
    ax.set_ylim(-0.45, n - 0.55)
    ax.set_yticks([])
    lo, hi = min(allv) / 6, max(allv) * 6
    ax.set_xlim(lo, hi)
    ticks = [t for t in (0.01, 0.1, 1, 10, 100) if lo <= t <= hi]
    ax.set_xticks(ticks, [{0.01: "10 ms", 0.1: "0.1 s", 1: "1 s", 10: "10 s", 100: "100 s"}[t] for t in ticks])
    ax.minorticks_off()
    ax.grid(axis="x", color=GRID, lw=1)
    ax.set_axisbelow(True)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel("time for the whole batch, log scale (shorter is better)", fontsize=10)
    fig.text(0.5, 1 - 0.32 / H, "One core and all cores", fontsize=15, fontweight="bold", va="top", ha="center")
    T = ax.get_yaxis_transform()
    ax.text(1.1175, n - 0.45, "times faster", transform=T, ha="center", va="bottom", fontsize=10.5,
            fontweight="semibold", clip_on=False)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", ms=9, color=c) for c in (BLUE, CORAL, GREY)]
    lg = fig.legend(h, ["GCLab, 1 core", "GCLab, 4 cores", "Reference program, same cores"], loc="upper center",
                    bbox_to_anchor=(0.5, 1 - 0.8 / H), ncol=3, frameon=False, fontsize=10.5, handletextpad=0.3,
                    columnspacing=1.4, borderaxespad=0, borderpad=0)
    for t in lg.get_texts()[:2]:
        t.set_fontweight("semibold")
    lg.get_texts()[2].set_color(MUTED)
    fig.savefig(OUT / "bench-cores.png", facecolor="white")
    plt.close(fig)

def round_corners(path, radius=40):
    """Rounds the corners of a finished figure, as the README's other images are rounded."""
    from PIL import Image, ImageDraw
    im = Image.open(path).convert("RGBA")
    k = 4
    mask = Image.new("L", (im.width * k, im.height * k), 0)
    ImageDraw.Draw(mask).rounded_rectangle((0, 0, mask.width - 1, mask.height - 1), radius * k, fill=255)
    im.putalpha(mask.resize(im.size, Image.LANCZOS))
    im.save(path)

if __name__ == "__main__":
    speed(); accuracy(); agreement(); cores()
    for name in ("bench-speed.png", "bench-accuracy.png", "bench-agreement.png", "bench-cores.png"):
        round_corners(OUT / name)
