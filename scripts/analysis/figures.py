"""The figures of the paper, drawn from the result files only (every panel states its source in the docstring of its
function).
  fig_variance         Figure 3   variance of the first-pass estimate against the bits read    <- variance/*.json
  fig_theory_constants Figure 4   variance factor and calibration of the sketch codes          <- codes/*.txt
  fig_ladder           Figure 5   ablation on the 1M datasets                                  <- 1m/ladder
  fig_qps_recall_10m_{rq,ho}[_mt16]  Figure 6 and its counterparts (held-out passages, 16 threads)  <- 10m/{rq,ho}
  fig_ladder10m        Figure 7   ablation on MSMARCO-10M                                      <- 10m/rq/ladder
  fig_qps_recall       Figure 8   the other datasets at budget B4                              <- 1m/*/final, e8q/*/final
  fig_sketch_gain      Figure 9   gain of the tail sketch against nprobe                       <- 1m/*/final, 10m/rq/ladder
  fig_simval           Exp-4      the simulator against the counters of the engine             <- 1m/simval/validate.txt
usage: [RESULTS=logs] [ONLY="fig_variance fig_ladder"] [EXT="png pdf"] python3 scripts/analysis/figures.py [out_dir=docs/figures]

Style: Linux Libertine (the font of the ACM template) where it is installed, else STIX, thin lines, small markers (filled
for ERA, hollow for the baselines), framed axes with inward ticks and a light dotted grid.  The palette was checked for
color-vision deficiency; every series also has its own line style and marker."""
import glob, json, math, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from curves import ROOT, frontier, qps_at, rows as read_rows  # noqa: E402
import numpy as np  # noqa: E402
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker as mticker  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "docs", "figures")
EXT = os.environ.get("EXT", "png").split()
os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- style
FONT_DIRS = [os.path.expanduser(d) for d in ("~/Library/TinyTeX/texmf-dist/fonts/opentype/public/libertine",
                                             "/usr/share/texmf/fonts/opentype/public/libertine",
                                             "/usr/share/texlive/texmf-dist/fonts/opentype/public/libertine",
                                             "/usr/share/fonts/opentype/linux-libertine")]
FAMILY = "STIXGeneral"     # comes with matplotlib, about as narrow as Libertine
for d in FONT_DIRS:
    files = [os.path.join(d, f) for f in ("LinLibertine_R.otf", "LinLibertine_RB.otf", "LinLibertine_RI.otf", "LinLibertine_RBI.otf")]
    if all(os.path.exists(f) for f in files):
        for f in files:
            font_manager.fontManager.addfont(f)
        FAMILY = "Linux Libertine O"
INK, INK2, FRAME, GRID = "#1a1a1a", "#4d4d4d", "#333333", "#d9d9d9"
COL1, COL2 = 3.33, 7.0     # ACM sigconf column and text width (inches)
plt.rcParams.update({
    "font.family": FAMILY, "font.size": 7.5, "axes.titlesize": 7.5, "axes.labelsize": 7.5, "legend.fontsize": 7,
    "xtick.labelsize": 6.8, "ytick.labelsize": 6.8, "mathtext.fontset": "custom", "mathtext.rm": FAMILY,
    "mathtext.it": f"{FAMILY}:italic", "mathtext.bf": f"{FAMILY}:bold",
    "mathtext.cal": f"{FAMILY}:italic",
    "axes.linewidth": 0.6, "axes.edgecolor": FRAME, "axes.labelcolor": INK, "axes.titleweight": "normal",
    "axes.titlepad": 3.0, "axes.labelpad": 2.0, "text.color": INK,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 2.4, "ytick.major.size": 2.4, "xtick.minor.size": 1.3, "ytick.minor.size": 1.3,
    "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4,
    "xtick.color": INK2, "ytick.color": INK2, "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
    "grid.color": GRID, "grid.linewidth": 0.4, "grid.linestyle": (0, (1.5, 1.5)),
    "lines.linewidth": 0.8, "lines.markersize": 2.4, "lines.markeredgewidth": 0.6,
    "legend.frameon": False, "legend.handlelength": 2.6, "legend.columnspacing": 1.4, "legend.handletextpad": 0.5,
    "legend.borderaxespad": 0.2, "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
    "pdf.fonttype": 42, "ps.fonttype": 42})

# palette
RED, NAVY, SKY, SAND, OLIVE, SLATE, BROWN, GRAY = ("#B8312F", "#1F4E79", "#6BAED6", "#C9B37E", "#8A8A3A", "#5B7A99",
                                                    "#8C564B", "#8C8C8C")
# methods: (key, families, label, color, line style, marker)
METHODS = [("ours", ["ours"], "ERA", RED, "-", "o"),
           ("saq", ["saq"], "SAQ", NAVY, (0, (4, 1.6)), "s"),
           ("lib", ["lib"], "RaBitQ-Library", SKY, (0, (4, 1.2, 1, 1.2)), "^"),
           ("caq", ["caq"], "CAQ", SAND, (0, (1.2, 1.2)), "D"),
           ("pqfs", ["pqfs", "opqfs"], "PQ FastScan (±OPQ)", OLIVE, (0, (6, 1.6)), "v"),
           ("lvq", ["lvq"], "LVQ", SLATE, (0, (3, 1, 1, 1, 1, 1)), "x")]
# the figure of the other datasets also shows E8Q, and PQ FastScan without and with OPQ as two methods
METHODS_1M = METHODS[:4] + [("e8q", ["e8q"], "E8Q", "#222222", (0, (1, 1)), "P"),
                            ("pqfs", ["pqfs"], "PQ-FS", OLIVE, (0, (6, 1.6)), "v"),
                            ("opqfs", ["opqfs"], "OPQ-FS", GRAY, (0, (2.4, 1.2)), "<")] + METHODS[5:]
DS = [("gist1m", "GIST"), ("openai1536", "OpenAI-1536"), ("deep256", "DEEP-256"), ("deep10m", "DEEP-96"),
      ("msmarco1m", "MSMARCO-1M")]
DSTYLE = {"gist1m": (NAVY, "-", "o"), "openai1536": (BROWN, (0, (4, 1.6)), "s"), "deep256": (OLIVE, (0, (4, 1.2, 1, 1.2)), "^"),
          "deep10m": (SAND, (0, (1.2, 1.2)), "D"), "msmarco1m": (SKY, (0, (6, 1.6)), "v")}
SKETCH_DS = ["gist1m", "openai1536", "deep256", "msmarco1m"]     # DEEP-96 has one segment: no sketch
SHORT = {"gist1m": "GIST", "openai1536": "OpenAI-1536", "deep256": "DEEP-256", "deep10m": "DEEP-96", "msmarco1m": "MSMARCO-1M"}
written = []


def frame(ax, grid="both"):
    """framed axes, inward ticks, light dotted grid"""
    for s in ax.spines.values():
        s.set_linewidth(0.6)
        s.set_color(FRAME)
    if grid:
        ax.grid(True, axis=grid, which="major")
    ax.set_axisbelow(True)


LW, LW_OURS, MS, MS_OURS, MEW = 0.6, 0.7, 1.9, 1.7, 0.45   # line widths and marker sizes (pt)


def series(ax, xs, ys, col, ls, mk, ours=False, every=1, label=None, z=None):
    """thin line, small marker: filled for ours (slightly smaller, since a filled marker looks larger), hollow otherwise"""
    ax.plot(xs, ys, color=col, linestyle=ls, linewidth=LW_OURS if ours else LW, marker=mk, markevery=every,
            markersize=MS_OURS if ours else MS, markerfacecolor=col if ours else "white", markeredgecolor=col,
            markeredgewidth=MEW, label=label, zorder=z if z is not None else (6 if ours else 4))


def handle(col, ls, mk, label, ours=False):
    return Line2D([], [], color=col, linestyle=ls, linewidth=LW_OURS if ours else LW, marker=mk,
                  markersize=(MS_OURS if ours else MS) + 0.6, markerfacecolor=col if ours else "white", markeredgecolor=col,
                  markeredgewidth=MEW, label=label)


def top_legend(fig, handles, ncol, y=1.0, handlelength=2.8, **kw):
    fig.legend(handles=handles, loc="lower center", ncol=ncol, bbox_to_anchor=(0.5, y), handlelength=handlelength, **kw)


def legend_above(fig, handles, ncol, gap_pt=2.0, x=0.5, **kw):
    """legend in one block right above the axes and their titles, gap_pt points away, without frame padding (the
    figure is saved with a tight bounding box, so the space above it disappears)"""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    top = max(ax.get_tightbbox(r).y1 for ax in fig.axes)
    y = (top + gap_pt * fig.dpi / 72) / fig.bbox.height
    kw.setdefault("handlelength", 2.8)
    return fig.legend(handles=handles, loc="lower center", ncol=ncol, bbox_to_anchor=(x, y), borderaxespad=0,
                      borderpad=0, **kw)


def vfrac(h, ref, bottom, top, legend=None):
    """vertical layout fractions that were tuned at figure height ref (inches), for height h: the margins below the axes,
    above them and under the legend keep their size in inches (the axes take the change)"""
    s = ref / h
    return bottom * s, 1 - (1 - top) * s, (None if legend is None else 1 - (1 - legend) * s)


def save(fig, name, note):
    for ext in EXT:
        fig.savefig(os.path.join(OUT, f"{name}.{ext}"), dpi=300 if ext == "png" else None, bbox_inches="tight", pad_inches=0.015)
    plt.close(fig)
    written.append((name, note))


def qps_label(v, _pos=None):
    """100, 200, 500, 1k, 2k, 5k, 10k ..."""
    if v >= 1000:
        t = v / 1000
        return f"{t:.0f}k" if abs(t - round(t)) < 1e-6 else f"{t:g}k"
    return f"{v:.0f}"


def log_axis(ax, axis="y", nice=False):
    """log axis; nice=True: labeled ticks at 1, 2, 5 x 10^n (readable when a panel spans less than a decade)"""
    a = getattr(ax, f"{axis}axis")
    if nice:
        a.set_major_locator(mticker.LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        a.set_major_formatter(mticker.FuncFormatter(qps_label))
        a.set_minor_locator(mticker.LogLocator(base=10, subs=(3.0, 4.0, 6.0, 7.0, 8.0, 9.0)))
    else:
        a.set_major_locator(mticker.LogLocator(base=10))
        a.set_minor_locator(mticker.LogLocator(base=10, subs=np.arange(2, 10)))
    a.set_minor_formatter(mticker.NullFormatter())


def pow2_axis(ax, axis, ticks):
    getattr(ax, f"set_{axis}scale")("log", base=2)
    getattr(ax, f"set_{axis}ticks")(ticks)
    getattr(ax, f"set_{axis}ticklabels")([str(t) for t in ticks])
    getattr(ax, f"{axis}axis").set_minor_locator(mticker.NullLocator())


# ---------------------------------------------------------------- reading
def family(tag):
    for prefix, fam in (("ours_", "ours"), ("saq_b", "saq"), ("caq_b", "caq"), ("lib_", "lib"), ("lvq_", "lvq"), ("pqfs_b", "pqfs"),
                        ("opqfs_b", "opqfs"), ("e8q_b", "e8q")):
        if tag.startswith(prefix):
            return fam
    return None


# ---------------------------------------------------------------- QPS against recall, MSMARCO-10M
RECALL_LO = 0.85
RECALL_TICKS, RECALL_LABELS = [0.85, 0.9, 0.95, 1.0], ["", "0.9", "0.95", "1.0"]   # left edge unlabeled: panels sit close
R10M, R1M = os.path.join(ROOT, "10m"), os.path.join(ROOT, "1m")
QS10M = {"rq": ("msmarco10m_rq", "TREC-DL queries"), "ho": ("msmarco10m", "held-out passages")}
SAQ_LAYOUT_MSMARCO = {2: 300, 3: 444, 4: 572, 5: 708}   # SAQ's bytes per vector (scripts/data/saq_layout.py)
FIG_H2 = 1.60       # height (inches) of the two-row figures over the text width
YLAB2 = 6.3


def fig_10m(qs, mt):
    """QPS against recall on MSMARCO-10M (scripts/run/report.sh), one panel per budget B2-B5 and k: ERA, SAQ (its selected
    m), CAQ and RaBitQ-Library at B bits, each with one configuration; the title gives SAQ's bytes per vector"""
    ds, qname = QS10M[qs]
    budget, bs = SAQ_LAYOUT_MSMARCO, sorted(SAQ_LAYOUT_MSMARCO)

    def bdir(b, k):
        """a budget redone in final_edge (SAQ's m grid extended) is read from there, all of its arms"""
        sub = "final_edge" if os.path.exists(os.path.join(R10M, qs, "final_edge", f"{ds}_k100", f"ours_b{b}.csv")) else "final"
        return os.path.join(R10M, qs, sub, f"{ds}{'_mt16' if mt else ''}_k{k}")
    if not all(os.path.exists(os.path.join(bdir(b, k), f"ours_b{b}.csv")) for k in (10, 100) for b in bs):
        return
    fig, axes = plt.subplots(2, len(bs), figsize=(COL2, FIG_H2), squeeze=False, sharey="row")
    for r, k in enumerate((10, 100)):
        for c, b in enumerate(bs):
            ax = axes[r][c]
            tags = {"ours": f"ours_b{b}", "saq": f"saq_b{b}", "caq": f"caq_b{b}", "lib": f"lib_{b}bit"}
            for key, _, label, col, ls, mk in reversed(METHODS):
                p = os.path.join(bdir(b, k), f"{tags.get(key, '-')}.csv")
                if key not in tags or not os.path.exists(p):
                    continue
                fr = [q for q in frontier(read_rows(p)) if q[0] >= RECALL_LO]
                if fr:
                    series(ax, [q[0] for q in fr], [q[1] for q in fr], col, ls, mk, ours=(key == "ours"))
            ax.set_yscale("log")
            log_axis(ax, nice=True)
            ax.set_xlim(RECALL_LO, 1.0)
            ax.set_xticks(RECALL_TICKS)
            ax.set_xticklabels(RECALL_LABELS if r == 1 else [])
            frame(ax)
            ax.tick_params(axis="y", labelsize=6.3, pad=1.2)
            ax.tick_params(axis="x", labelsize=6.3, pad=1.5)
            if r == 0:
                ax.set_title(f"B{b}  (≤ {budget[b]:.0f} bytes)", fontsize=6.9, pad=2.6)
            if r == 1:
                ax.set_xlabel("Recall", labelpad=1.0)
            if c == 0:
                ax.set_ylabel(f"QPS, $k$ = {k}", labelpad=1.5, fontsize=YLAB2)
            else:
                ax.tick_params(labelleft=False)
    bo, to, ly = vfrac(FIG_H2, 1.92, 0.147, 0.843, 0.895)
    fig.subplots_adjust(left=0.06, right=0.997, bottom=bo, top=to, wspace=0.05, hspace=0.13)
    top_legend(fig, [handle(col, ls, mk, label, key == "ours") for key, _, label, col, ls, mk in METHODS[:4]], 4, y=ly)
    save(fig, f"fig_qps_recall_10m_{qs}{'_mt16' if mt else ''}",
         f"MSMARCO-10M, {qname}, {'16 query threads' if mt else 'one query thread'}: QPS against recall per memory budget "
         "B2-B5 (bytes per vector of SAQ; every method at or below it), k = 10 (top) "
         "and 100 (bottom); ours, SAQ and their parameters selected on the tuning rows, RaBitQ-Library at B bits, CAQ "
         "from SAQ's code")


# ---------------------------------------------------------------- QPS against recall, the other datasets
def arms_1m(ds, k, dpad, layout):
    """arms of 1m/<ds>/final/<ds>_k<k> with their memory (codes, factors, id): SAQ's and CAQ's from their index layout, the
    others as their programs report.  E8Q was timed with ERA in processes of its own (e8q/<ds>/final)"""
    arms = {}
    for p in (sorted(glob.glob(os.path.join(R1M, ds, "final", f"{ds}_k{k}", "*.csv"))) +
              glob.glob(os.path.join(ROOT, "e8q", ds, "final", f"{ds}_k{k}", "e8q_b1.csv"))):
        tag = os.path.basename(p)[:-4]
        fam = family(tag)
        rows = read_rows(p)
        if not rows or fam is None:
            continue
        by = float(rows[0]["bytes_per_vector"])
        m = re.match(r"(saq|caq)_b(\d+)$", tag)
        if m and m.group(1) == "saq":
            by = layout.get(int(m.group(2)))
        elif m:
            by = 20 + dpad * int(m.group(2)) // 8
        if by is not None:
            arms[tag] = (rows, by, fam)
    return arms


def widest_within(arms, fams, bud, b):
    """rows of the one configuration of a method at budget B: ERA and SAQ the configuration selected for B, every other
    method its widest configuration within the budget"""
    fit = {t: (rs, by) for t, (rs, by, fam) in arms.items() if fam in fams and by <= bud}
    if fams[0] in ("ours", "saq"):
        return list(fit[f"{fams[0]}_b{b}"][0]) if f"{fams[0]}_b{b}" in fit else []
    top = max((by for _, by in fit.values()), default=None)
    return [x for rs, by in fit.values() if by == top for x in rs]


def fig_1m(b=4):
    """QPS against recall on the five other datasets at budget B (scripts/run/report.sh)"""
    from summary_1m import SETS
    sets = {ds: (dpad, layout) for ds, _n, dpad, layout in SETS}
    fig, axes = plt.subplots(2, 5, figsize=(COL2, FIG_H2), squeeze=False, sharex=True)
    for r, k in enumerate((10, 100)):
        for c, (ds, name) in enumerate(DS):
            ax = axes[r][c]
            dpad, layout = sets[ds]
            bud = layout[b]
            arms = arms_1m(ds, k, dpad, layout)
            for key, fams, label, col, ls, mk in reversed(METHODS_1M):     # ours drawn last, on top
                rows = widest_within(arms, fams, bud, b)
                fr = [p for p in frontier(rows) if p[0] >= RECALL_LO] if rows else []
                if fr:
                    series(ax, [p[0] for p in fr], [p[1] for p in fr], col, ls, mk, ours=(key == "ours"))
            ax.set_yscale("log")
            log_axis(ax, nice=True)
            ax.set_xlim(RECALL_LO, 1.0)
            ax.set_xticks(RECALL_TICKS)
            ax.set_xticklabels(RECALL_LABELS)
            frame(ax)
            ax.tick_params(axis="y", labelsize=6.3, pad=1.2)
            ax.tick_params(axis="x", labelsize=6.3, pad=1.5)
            if r == 0:
                ax.set_title(f"{name}  (≤ {bud:.0f} bytes)", fontsize=6.9, pad=2.6)
            if r == 1:
                ax.set_xlabel("Recall", labelpad=1.0)
            if c == 0:
                ax.set_ylabel(f"QPS, $k$ = {k}", labelpad=1.5, fontsize=YLAB2)
    bo, to, ly = vfrac(FIG_H2, 1.92, 0.147, 0.843, 0.895)
    fig.subplots_adjust(left=0.06, right=0.997, bottom=bo, top=to, wspace=0.18, hspace=0.06)
    top_legend(fig, [handle(col, ls, mk, label, key == "ours") for key, _, label, col, ls, mk in METHODS_1M], len(METHODS_1M), y=ly,
               handlelength=2.6, columnspacing=1.15, handletextpad=0.4)
    save(fig, "fig_qps_recall", f"one query thread: QPS against recall, k = 10 (top) and 100 (bottom), memory budget B{b} = "
         "bytes per vector of SAQ's layout (codes + factors + id); each method is drawn with one configuration, its "
         "widest within the budget (strict); ERA and SAQ with the parameters selected on the tuning rows")


# ---------------------------------------------------------------- the sketch codes
def fig_theory_constants():
    """Sketch codes on real data (scripts/model/verify_sketch_codes.py): (a) measured against predicted variance factor;
    (b) how often a bound with z = 1.9 is exceeded"""
    pts = []
    for ds, f in (("gist1m", "gist1m_b4.txt"), ("openai1536", "openai1536_b4.txt"), ("deep256", "deep256_b4.txt")):
        for l in open(os.path.join(ROOT, "codes", f)):
            m = re.match(r"\s*(\d+)\s+(sign|cp|simplex)\s+\d+\s+([\d.]+)\s*/\s*([\d.]+)\s*\(([\d.]+)\)\s+([\d.]+)\s+([\d.]+)%", l)
            if m:
                pts.append((ds, m.group(2), int(m.group(1)), float(m.group(3)), float(m.group(4)), float(m.group(6)), float(m.group(7))))
    kinds = [("sign", "sign", NAVY, "s", False), ("cp", "cross-polytope", SKY, "^", False), ("simplex", "simplex", RED, "o", True)]
    fig, axes = plt.subplots(1, 2, figsize=(COL1, 1.7), gridspec_kw={"width_ratios": [1.3, 1]})
    ax = axes[0]
    lim = (1.35, 24.0)
    ax.plot(lim, lim, color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
    for kind, lab, col, mk, ours in kinds:
        sel = [p for p in pts if p[1] == kind]
        ax.plot([p[4] for p in sel], [p[3] for p in sel], linestyle="none", marker=mk, markersize=2.6, color=col,
                markerfacecolor=col if ours else "white", markeredgewidth=0.55, label=lab, zorder=4)
    ax.set_xscale("log")
    ax.set_yscale("log")
    for a in ("x", "y"):
        getattr(ax, f"{a}axis").set_major_locator(mticker.FixedLocator([3, 5, 10, 20]))
        getattr(ax, f"{a}axis").set_major_formatter(mticker.FixedFormatter(["3", "5", "10", "20"]))
        getattr(ax, f"{a}axis").set_minor_locator(mticker.NullLocator())
    ax.set_xlim(*lim)
    ax.set_ylim(*lim)
    ax.set_xlabel(r"Predicted $\tan^2\varphi$")
    ax.set_ylabel(r"Measured mean $\tan^2\varphi$")
    frame(ax)
    ax.set_title("(a) Variance factor", fontsize=7.3)
    ax.legend(loc="upper left", handlelength=1.0, handletextpad=0.3, labelspacing=0.25, fontsize=6.3)
    ax = axes[1]
    ax.axhline(2.87, color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
    for i, (kind, lab, col, mk, ours) in enumerate(kinds):
        sel = [p for p in pts if p[1] == kind]
        jit = np.linspace(-0.17, 0.17, len(sel))
        ax.plot(i + jit, [p[6] for p in sel], linestyle="none", marker=mk, markersize=2.4, color=col,
                markerfacecolor=col if ours else "white", markeredgewidth=0.55, zorder=4)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["sign", "cross-\npolytope", "simplex"], fontsize=6.3)
    ax.tick_params(axis="x", which="both", top=False, length=0)
    ax.set_xlim(-0.5, 2.5)
    ax.set_ylim(2.4, 3.4)
    ax.set_ylabel(r"Bound exceeded (%), $z = 1.9$")
    ax.text(-0.42, 3.36, "dashed: nominal 2.87%", fontsize=5.8, color=INK2, va="top", ha="left")
    frame(ax, grid="y")
    ax.set_title("(b) Calibration", fontsize=7.3)
    fig.tight_layout(w_pad=0.8)
    save(fig, "fig_theory_constants", "real data (GIST, OpenAI, DEEP-256; 100 queries x 4 clusters each): (a) measured variance "
         "factor of the three sketch codes against the predicted one; (b) how often the bound with z = 1.9 is exceeded")


# ---------------------------------------------------------------- ablation
LAD_H = 1.62          # height (inches) of the 2 x 2 ablation figures
LBASE = "a0_saq"      # the base variant: uniform one-bit first pass in the engine of ERA (not SAQ itself)
LSTEPS = [("a1_pool", "+Pooled"), ("a2_lead", "+Planes"), ("a3_sketch", "+Sketch"), ("a4_code", "+Simplex"), ("a5_fp16", "+FP16")]
LPLAN = {"gist1m": 4, "openai1536": 3, "deep256": 5, "msmarco1m": 4}     # the budget shown per dataset


def fig_ladder(rec=0.95):
    """Cumulative ablation inside the engine of ERA (scripts/run/ablation.sh): the uniform one-bit first pass is the base
    (QPS 1); each step adds one component: pooled bound, lead planes, tail sketch with sign bits, simplex code, fp16 factors"""
    fig, axes = plt.subplots(2, 2, figsize=(COL1, LAD_H), sharex=True, sharey=True)
    axl = list(axes.ravel())
    width = 0.38
    ladder = os.path.join(R1M, "ladder")
    for c, ds in enumerate(SKETCH_DS):
        ax = axl[c]
        ax.axhline(1.0, color=FRAME, linewidth=0.6, zorder=2)
        b = LPLAN[ds]
        finals = []
        for j, (k, col) in enumerate(((10, NAVY), (100, SKY))):
            d = os.path.join(ladder, f"{ds}_k{k}")
            vals = {}
            for key in [LBASE] + [key for key, _ in LSTEPS]:
                pth = os.path.join(d, f"lad_b{b}_{key}.csv")
                if os.path.exists(pth):
                    vals[key] = qps_at(frontier(read_rows(pth)), rec)
            base = vals.get(LBASE)
            for i, (key, _) in enumerate(LSTEPS):
                v = vals.get(key)
                x = i + (j - 0.5) * width
                if key not in vals:     # step not used by the selected configuration
                    if j == 0:
                        ax.text(i, 1.03, "n/a", ha="center", va="bottom", fontsize=5.4, color=INK2, style="italic")
                    continue
                if base and v:
                    ax.bar(x, v / base - 1.0, bottom=1.0, width=width * 0.9, color=col, edgecolor=INK2, linewidth=0.3, zorder=3)
            if vals.get("a5_fp16") and base:
                finals.append(vals["a5_fp16"] / base)
        if finals:
            ax.text(len(LSTEPS) - 0.5, max(max(finals), 1.10) + 0.025, " / ".join(f"{f:.2f}×" for f in finals),
                    ha="right", va="bottom", fontsize=5.6, color=INK)
        ax.set_xticks(range(len(LSTEPS)))
        ax.set_xticklabels([lab for _, lab in LSTEPS], fontsize=6.1, rotation=28, ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", which="both", top=False, length=0, pad=1.5)
        ax.set_xlim(-0.6, len(LSTEPS) - 0.4)
        frame(ax, grid="y")
        ax.text(0.045, 0.93, f"{dict(DS)[ds]} (B{b})", transform=ax.transAxes, ha="left", va="top", fontsize=6.6, color=INK)
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=NAVY, edgecolor=INK2, linewidth=0.3, label="$k$ = 10"),
               plt.Rectangle((0, 0), 1, 1, facecolor=SKY, edgecolor=INK2, linewidth=0.3, label="$k$ = 100")]
    axl[0].set_ylim(0.93, 1.62)
    axl[0].set_yticks([1.0, 1.2, 1.4, 1.6])
    fig.supylabel("Normalized QPS", x=0.012, y=0.52, fontsize=plt.rcParams["axes.labelsize"])
    bo, to, ly = vfrac(LAD_H, 1.92, 0.145, 0.91, 0.925)
    fig.subplots_adjust(left=0.115, right=0.995, bottom=bo, top=to, wspace=0.05, hspace=0.09)
    legend_above(fig, handles, 2, x=0.555, handlelength=1.4)
    save(fig, "fig_ladder", f"cumulative ablation at recall {rec}, one query thread, same process: QPS relative to the uniform "
         "one-bit first pass in our engine; one component added per step (pooled bound, bit planes on the lead, tail sketch "
         "with sign bits, simplex code, fp16 factors = the full method); the number on the last bars (k = 10 / 100) is the "
         "total gain; n/a = step not used by the selected configuration")


L10STEPS = [("a1_pool", "+Pooled"), ("a3_sketch", "+Sketch"), ("a4_code", "+Simplex"), ("a5_fp16", "+FP16")]


def ladder10_vals(b, k, rec):
    d = os.path.join(R10M, "rq", "ladder", f"msmarco10m_rq_k{k}")
    vals = {}
    for key in [LBASE] + [key for key, _ in L10STEPS]:
        pth = os.path.join(d, f"lad_b{b}_{key}.csv")
        if os.path.exists(pth):
            vals[key] = qps_at(frontier(read_rows(pth)), rec)
    return vals


def fig_ladder10m(rec=0.9):
    """Cumulative ablation on MSMARCO-10M (TREC queries), same encoding as fig_ladder: one panel per memory budget, the
    uniform one-bit first pass in our engine is the base (QPS 1), one component added per step, bars for k = 10 and
    k = 100.  Recall 0.9 is the highest of the reported levels that every budget reaches (B2 stops at 0.92)."""
    fig, axes = plt.subplots(2, 2, figsize=(COL1, LAD_H), sharex=True, sharey=True)
    width = 0.38
    for ax, b in zip(axes.ravel(), (2, 3, 4, 5)):
        ax.axhline(1.0, color=FRAME, linewidth=0.6, zorder=2)
        finals = []
        for j, (k, col) in enumerate(((10, NAVY), (100, SKY))):
            vals = ladder10_vals(b, k, rec)
            base = vals.get(LBASE)
            for i, (key, _) in enumerate(L10STEPS):
                v = vals.get(key)
                if base and v:
                    ax.bar(i + (j - 0.5) * width, v / base - 1.0, bottom=1.0, width=width * 0.9, color=col, edgecolor=INK2,
                           linewidth=0.3, zorder=3)
            if vals.get("a5_fp16") and base:
                finals.append(vals["a5_fp16"] / base)
        if finals:
            ax.text(len(L10STEPS) - 0.5, max(finals) + 0.025, " / ".join(f"{f:.2f}×" for f in finals), ha="right",
                    va="bottom", fontsize=5.6, color=INK)
        ax.text(0.045, 0.93, f"B{b}", transform=ax.transAxes, ha="left", va="top", fontsize=6.6, color=INK)
        ax.set_xticks(range(len(L10STEPS)))
        ax.set_xticklabels([lab for _, lab in L10STEPS], fontsize=6.1, rotation=28, ha="right", rotation_mode="anchor")
        ax.tick_params(axis="x", which="both", top=False, length=0, pad=1.5)
        ax.set_xlim(-0.6, len(L10STEPS) - 0.4)
        frame(ax, grid="y")
    axes[0, 0].set_ylim(0.93, 1.78)
    axes[0, 0].set_yticks([1.0, 1.2, 1.4, 1.6])
    fig.supylabel("Normalized QPS", x=0.012, y=0.52, fontsize=plt.rcParams["axes.labelsize"])
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=NAVY, edgecolor=INK2, linewidth=0.3, label="$k$ = 10"),
               plt.Rectangle((0, 0), 1, 1, facecolor=SKY, edgecolor=INK2, linewidth=0.3, label="$k$ = 100")]
    bo, to, ly = vfrac(LAD_H, 1.92, 0.145, 0.91, 0.925)
    fig.subplots_adjust(left=0.115, right=0.995, bottom=bo, top=to, wspace=0.05, hspace=0.09)
    legend_above(fig, handles, 2, x=0.555, handlelength=1.4)
    save(fig, "fig_ladder10m", f"cumulative ablation on MSMARCO-10M (TREC queries) at recall {rec}, one query thread, same "
         "process: QPS relative to the uniform one-bit first pass in our engine; one component added per step; the "
         "number above the last bars is the total for k = 10 / k = 100")


# ---------------------------------------------------------------- measured variance
VAR_H = 1.54
# panels: (file tag, plan, title, the selected stage 0 as a label of the "era" design)
VAR_PANELS = [("gist", "64x9-192x6-320x4-256x2-128x0", "GIST (B4)", "L3 simplex 96"),
              ("msmarco10m", "192x8-384x5-256x2-192x0", "MSMARCO-10M (B4)", "L1 simplex 64")]


def var_points(tag, plan):
    """measured points of one plan, averaged over the rotation seeds: {design: [(bits, mse, model, label)]}, info"""
    j = json.load(open(os.path.join(ROOT, "variance", f"{tag}.json")))
    runs = [r for r in j["runs"] if r["plan"] == plan]
    acc = {}
    for r in runs:
        for p in r["points"]:
            acc.setdefault((p["design"], p["label"]), []).append(p)
    out = {}
    for (design, label), ps in acc.items():
        out.setdefault(design, []).append((ps[0]["bits"], float(np.mean([p["mse"] for p in ps])), ps[0]["model"], label))
    for v in out.values():
        v.sort()
    return out, runs[0], j


def var_equal_bits(pts):
    """first point of the optimal allocation (by bits) whose measured variance is at or below the uniform one-bit pass"""
    uni = next(p for p in pts["uniform"] if p[3] == "sign 1")
    hit = next((p for p in pts["optimal"] if p[1] <= uni[1]), None)
    return uni, hit


def fig_variance():
    """Variance of the first-pass estimate against the bits read, measured on real (query, vector) pairs
    (scripts/model/measure_variance.py) and predicted by the model: one rotation of all coded dimensions, the same rate in
    every segment, and the allocation of the theorem.  Normalized by the uniform one-bit first pass."""
    fig, axes = plt.subplots(1, len(VAR_PANELS), figsize=(COL1, VAR_H), sharey=True)
    styles = [("global", "Single rotation", GRAY, (0, (4, 1.2, 1, 1.2)), "^"), ("uniform", "Uniform", NAVY, (0, (4, 1.6)), "s"),
              ("optimal", "Optimal", RED, "-", "o")]
    for ax, (tag, plan, title, stage0) in zip(axes, VAR_PANELS):
        pts, info, _ = var_points(tag, plan)
        uni, hit = var_equal_bits(pts)
        dc = info["DC"]
        for design, _lab, col, ls, mk in styles:
            p = [x for x in pts[design] if dc / 8 * 0.99 <= x[0] <= 2.05 * dc]   # below D_C / 8 short prefixes are floored at 8 bits
            xs = np.array([x[0] for x in p], dtype=float)
            ax.plot(xs, [x[2] / uni[2] for x in p], color=col, linestyle=ls, linewidth=LW_OURS if design == "optimal" else LW,
                    drawstyle="steps-post" if design == "optimal" else "default", zorder=5 if design == "optimal" else 3)
            keep, last = [], 0
            for x in p:     # markers: steps of at least 25% in the bits
                if x[0] >= 1.25 * last:
                    keep.append(x)
                    last = x[0]
            ax.plot([x[0] for x in keep], [x[1] / uni[1] for x in keep], linestyle="none", marker=mk,
                    markersize=MS_OURS if design == "optimal" else MS, markerfacecolor=col if design == "optimal" else "white",
                    markeredgecolor=col, markeredgewidth=MEW, zorder=6 if design == "optimal" else 4)
        if stage0:     # stage 0 of ERA: planes of the leading segment + the simplex sketch of the tail
            sp = next(x for x in pts["era"] if x[3] == stage0)
            ax.plot([sp[0]], [sp[1] / uni[1]], linestyle="none", marker="*", markersize=5.2, markerfacecolor=RED,
                    markeredgecolor=INK, markeredgewidth=0.35, zorder=9)
        if hit is not None:
            ax.annotate("", xy=(hit[0], 1.0), xytext=(dc, 1.0), arrowprops=dict(arrowstyle="->", color=INK, linewidth=0.5,
                                                                                shrinkA=1.5, shrinkB=1.5), zorder=7)
            ax.text(0.045, 0.05, f"Same variance:\n{dc} → {hit[0]} bits\n({dc / hit[0]:.1f}× fewer)", transform=ax.transAxes,
                    ha="left", va="bottom", fontsize=6.0, color=INK, linespacing=1.15, zorder=8)
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ticks = [t for t in (32, 64, 128, 256, 512, 1024, 2048, 4096) if dc / 8 * 0.9 <= t <= 2.2 * dc]
        ax.set_xticks(ticks)
        ax.set_xticklabels([str(t) for t in ticks])
        ax.xaxis.set_minor_locator(mticker.NullLocator())
        ax.set_xlim(dc / 8 * 0.82, 2.35 * dc)
        log_axis(ax, "y")
        frame(ax)
        ax.set_title(title, fontsize=7.0, pad=2.0)
        ax.set_xlabel("Bits read per vector")
    axes[0].set_ylabel("Relative variance", labelpad=1.5)
    handles = [handle(col, ls, mk, lab, ours=(d == "optimal")) for d, lab, col, ls, mk in styles]
    handles.append(Line2D([], [], linestyle="none", marker="*", markersize=5.6, markerfacecolor=RED, markeredgecolor=INK,
                          markeredgewidth=0.35, label="ERA stage 0"))
    bo, to, ly = vfrac(VAR_H, 1.66, 0.215, 0.74, 0.83)
    fig.subplots_adjust(left=0.115, right=0.995, bottom=bo, top=to, wspace=0.05)
    legend_above(fig, handles, len(handles), x=0.55, handlelength=1.8, columnspacing=0.7, handletextpad=0.35)
    save(fig, "fig_variance", "variance of the first-pass estimate against the bits read, relative to the uniform one-bit "
         "first pass: markers measured on real (query, vector) pairs (mean of two rotation seeds), lines the model; "
         "the arrow marks the first optimal allocation at or below the uniform variance")


# ---------------------------------------------------------------- the simulator
SIM_H = 1.45


def simval_points():
    """(dataset, k, nprobe, engine stage fractions, model stage fractions, engine refined, model refined) per line of
    1m/simval/validate.txt (scripts/model/compare_counters.py: blocks entering stage 1.. as a fraction of the
    scanned blocks, and the vectors refined per query, for the four ablation configurations, 1M vectors)"""
    pts = []
    for l in open(os.path.join(R1M, "simval", "validate.txt")):
        m = re.match(r"(\S+) \S+\s+k=\s*(\d+) np=\s*(\d+): engine ([\d. ]+?) ref\s+([\d.]+) \| sim ([\d. ]+?) ref\s+([\d.]+) \|", l)
        if m:
            pts.append((m.group(1), int(m.group(2)), int(m.group(3)), [float(x) for x in m.group(4).split()],
                        [float(x) for x in m.group(6).split()], float(m.group(5)), float(m.group(7))))
    return pts


def fig_simval():
    pts = simval_points()
    fig, axes = plt.subplots(1, 2, figsize=(COL1, SIM_H))
    for ax, which in zip(axes, ("frac", "ref")):
        for ds in SKETCH_DS:
            col, _ls, mk = DSTYLE[ds]
            sel = [p for p in pts if p[0] == ds]
            if which == "frac":
                xs = [e for p in sel for e in p[3]]
                ys = [m for p in sel for m in p[4]]
            else:
                xs = [p[5] for p in sel]
                ys = [p[6] for p in sel]
            ax.plot(xs, ys, linestyle="none", marker=mk, markersize=2.6, color=col, markerfacecolor="white",
                    markeredgewidth=0.6, zorder=4, label=SHORT[ds])
        if which == "frac":
            lim = (0.0, 1.0)
            ax.set_xlim(*lim)
            ax.set_ylim(*lim)
            ax.set_xticks([0, 0.5, 1.0])
            ax.set_yticks([0, 0.5, 1.0])
            ax.set_xlabel("Engine")
            ax.set_ylabel("Model", labelpad=1.0)
            ax.set_title("(a) Blocks passing a stage", fontsize=7.0, pad=2.0)
        else:
            lim = (30, 3000)
            ax.set_xscale("log")
            ax.set_yscale("log")
            for a in ("x", "y"):
                getattr(ax, f"{a}axis").set_major_locator(mticker.FixedLocator([100, 1000]))
                getattr(ax, f"{a}axis").set_major_formatter(mticker.FuncFormatter(qps_label))
            ax.set_xlim(*lim)
            ax.set_ylim(*lim)
            ax.set_xlabel("Engine")
            ax.set_title("(b) Refined vectors per query", fontsize=7.0, pad=2.0, loc="right")
        ax.plot(lim, lim, color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=1)
        frame(ax)
    handles = [Line2D([], [], linestyle="none", marker=DSTYLE[ds][2], markersize=2.8, color=DSTYLE[ds][0],
                      markerfacecolor="white", markeredgewidth=0.6, label=SHORT[ds]) for ds in SKETCH_DS]
    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.215, top=0.75, wspace=0.3)
    legend_above(fig, handles, 4, handlelength=1.0, handletextpad=0.4, columnspacing=1.4)
    save(fig, "fig_simval", "the model (a simulator with its own rotations and the margins of the error law) against "
         "the counters of the engine: fraction of scanned blocks that pass each stage, and refined vectors per query; the "
         "four ablation configurations with 1M vectors, k in {10, 100}, nprobe in {16, 64, 256}; dashed: equality")


# ---------------------------------------------------------------- gain of the sketch
GAIN_H = 1.45
GAIN_1M = {ds: [b for b in (2, 3, 4, 5) if os.path.exists(os.path.join(R1M, ds, "final", f"{ds}_k10", f"ablsk_b{b}.csv"))]
           for ds in ("gist1m", "openai1536", "deep256", "msmarco1m")}      # the selected configurations that have a sketch


def by_nprobe(rows):
    return {int(r["nprobe"]): (float(r["qps"]), float(r["recall"])) for r in rows}


def gain_curve(num_rows, den_rows):
    a, b = by_nprobe(num_rows), by_nprobe(den_rows)
    return {n: a[n][0] / b[n][0] for n in a if n in b}


def fig_sketch_gain():
    """QPS of the configuration with the tail sketch over the same configuration without it, at equal nprobe, measured
    in one process: on the datasets with 1M vectors ours_b<B> / ablsk_b<B> of the report runs (1m/<ds>/final), on
    MSMARCO-10M a4_code / a1_pool of the ablation runs (10m/rq/ladder: pooled margin with and without the
    simplex sketch, fp32 factors).  Median over the budgets, band = min to max."""
    series_def = []
    for ds, bs in ((ds, bs) for ds, bs in GAIN_1M.items() if bs):
        series_def.append((ds, SHORT[ds], DSTYLE[ds],
                           lambda k, ds=ds, bs=bs: [gain_curve(read_rows(os.path.join(R1M, ds, "final", f"{ds}_k{k}", f"ours_b{b}.csv")),
                                                               read_rows(os.path.join(R1M, ds, "final", f"{ds}_k{k}", f"ablsk_b{b}.csv")))
                                                    for b in bs]))
    lad = os.path.join(R10M, "rq", "ladder")
    series_def.append(("msmarco10m", "MSMARCO-10M", (SLATE, (0, (3, 1, 1, 1)), "D"),
                       lambda k: [gain_curve(read_rows(os.path.join(lad, f"msmarco10m_rq_k{k}", f"lad_b{b}_a4_code.csv")),
                                             read_rows(os.path.join(lad, f"msmarco10m_rq_k{k}", f"lad_b{b}_a1_pool.csv")))
                                  for b in (2, 3, 4, 5)]))
    fig, axes = plt.subplots(1, 2, figsize=(COL1, GAIN_H), sharey=True)
    for ax, k in zip(axes, (10, 100)):
        ax.axhline(1.0, color=INK2, linewidth=0.6, linestyle=(0, (3, 2)), zorder=2)
        for key, lab, (col, ls, mk), get in series_def:
            per = get(k)
            ns = sorted(set.intersection(*[set(p) for p in per]))
            ns = [n for n in ns if n >= 4]
            med = [float(np.median([p[n] for p in per])) for n in ns]
            if len(per) > 1:
                ax.fill_between(ns, [min(p[n] for p in per) for n in ns], [max(p[n] for p in per) for n in ns],
                                color=col, alpha=0.13, linewidth=0, zorder=1)
            series(ax, ns, med, col, ls, mk, every=2)
        pow2_axis(ax, "x", [4, 16, 64, 256, 1024])
        frame(ax)
        ax.set_ylim(0.9, 1.75)
        ax.set_title(f"({'ab'[k == 100]}) $k$ = {k}", fontsize=7.0, pad=2.0)
        ax.set_xlabel(r"$n_{\mathrm{probe}}$")
    axes[0].set_ylabel("QPS with / without sketch", labelpad=1.0)
    fig.subplots_adjust(left=0.115, right=0.99, bottom=0.2, top=0.74, wspace=0.06)
    legend_above(fig, [handle(*st, lab) for key, lab, st, _ in series_def], len(series_def), x=0.55, handlelength=2.0,
                 columnspacing=0.9, handletextpad=0.4)
    save(fig, "fig_sketch_gain", "QPS with the tail sketch over the same configuration without it at equal nprobe (one process): "
         "1M datasets ours / ablsk of the report runs, MSMARCO-10M a4 / a1 of the ablation runs; median over the budgets, "
         "band = min to max")


FIGURES = {"fig_variance": fig_variance, "fig_theory_constants": fig_theory_constants, "fig_ladder": fig_ladder,
           "fig_qps_recall_10m_rq": lambda: fig_10m("rq", False), "fig_ladder10m": fig_ladder10m, "fig_qps_recall": fig_1m,
           "fig_sketch_gain": fig_sketch_gain, "fig_simval": fig_simval, "fig_qps_recall_10m_rq_mt16": lambda: fig_10m("rq", True),
           "fig_qps_recall_10m_ho": lambda: fig_10m("ho", False), "fig_qps_recall_10m_ho_mt16": lambda: fig_10m("ho", True)}

if __name__ == "__main__":
    for name in os.environ.get("ONLY", "").split() or FIGURES:
        FIGURES[name]()
    for name, note in written:
        print(f"{name}: {note}")
