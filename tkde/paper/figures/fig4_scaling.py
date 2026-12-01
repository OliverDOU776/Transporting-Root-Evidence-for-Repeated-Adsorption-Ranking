"""Figure 4 (one column, 3.5 in wide, <= 2.4 in tall):
How the index and the two exact plans scale with the number of materials N.
(a) Index build time (s) vs materials N (log-log), NIST-derived solid, cDFT-derived dashed,
    with event counts annotated at N = 10^6.
(b) Median query time per window (ms) vs materials N (log-log): window operator per k (1, 10, 50)
    vs index-free per-window plan per k (1, 10, 50) in grey using the same k encoding.
Writes figures/fig4_scaling.pdf and figures/fig4_scaling.png.
"""
import json
import math
import re
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, NullLocator

ROOT = Path(__file__).resolve().parents[1]
FONT_DIR = ROOT / "refs" / "fonts"
SUM_PATH = ROOT / "figdata" / "results_summary.json"
RESULTS2_PATH = ROOT / "generated" / "results2.tex"
OUT_STEM = ROOT / "figures" / "fig4_scaling"


def setup_fonts():
    ttf_files = sorted(FONT_DIR.glob("*.TTF")) + sorted(FONT_DIR.glob("*.ttf"))
    assert len(ttf_files) >= 4
    for fp in ttf_files:
        font_manager.fontManager.addfont(str(fp))
    mpl.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "Calibri",
        "font.sans-serif": ["Calibri"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Calibri",
        "mathtext.it": "Calibri:italic",
        "mathtext.bf": "Calibri:bold",
        "mathtext.sf": "Calibri",
        "mathtext.tt": "Calibri",
        "mathtext.cal": "Calibri:italic",
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.3,
        "ytick.major.size": 2.3,
        "xtick.direction": "out",
        "ytick.direction": "out",
    })


def load_and_verify():
    rsum = json.loads(SUM_PATH.read_text())
    sn = rsum["scaling_Nist"]
    sc = rsum["scaling_Cdft"]

    assert len(sn["N"]) == 8 and sn["N"][0] == sn["real"]["N"] == 352 and sn["N"][-1] == 1000000
    assert 30.0 <= float(sn["build"][-1]) <= 45.0
    assert sn["events"][-1] == 15268
    assert sn["witness_fail"] == 0

    assert len(sc["N"]) == 8 and sc["N"][0] == 1000 and sc["N"][-1] == 1000000
    assert sc["events"][-1] == 18165
    assert sc["witness_fail"] == 0

    for src in (sn, sc):
        for n_val in src["N"]:
            key = str(n_val)
            assert (key in src["op_us_med"] and key in src["op_us_med_session"]
                    and key in src["sweep_ms_med_k"])
            for k_str in ("1", "10", "50"):
                assert k_str in src["op_us_med"][key]
                assert k_str in src["op_us_med_session"][key]
                assert k_str in src["sweep_ms_med_k"][key]

    # Parse \ScRepayWinMin and \ScRepayWinMax from generated/results2.tex and assert break-even match at N = 1,000,000
    tex2 = RESULTS2_PATH.read_text()
    m_min = re.search(r"^\\newcommand\{\\ScRepayWinMin\}\{(\d+)\}\s*$", tex2, re.MULTILINE)
    m_max = re.search(r"^\\newcommand\{\\ScRepayWinMax\}\{(\d+)\}\s*$", tex2, re.MULTILINE)
    assert m_min is not None and m_max is not None, "Could not parse \\ScRepayWinMin/Max from generated/results2.tex"
    repay_min_macro, repay_max_macro = int(m_min.group(1)), int(m_max.group(1))

    repays = []
    for src in (sn, sc):
        b_sec = float(src["build"][-1])
        for k_str in ("1", "10", "50"):
            plan_s = float(src["sweep_ms_med_k"]["1000000"][k_str]) / 1000.0
            op_s = float(src["op_us_med_session"]["1000000"][k_str]) / 1e6
            assert plan_s > op_s
            repay = int(math.ceil(b_sec / (plan_s - op_s)))
            repays.append(repay)
    assert min(repays) == repay_min_macro and max(repays) == repay_max_macro, (
        f"Break-even range {(min(repays), max(repays))} != paper macros {(repay_min_macro, repay_max_macro)}; repays={repays}"
    )
    print(f"[fig4_scaling] break-even windows at N=10^6: repays={repays}, "
          f"min={min(repays)} (\\ScRepayWinMin={repay_min_macro}), max={max(repays)} (\\ScRepayWinMax={repay_max_macro})")
    return sn, sc


def _seg_hits_rect(p0, p1, x0, y0, x1, y1):
    if max(p0[0], p1[0]) < x0 or min(p0[0], p1[0]) > x1:
        return False
    if max(p0[1], p1[1]) < y0 or min(p0[1], p1[1]) > y1:
        return False
    ts = np.linspace(0.0, 1.0, 41)
    xs = p0[0] + ts * (p1[0] - p0[0])
    ys = p0[1] + ts * (p1[1] - p0[1])
    return bool(np.any((xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)))


def verify_render(fig, pdf_path, ax_a, ax_b):
    import pymupdf
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w_px, h_px = fig.canvas.get_width_height()
    px_to_pt = 72.0 / fig.dpi

    texts = []
    for t in fig.findobj(mpl.text.Text):
        s = t.get_text().strip()
        if not t.get_visible() or not s:
            continue
        assert "median over" not in s.lower(), f"Forbidden pooled label still present: {s}"
        fs = t.get_fontsize()
        if "_" in s or "^" in s:
            assert fs * 0.70 >= 5.5 - 1e-6, f"Subscript/superscript in '{s}' too small: base={fs}pt"
        else:
            assert fs >= 7.0 - 1e-6, f"Main text '{s}' smaller than 7pt: {fs} pt"
        bb = t.get_window_extent(renderer)
        if bb.width <= 0 or bb.height <= 0:
            continue
        assert bb.x0 >= 1.0 and bb.y0 >= 1.0 and bb.x1 <= w_px - 1.0 and bb.y1 <= h_px - 1.0, (
            f"Text '{s}' out of canvas: {(bb.x0, bb.y0, bb.x1, bb.y1)} vs {(w_px, h_px)}"
        )
        texts.append((t, s, bb, fs))

    pad_px = 0.8 / px_to_pt
    overlaps = []
    for i in range(len(texts)):
        _, s1, b1, _ = texts[i]
        for j in range(i + 1, len(texts)):
            _, s2, b2, _ = texts[j]
            if (b1.x0 + pad_px < b2.x1 - pad_px and b1.x1 - pad_px > b2.x0 + pad_px and
                    b1.y0 + pad_px < b2.y1 - pad_px and b1.y1 - pad_px > b2.y0 + pad_px):
                overlaps.append((s1, s2))
    assert not overlaps, f"Text overlaps detected: {overlaps}"

    axa_bb = ax_a.get_window_extent(renderer)
    ylab_b_bb = ax_b.yaxis.label.get_window_extent(renderer)
    assert ylab_b_bb.x0 - axa_bb.x1 >= 5.0 / px_to_pt, (
        f"Panel (b) y-label too close to panel (a): {(ylab_b_bb.x0 - axa_bb.x1) * px_to_pt:.2f}pt"
    )

    # Verify every plotted data point lies inside its axis limits with visible headroom,
    # and no rendered label box intersects any plotted segment or marker.
    lbl_pad_px = 1.0 / px_to_pt
    mk_pad_px = 1.6 / px_to_pt
    for ax in (ax_a, ax_b):
        xl0, xl1 = ax.get_xlim()
        yl0, yl1 = ax.get_ylim()
        ax_bb = ax.get_window_extent(renderer)
        in_texts = [(s, bb) for t, s, bb, _ in texts if t.axes is ax and t in ax.texts]
        data_segs = []
        for ln in ax.lines:
            xd = np.asarray(ln.get_xdata(), float)
            yd = np.asarray(ln.get_ydata(), float)
            pts = ax.transData.transform(np.column_stack([xd, yd]))
            if ln.get_gid() != "leader" and len(xd) >= 2:
                assert np.all((xd >= xl0) & (xd <= xl1) & (yd >= yl0) & (yd <= yl1)), "Data point clipped by axis limits"
                if ax is ax_b:
                    assert np.all((pts[:, 1] >= ax_bb.y0 + 3.0 / px_to_pt) &
                                  (pts[:, 1] <= ax_bb.y1 - 3.0 / px_to_pt)), "Insufficient vertical headroom in panel (b)"
                for px, py in pts:
                    for s, bb in in_texts:
                        if (bb.x0 - mk_pad_px <= px <= bb.x1 + mk_pad_px and
                                bb.y0 - mk_pad_px <= py <= bb.y1 + mk_pad_px):
                            raise AssertionError(f"Label '{s}' touches plotted marker at {(px, py)}")
            if len(pts) >= 2 and ln.get_linestyle() not in ("None", "none", ""):
                for k in range(len(pts) - 1):
                    for _, s, bb, _ in texts:
                        if _seg_hits_rect(pts[k], pts[k + 1], bb.x0, bb.y0, bb.x1, bb.y1):
                            raise AssertionError(f"Plotted segment intersects label '{s}'")
                    if ln.get_gid() != "leader":
                        for s, bb in in_texts:
                            if _seg_hits_rect(pts[k], pts[k + 1],
                                              bb.x0 - lbl_pad_px, bb.y0 - lbl_pad_px,
                                              bb.x1 + lbl_pad_px, bb.y1 + lbl_pad_px):
                                raise AssertionError(f"Plotted data segment too close to annotation '{s}'")
                        data_segs.append((pts[k], pts[k + 1]))
        # Also verify leader lines do not cross any plotted data segment
        for ln in ax.lines:
            if ln.get_gid() == "leader":
                lpts = ax.transData.transform(np.column_stack([ln.get_xdata(), ln.get_ydata()]))
                for k in range(len(lpts) - 1):
                    a0, a1 = lpts[k], lpts[k + 1]
                    for b0, b1 in data_segs:
                        da = a1 - a0
                        db = b1 - b0
                        denom = da[0] * db[1] - da[1] * db[0]
                        if abs(denom) > 1e-9:
                            t_a = ((b0[0] - a0[0]) * db[1] - (b0[1] - a0[1]) * db[0]) / denom
                            t_b = ((b0[0] - a0[0]) * da[1] - (b0[1] - a0[1]) * da[0]) / denom
                            if 0.0 <= t_a <= 1.0 and 0.0 <= t_b <= 1.0:
                                raise AssertionError("Leader segment crosses a plotted data curve")

    raw_pdf = pdf_path.read_bytes()
    fonts = sorted(set(m.decode("latin1") for m in re.findall(rb"/BaseFont\s*/([^\s/\[\]()<>]+)", raw_pdf)))
    for f in fonts:
        assert "Calibri" in f, f"Unexpected fallback font in PDF: {f}"

    doc = pymupdf.open(str(pdf_path))
    sizes = [sp["size"] for b in doc[0].get_text("dict")["blocks"] if "lines" in b
             for l in b["lines"] for sp in l["spans"] if sp["text"].strip()]
    min_pdf_pt = min(sizes)
    doc.close()
    assert min_pdf_pt >= 5.5 - 0.05, f"PDF span smaller than 5.5pt: {min_pdf_pt:.2f}pt"
    print(f"[{pdf_path.name}] texts={len(texts)} min_base={min(x[3] for x in texts):.2f}pt min_pdf={min_pdf_pt:.2f}pt fonts={fonts}")


def main():
    setup_fonts()
    sn, sc = load_and_verify()

    col_nist = "#26547C"
    col_cdft = "#36828A"

    # Shared k encoding across BOTH plans: marker shape (o, s, ^) + 3 lightness steps (light -> mid -> dark)
    k_markers = {"1": "o", "10": "s", "50": "^"}
    op_colors = {"1": "#548CB8", "10": "#285E8E", "50": "#143656"}
    sw_colors = {"1": "#94A0AD", "10": "#687583", "50": "#3D4652"}
    leg_greys = {"1": "#7E8B99", "10": "#525E6B", "50": "#252D38"}

    fig = plt.figure(figsize=(3.5, 2.36))

    # ---------------- Compact borderless top legend row ----------------
    ax_leg = fig.add_axes([0.04, 0.878, 0.94, 0.112])
    ax_leg.set_xlim(0.0, 1.0)
    ax_leg.set_ylim(0.0, 1.0)
    ax_leg.axis("off")

    # Row 1: source line styles
    ax_leg.plot([0.06, 0.135], [0.76, 0.76], color="#2B3038", lw=1.15, ls="-")
    ax_leg.text(0.150, 0.76, "NIST-derived", fontsize=7.0, color="#1F242B", ha="left", va="center")
    ax_leg.plot([0.48, 0.555], [0.76, 0.76], color="#2B3038", lw=1.15, ls=(0, (3.0, 1.8)))
    ax_leg.text(0.570, 0.76, "cDFT-derived", fontsize=7.0, color="#1F242B", ha="left", va="center")

    # Row 2: shared k encoding (applies identically to blue window operator & grey per-window plan)
    leg_k = [("1", 0.08, "$k = 1$"), ("10", 0.39, "$k = 10$"), ("50", 0.71, "$k = 50$")]
    for k_str, x0, lbl in leg_k:
        c = leg_greys[k_str]
        mk = k_markers[k_str]
        ax_leg.plot([x0, x0 + 0.068], [0.24, 0.24], color=c, lw=1.05)
        ax_leg.plot([x0 + 0.034], [0.24], marker=mk, ms=2.9, color=c)
        ax_leg.text(x0 + 0.083, 0.24, lbl, fontsize=7.0, color="#1F242B", fontweight="bold", ha="left", va="center")

    # ---------------- Panel (a): Index build (s) vs materials N ----------------
    ax_a = fig.add_axes([0.132, 0.188, 0.340, 0.618])
    ax_a.set_xscale("log")
    ax_a.set_yscale("log")
    ax_a.set_xlim(260.0, 1.45e6)
    ax_a.set_ylim(0.14, 130.0)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_color("#2B3038")
    ax_a.spines["bottom"].set_color("#2B3038")

    ax_a.xaxis.set_major_locator(FixedLocator([1e3, 1e4, 1e5, 1e6]))
    ax_a.xaxis.set_minor_locator(NullLocator())
    ax_a.set_xticklabels(["$10^3$", "$10^4$", "$10^5$", "$10^6$"], fontsize=8.0)
    ax_a.yaxis.set_major_locator(FixedLocator([0.2, 1.0, 5.0, 20.0, 60.0]))
    ax_a.yaxis.set_minor_locator(NullLocator())
    ax_a.set_yticklabels(["0.2", "1", "5", "20", "60"], fontsize=7.0)
    ax_a.tick_params(axis="both", colors="#2B3038", pad=1.6, length=2.2)
    ax_a.set_xlabel("materials $N$", fontsize=7.6, color="#1F242B", labelpad=2.0)
    ax_a.set_ylabel("index build (s)", fontsize=7.5, color="#1F242B", labelpad=1.8)
    fig.text(0.132, 0.818, "(a)", fontsize=7.5, fontweight="bold", color="#1F242B", ha="left", va="bottom")

    ax_a.grid(True, which="major", axis="y", color="#EEF2F6", lw=0.45, zorder=0)

    n_nist = np.asarray(sn["N"], float)
    b_nist = np.asarray(sn["build"], float)
    n_cdft = np.asarray(sc["N"], float)
    b_cdft = np.asarray(sc["build"], float)

    ax_a.plot(n_nist, b_nist, color=col_nist, lw=1.15, ls="-", marker="D", ms=2.2, zorder=3.5)
    ax_a.plot(n_cdft, b_cdft, color=col_cdft, lw=1.15, ls=(0, (3.0, 1.8)), marker="D", ms=2.2, zorder=3.6)

    ev_cdft = int(sc["events"][-1])
    ev_nist = int(sn["events"][-1])
    ax_a.plot([1e6 * 0.92, 4.2e5], [b_cdft[-1] * 1.12, 66.0], color=col_cdft, lw=0.50, gid="leader")
    ax_a.text(3.8e5, 68.0, f"{ev_cdft:,}\nevents", fontsize=7.0, color=col_cdft, fontweight="bold",
              ha="right", va="center", linespacing=0.90)

    ax_a.plot([1e6 * 0.96, 8.2e5], [b_nist[-1] * 0.82, 4.6], color=col_nist, lw=0.50, gid="leader")
    ax_a.text(9.8e5, 4.0, f"{ev_nist:,}\nevents", fontsize=7.0, color=col_nist, fontweight="bold",
              ha="right", va="top", linespacing=0.90)

    # ---------------- Panel (b): Query time per window (ms) vs materials N ----------------
    ax_b = fig.add_axes([0.638, 0.188, 0.342, 0.618])
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(260.0, 1.45e6)
    ax_b.set_ylim(0.020, 75000.0)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.spines["left"].set_color("#2B3038")
    ax_b.spines["bottom"].set_color("#2B3038")

    ax_b.xaxis.set_major_locator(FixedLocator([1e3, 1e4, 1e5, 1e6]))
    ax_b.xaxis.set_minor_locator(NullLocator())
    ax_b.set_xticklabels(["$10^3$", "$10^4$", "$10^5$", "$10^6$"], fontsize=8.0)
    ax_b.yaxis.set_major_locator(FixedLocator([0.1, 1.0, 10.0, 100.0, 1e3, 1e4]))
    ax_b.yaxis.set_minor_locator(NullLocator())
    ax_b.set_yticklabels(["0.1", "1", "10", "100", "$10^3$", "$10^4$"], fontsize=8.0)
    ax_b.tick_params(axis="both", colors="#2B3038", pad=1.6, length=2.2)
    ax_b.set_xlabel("materials $N$", fontsize=7.6, color="#1F242B", labelpad=2.0)
    ax_b.set_ylabel("time per window (ms)", fontsize=7.5, color="#1F242B", labelpad=1.8)
    fig.text(0.638, 0.818, "(b)", fontsize=7.5, fontweight="bold", color="#1F242B", ha="left", va="bottom")

    ax_b.grid(True, which="major", axis="y", color="#EEF2F6", lw=0.45, zorder=0)

    # Index-free per-window plan per k in grey (same k encoding: o, s, ^ + lightness)
    for k_str in ("1", "10", "50"):
        cg = sw_colors[k_str]
        mk = k_markers[k_str]
        sw_nist = np.array([float(sn["sweep_ms_med_k"][str(int(n))][k_str]) for n in n_nist])
        sw_cdft = np.array([float(sc["sweep_ms_med_k"][str(int(n))][k_str]) for n in n_cdft])
        ax_b.plot(n_nist, sw_nist, color=cg, lw=0.95, ls="-", marker=mk, ms=2.3, zorder=3.1)
        ax_b.plot(n_cdft, sw_cdft, color=cg, lw=0.95, ls=(0, (3.0, 1.8)), marker=mk, ms=2.3, zorder=3.2)

    # Window operator per k in blue (same k encoding: o, s, ^ + lightness)
    for k_str in ("1", "10", "50"):
        cb = op_colors[k_str]
        mk = k_markers[k_str]
        op_nist = np.array([float(sn["op_us_med"][str(int(n))][k_str]) / 1000.0 for n in n_nist])
        op_cdft = np.array([float(sc["op_us_med"][str(int(n))][k_str]) / 1000.0 for n in n_cdft])
        ax_b.plot(n_nist, op_nist, color=cb, lw=1.05, ls="-", marker=mk, ms=2.4, zorder=4.0)
        ax_b.plot(n_cdft, op_cdft, color=cb, lw=1.05, ls=(0, (3.0, 1.8)), marker=mk, ms=2.4, zorder=4.1)

    # Direct family labels in open regions (no "median over k")
    ax_b.plot([1.3e4, 5.2e4], [18000.0, 1450.0], color="#525E6B", lw=0.50, gid="leader")
    ax_b.text(320.0, 62000.0, "per-window plan", fontsize=7.1,
              fontweight="bold", color="#3D4652", ha="left", va="top")

    ax_b.plot([8.2e5, 9.5e5], [63.0, 39.0], color="#143656", lw=0.50, gid="leader")
    ax_b.text(1.30e6, 72.0, "window\noperator", fontsize=7.1,
              fontweight="bold", color="#143656", ha="right", va="bottom", linespacing=0.90)

    pdf_path = OUT_STEM.with_suffix(".pdf")
    png_path = OUT_STEM.with_suffix(".png")
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=300)
    verify_render(fig, pdf_path, ax_a, ax_b)
    plt.close(fig)


if __name__ == "__main__":
    main()
