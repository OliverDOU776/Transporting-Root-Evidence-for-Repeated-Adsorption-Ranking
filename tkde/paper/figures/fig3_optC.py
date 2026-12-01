"""Figure 3 Option C: Linked panels (index along z linked by dashed callout curves to (P, y) window).
Writes figures/fig3_optC.pdf and figures/fig3_optC.png.
"""
import json
import re
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Polygon, Rectangle, ConnectionPatch

ROOT = Path(__file__).resolve().parents[1]
FONT_DIR = ROOT / "refs" / "fonts"
DATA_PATH = ROOT / "figdata" / "fig3_example.json"
OUT_STEM = ROOT / "figures" / "fig3_optC"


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
        "xtick.major.size": 2.4,
        "ytick.major.size": 2.4,
        "hatch.linewidth": 0.45,
    })


def load_and_verify():
    data = json.loads(DATA_PATH.read_text())
    assert [Fraction(e) for e in data["events"]] == [Fraction(1, 2), Fraction(1), Fraction(2)]
    assert len(data["pieces"]) == 4
    assert [p["label"] for p in data["pieces"]] == ["[1]", "[2]", "[1]", "underfill []"]
    assert [round(p["area"], 4) for p in data["pieces"]] == [0.0286, 0.2151, 0.4545, 0.1857]
    assert data["k"] == 1
    assert data["R1"] == [1, 2]
    assert data["answers"] == ["[1]", "[2]", "underfill []"]
    assert abs(sum(p["area"] for p in data["pieces"]) - sum(f["area"] for f in data["faces"])) < 1e-12
    return data


def feed_poly_to_Py(poly):
    pts = np.asarray(poly, float)
    out = []
    n = len(pts)
    for i in range(n):
        p0, p1 = pts[i], pts[(i + 1) % n]
        ts = np.linspace(0.0, 1.0, 60, endpoint=False)
        seg = p0[None, :] + ts[:, None] * (p1 - p0)[None, :]
        P_val = seg[:, 0] + seg[:, 1]
        y_val = seg[:, 0] / P_val
        out.append(np.column_stack([P_val, y_val]))
    return np.vstack(out)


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
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    w_px, h_px = fig.canvas.get_width_height()
    px_to_pt = 72.0 / fig.dpi

    texts = []
    for t in fig.findobj(mpl.text.Text):
        s = t.get_text().strip()
        if not t.get_visible() or not s:
            continue
        fs = t.get_fontsize()
        if "_" in s or "^" in s:
            assert fs * 0.70 >= 5.5 - 1e-6, f"Subscript in '{s}' too small: base={fs}pt"
        else:
            assert fs >= 6.5 - 1e-6, f"Text '{s}' too small: {fs} pt"
        bb = t.get_window_extent(renderer)
        if bb.width <= 0 or bb.height <= 0:
            continue
        assert bb.x0 >= 1.0 and bb.y0 >= 1.0 and bb.x1 <= w_px - 1.0 and bb.y1 <= h_px - 1.0, (
            f"Text '{s}' out of canvas: {(bb.x0, bb.y0, bb.x1, bb.y1)} vs {(w_px, h_px)}"
        )
        texts.append((t, s, bb, fs))

    axa_bb = ax_a.get_window_extent(renderer)
    for t in ax_a.texts:
        s = t.get_text().strip()
        if s == "$z$":
            continue
        bb = t.get_window_extent(renderer)
        assert (bb.x0 >= axa_bb.x0 + 1.0 and bb.x1 <= axa_bb.x1 - 1.0 and
                bb.y0 >= axa_bb.y0 + 1.0 and bb.y1 <= axa_bb.y1 - 1.0), (
            f"Label '{s}' sits on/outside ax_a plot area: {bb} vs {axa_bb}"
        )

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

    for ax in fig.axes:
        for ln in ax.lines:
            xd = np.atleast_1d(ln.get_xdata())
            yd = np.atleast_1d(ln.get_ydata())
            if len(xd) == 1 and ln.get_marker() not in (None, "None", "", " "):
                px, py = ax.transData.transform((float(xd[0]), float(yd[0])))
                r_px = 0.45 * ln.get_markersize() / px_to_pt
                for _, s, bb, _ in texts:
                    if bb.x0 < px + r_px and bb.x1 > px - r_px and bb.y0 < py + r_px and bb.y1 > py - r_px:
                        raise AssertionError(f"Text '{s}' overlaps marker at {(xd[0], yd[0])}")

    buf_px = 0.8 / px_to_pt
    for patch in fig.findobj(ConnectionPatch):
        verts = patch.get_transform().transform(patch.get_path().interpolated(50).vertices)
        for k in range(len(verts) - 1):
            for _, s, bb, _ in texts:
                if _seg_hits_rect(verts[k], verts[k + 1], bb.x0 - buf_px, bb.y0 - buf_px, bb.x1 + buf_px, bb.y1 + buf_px):
                    raise AssertionError(f"Callout curve passes through text '{s}'")

    raw_pdf = pdf_path.read_bytes()
    fonts = sorted(set(m.decode("latin1") for m in re.findall(rb"/BaseFont\s*/([^\s/\[\]()<>]+)", raw_pdf)))
    for f in fonts:
        assert "Calibri" in f, f"Unexpected fallback font in PDF: {f}"

    # Verify >= 6 pt separation between "caps -> support" and panel (b) y-axis label "y"
    ylab_bb = ax_b.yaxis.label.get_window_extent(renderer)
    for _, s, bb, _ in texts:
        if "caps" in s and "support" in s:
            gap_pt = (ylab_bb.x0 - bb.x1) * px_to_pt
            assert gap_pt >= 6.0, f"Gap between '{s}' and y-label is only {gap_pt:.2f}pt (< 6pt)"

    min_pdf_pt = None
    try:
        import pymupdf
        doc = pymupdf.open(str(pdf_path))
        sizes = [sp["size"] for b in doc[0].get_text("dict")["blocks"] if "lines" in b
                 for l in b["lines"] for sp in l["spans"] if sp["text"].strip()]
        min_pdf_pt = min(sizes) if sizes else None
        doc.close()
        if min_pdf_pt is not None:
            assert min_pdf_pt >= 5.5 - 0.05, f"PDF span smaller than 5.5pt: {min_pdf_pt:.2f}pt"
    except ImportError:
        pass
    print(f"[{pdf_path.name}] texts={len(texts)} min_base={min(x[3] for x in texts):.2f}pt min_pdf={min_pdf_pt} fonts={fonts}")


def main():
    setup_fonts()
    data = load_and_verify()

    col_1 = "#2B5C8F"
    fill_1 = "#D6E6F4"
    col_2 = "#BD7232"
    fill_2 = "#F6E2CC"
    col_strip = "#B83A4B"
    fill_under = "#EBEEF2"
    col_hatch = "#9AA3AE"
    col_q = "#252A32"

    fig = plt.figure(figsize=(7.16, 2.06))

    # ---------------- Left: (a) Index along z ----------------
    ax_a = fig.add_axes([0.058, 0.310, 0.315, 0.530])
    ax_sl = fig.add_axes([0.058, 0.070, 0.315, 0.120])

    fig.text(0.018, 0.955, "(a) Index along $z$  ($k = 1$, $R_1$ = {1, 2})", fontsize=8.0,
             fontweight="bold", color="#1F242B", ha="left", va="top")

    ax_a.set_xlim(0.0, 2.26)
    ax_a.set_ylim(0.0, 4.95)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_color("#2B3038")
    ax_a.spines["bottom"].set_color("#2B3038")
    ax_a.set_xticks([0, 0.5, 1, 2])
    ax_a.set_xticklabels(["0", "1/2", "1", "2"], fontsize=7.0)
    ax_a.set_yticks([0, 1, 2, 4])
    ax_a.set_yticklabels(["0", "1", "2", "4"], fontsize=7.0)
    ax_a.tick_params(axis="both", colors="#2B3038", pad=1.8)
    ax_a.set_ylabel("$v_j(z)$", fontsize=8.2, color="#1F242B", labelpad=2.0)
    ax_a.text(2.20, -0.40, "$z$", fontsize=8.2, color="#1F242B", ha="left", va="top")

    ax_a.plot([0.5, 0.5], [0, 1.0], color=col_strip, lw=0.65, ls="--", zorder=2)
    ax_a.plot([1.0, 1.0], [0, 4.0], color=col_2, lw=0.60, ls=":", zorder=2)
    ax_a.plot([2.0, 2.0], [0, 4.0], color=col_1, lw=0.60, ls=":", zorder=2)

    z1 = np.linspace(0.0, float(data["rows"]["1"]["U"]), 200)
    z2 = np.linspace(0.0, float(data["rows"]["2"]["U"]), 200)
    ax_a.plot(z1, 2.0 * z1, color=col_1, lw=1.25, zorder=3)
    ax_a.plot(z2, 4.0 * z2 ** 2, color=col_2, lw=1.25, zorder=3.2)

    ax_a.plot(2.0, 4.0, marker="o", ms=4.2, color=col_1, zorder=6)
    ax_a.plot(1.0, 4.0, marker="o", ms=4.2, color=col_2, zorder=6)
    ax_a.plot(0.5, 1.0, marker="o", ms=4.2, mfc="white", mec=col_strip, mew=1.1, zorder=6)

    ax_a.text(1.36, 2.38, "$v_1 = 2z$", fontsize=8.0, color=col_1, ha="left", va="top")
    ax_a.text(0.66, 2.52, "$v_2 = 4z^2$", fontsize=8.0, color=col_2, ha="right", va="bottom")
    ax_a.text(0.91, 4.08, "$U_2 = 1$", fontsize=8.0, color=col_2, ha="right", va="center")
    ax_a.text(1.88, 4.18, "$U_1 = 2$", fontsize=8.0, color=col_1, ha="right", va="center")
    ax_a.text(0.44, 1.18, "$B_1 = 1/2$", fontsize=8.0, color=col_strip, ha="right", va="bottom")

    ax_sl.set_xlim(0.0, 2.26)
    ax_sl.set_ylim(0.0, 1.0)
    ax_sl.axis("off")
    slab_bounds = [(0.0, 0.5, fill_1, col_1), (0.5, 1.0, fill_2, col_2), (1.0, 2.0, fill_1, col_1)]
    for idx, sl in enumerate(data["slabs"]):
        x0, x1, fc, ec = slab_bounds[idx]
        ax_sl.add_patch(Rectangle((x0, 0.16), x1 - x0, 0.66, facecolor=fc, edgecolor="#64748B", lw=0.55))
        ord_txt = ", ".join(str(x) for x in sl["order"])
        ax_sl.text(0.5 * (x0 + x1), 0.49, ord_txt, fontsize=7.2, fontweight="bold",
                   color=ec, ha="center", va="center")
    ax_sl.text(-0.04, 0.49, "slab list:", fontsize=7.0, color="#334155", ha="right", va="center")

    # ---------------- Right: (b) Window Q in (P, y) coordinates ----------------
    ax_b = fig.add_axes([0.505, 0.250, 0.468, 0.525])
    fig.text(0.470, 0.955,
             "(b) Window $Q$ in $(P, y)$:  $A(Q, 1)$ = {{1}, {2}, underfill},  PW = {1, 2},  CW = empty",
             fontsize=7.6, fontweight="bold", color="#1F242B", ha="left", va="top")

    P_lo, P_hi = [float(x) for x in data["window"]["P"]]
    y_lo, y_hi = [float(x) for x in data["window"]["y"]]
    ax_b.set_xlim(P_lo, P_hi)
    ax_b.set_ylim(y_lo, y_hi)

    for pc in data["pieces"]:
        py_pts = feed_poly_to_Py(pc["poly"])
        lab = pc["label"]
        if lab == "[1]":
            ax_b.add_patch(Polygon(py_pts, closed=True, facecolor=fill_1, edgecolor="none", zorder=1.5))
        elif lab == "[2]":
            ax_b.add_patch(Polygon(py_pts, closed=True, facecolor=fill_2, edgecolor="none", zorder=1.5))
        else:
            ax_b.add_patch(Polygon(py_pts, closed=True, facecolor=fill_under, edgecolor=col_hatch,
                                   hatch="////", lw=0.45, zorder=1.5))
        w_f1, w_f2 = pc["witness"]
        wP = w_f1 + w_f2
        wy = w_f1 / wP
        ax_b.plot(wP, wy, marker="o", ms=3.5, mfc="#1E242B", mec="white", mew=0.45, zorder=7)

    for sp in ax_b.spines.values():
        sp.set_linewidth(0.95)
        sp.set_edgecolor(col_q)

    ax_b.set_xticks([0.4, 1.0, 1.5, 2.0, 2.5, 3.0])
    ax_b.set_yticks([0.4, 0.5, 0.6])
    ax_b.tick_params(axis="both", labelsize=7.0, colors="#2B3038", pad=2.0)
    ax_b.set_xlabel("$P$ (bar)", fontsize=8.2, color="#1F242B", labelpad=2.0)
    ax_b.set_ylabel("$y$", fontsize=8.2, color="#1F242B", labelpad=2.5)

    ys = np.linspace(y_lo, y_hi, 200)
    P_strip = 1.0 / (2.0 * ys + 1.0 * (1.0 - ys))
    P_l2 = 1.0 / (1.0 * ys + 0.25 * (1.0 - ys))
    P_l1 = 1.0 / (0.5 * ys + 0.25 * (1.0 - ys))

    ax_b.plot(P_strip, ys, color=col_strip, lw=1.20, ls="-.", zorder=5.5)
    ax_b.plot(P_l2, ys, color=col_2, lw=1.20, zorder=5)
    ax_b.plot(P_l1, ys, color=col_1, lw=1.20, zorder=5)

    # Boundary equation labels (8.0pt base so subscripts >= 5.6pt)
    ax_b.text(float(1.0 / 1.6) + 0.02, 0.609, "$2f_1 + f_2 = 1$", fontsize=8.0, color=col_strip,
              ha="center", va="bottom", clip_on=False)
    ax_b.text(float(1.0 / 0.70) + 0.06, 0.609, "$l_2$: $f_1 + f_2/4 = 1$", fontsize=8.0, color=col_2,
              ha="center", va="bottom", clip_on=False)
    ax_b.text(float(1.0 / 0.40) + 0.02, 0.609, "$l_1$: $f_1/2 + f_2/4 = 1$", fontsize=8.0, color=col_1,
              ha="center", va="bottom", clip_on=False)

    ax_b.text(0.53, 0.436, "{1}", fontsize=7.5, fontweight="bold", color=col_1, ha="center", va="center", zorder=7)
    ax_b.text(1.16, 0.436, "{2}", fontsize=7.6, fontweight="bold", color=col_2, ha="center", va="center", zorder=7)
    ax_b.text(2.18, 0.436, "{1}", fontsize=7.6, fontweight="bold", color=col_1, ha="center", va="center", zorder=7)
    ax_b.text(2.92, 0.455, "underfill", fontsize=6.9, fontweight="bold", color="#334155",
              ha="center", va="center", rotation=90, zorder=7)

    # ---------------- Dashed callout curves linking Panel (a) -> Panel (b) ----------------
    y_t0 = 0.468
    P_t0 = 1.0 / (1.0 + y_t0)
    con_cross = ConnectionPatch(
        xyA=(0.5, 1.0), coordsA=ax_a.transData,
        xyB=(P_t0, y_t0), coordsB=ax_b.transData,
        arrowstyle="->,head_width=0.18,head_length=0.24",
        connectionstyle="arc3,rad=0.04",
        color=col_strip, lw=0.75, ls=(0, (3.0, 2.0)), shrinkA=3.0, shrinkB=2.0, zorder=8
    )
    fig.add_artist(con_cross)

    y_t2 = 0.535
    P_t2 = 1.0 / (0.75 * y_t2 + 0.25)
    con_u2 = ConnectionPatch(
        xyA=(1.0, 4.0), coordsA=ax_a.transData,
        xyB=(P_t2, y_t2), coordsB=ax_b.transData,
        arrowstyle="->,head_width=0.18,head_length=0.24",
        connectionstyle="arc3,rad=0.05",
        color=col_2, lw=0.75, ls=(0, (3.0, 2.0)), shrinkA=3.0, shrinkB=2.0, zorder=8
    )
    fig.add_artist(con_u2)

    y_t1 = 0.568
    P_t1 = 1.0 / (0.25 * y_t1 + 0.25)
    con_u1 = ConnectionPatch(
        xyA=(2.0, 4.0), coordsA=ax_a.transData,
        xyB=(P_t1, y_t1), coordsB=ax_b.transData,
        arrowstyle="->,head_width=0.18,head_length=0.24",
        connectionstyle="arc3,rad=0.03",
        color=col_1, lw=0.75, ls=(0, (3.0, 2.0)), shrinkA=3.0, shrinkB=2.0, zorder=8
    )
    fig.add_artist(con_u1)

    fig.text(0.394, 0.505, "caps $\\rightarrow$ support", fontsize=6.9, color="#475569", ha="center", va="top")
    fig.text(0.420, 0.340, "event $\\rightarrow$ strip", fontsize=6.9, color=col_strip, ha="center", va="top")

    pdf_path = OUT_STEM.with_suffix(".pdf")
    png_path = OUT_STEM.with_suffix(".png")
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=300)
    verify_render(fig, pdf_path, ax_a, ax_b)
    plt.close(fig)


if __name__ == "__main__":
    main()
