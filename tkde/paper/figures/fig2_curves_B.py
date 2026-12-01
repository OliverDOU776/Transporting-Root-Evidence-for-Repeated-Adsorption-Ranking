"""Figure 2 Option B: Threshold selection on real rows (main panel + narrow right zoom panel).
Writes figures/fig2_curves_B.pdf and figures/fig2_curves_B.png.
"""
import json
import re
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle, ConnectionPatch
from matplotlib.ticker import FixedLocator, NullLocator, FuncFormatter

ROOT = Path(__file__).resolve().parents[1]
FONT_DIR = ROOT / "refs" / "fonts"
DATA_PATH = ROOT / "figdata" / "fig2_curves.json"
OUT_STEM = ROOT / "figures" / "fig2_curves_B"


def setup_fonts():
    ttf_files = sorted(FONT_DIR.glob("*.TTF")) + sorted(FONT_DIR.glob("*.ttf"))
    assert len(ttf_files) >= 4, f"Expected Calibri TTFs in {FONT_DIR}"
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
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.direction": "out",
        "ytick.direction": "out",
    })


def load_and_verify():
    data = json.loads(DATA_PATH.read_text())
    assert data["n_supported"] == 77
    assert round(data["z3"], 4) == 0.5419
    assert len(data["rows"]) == 6

    f1 = float(data["feed"]["f1"])
    f2 = float(data["feed"]["f2"])
    assert f1 == 0.5 and f2 == 0.5

    by_rank = {r["rank"]: r for r in data["rows"] if r["rank"] is not None}
    expected_Z = {1: 0.53347, 2: 0.53836, 3: 0.54190, 7: 0.56817}
    for rk, want in expected_Z.items():
        got = by_rank[rk]["Z"]
        assert round(got, 5) == want
        assert round(got, 4) == round(want, 4)

    unsup = [r for r in data["rows"] if r["rank"] is None]
    assert len(unsup) == 2

    phi_z = np.asarray(data["phi"]["z"], dtype=float)
    phi_v = np.asarray(data["phi"]["v"], dtype=float)
    assert np.allclose(phi_v, f2 * phi_z / (phi_z - f1), rtol=1e-12, atol=1e-12)
    return data, by_rank, unsup, f1, f2


def fmt_scalar(val, _pos=None):
    if val >= 1:
        return f"{int(round(val))}" if abs(val - round(val)) < 1e-6 else f"{val:g}"
    return f"{val:g}"


def _seg_hits_rect(p0, p1, x0, y0, x1, y1):
    if max(p0[0], p1[0]) < x0 or min(p0[0], p1[0]) > x1:
        return False
    if max(p0[1], p1[1]) < y0 or min(p0[1], p1[1]) > y1:
        return False
    ts = np.linspace(0.0, 1.0, 41)
    xs = p0[0] + ts * (p1[0] - p0[0])
    ys = p0[1] + ts * (p1[1] - p0[1])
    return bool(np.any((xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)))


def verify_render(fig, pdf_path):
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
            assert fs * 0.70 >= 5.5 - 1e-6, f"Subscript in '{s}' too small: base={fs}pt, sub={fs*0.7:.2f}pt"
        else:
            assert fs >= 6.5 - 1e-6, f"Text '{s}' too small: {fs} pt"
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

    buf_px = 1.0 / px_to_pt
    for patch in fig.findobj(ConnectionPatch):
        verts = patch.get_transform().transform(patch.get_path().interpolated(40).vertices)
        for k in range(len(verts) - 1):
            for _, s, bb, _ in texts:
                if _seg_hits_rect(verts[k], verts[k + 1], bb.x0 - buf_px, bb.y0 - buf_px, bb.x1 + buf_px, bb.y1 + buf_px):
                    raise AssertionError(f"Connector line passes through text '{s}'")

    for ann in fig.findobj(mpl.text.Annotation):
        if ann.arrow_patch is not None:
            verts = ann.arrow_patch.get_transform().transform(ann.arrow_patch.get_path().interpolated(20).vertices)
            for k in range(len(verts) - 1):
                for _, s, bb, _ in texts:
                    if _seg_hits_rect(verts[k], verts[k + 1], bb.x0, bb.y0, bb.x1, bb.y1):
                        raise AssertionError(f"Leader line passes through text '{s}'")

    raw_pdf = pdf_path.read_bytes()
    fonts = sorted(set(m.decode("latin1") for m in re.findall(rb"/BaseFont\s*/([^\s/\[\]()<>]+)", raw_pdf)))
    for f in fonts:
        assert "Calibri" in f, f"Unexpected fallback font in PDF: {f}"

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


def draw_fig2_B(out_stem):
    setup_fonts()
    data, by_rank, unsup, f1, f2 = load_and_verify()
    z3 = float(data["z3"])

    colors = {1: "#26547C", 2: "#36828A", 3: "#68588C", 7: "#C07836"}
    col_unsup = "#949CA6"
    col_phi = "#B83A4B"
    col_z3 = "#334155"
    col_asym = "#C5CCD6"

    fig = plt.figure(figsize=(3.5, 2.12))
    ax = fig.add_axes([0.142, 0.190, 0.490, 0.715])
    ax_z = fig.add_axes([0.710, 0.190, 0.252, 0.715])

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.045, 35.0)
    ax.set_ylim(0.062, 72.0)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#2B3038")
    ax.spines["bottom"].set_color("#2B3038")

    ax.xaxis.set_major_locator(FixedLocator([0.05, 0.2, 1, 5, 30]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(fmt_scalar))
    ax.yaxis.set_major_locator(FixedLocator([0.1, 0.5, 1, 5, 10, 50]))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(fmt_scalar))
    ax.tick_params(axis="both", labelsize=7.0, colors="#2B3038", pad=2.0)

    ax.set_xlabel("$z$ (bar)", fontsize=8.2, color="#1F242B", labelpad=2.5)
    ax.set_ylabel("$v_j(z)$ (bar)", fontsize=8.2, color="#1F242B", labelpad=2.5)
    fig.text(0.142, 0.922, "(a)", fontsize=7.6, fontweight="bold", color="#1F242B", ha="left", va="bottom")
    fig.text(0.710, 0.922, "(b)", fontsize=7.6, fontweight="bold", color="#1F242B", ha="left", va="bottom")

    ax.axvline(f1, color=col_asym, lw=0.6, ls=":", zorder=1)
    ax.plot([z3, z3], [0.062, 26.0], color=col_z3, lw=0.70, ls="-.", zorder=2)
    ax.text(z3 * 0.88, 28.0, "$z_3$", fontsize=8.0, color=col_z3, ha="right", va="bottom")

    for r in unsup:
        zz = np.asarray(r["z"], float)
        vv = np.asarray(r["v"], float)
        ax.plot(zz, vv, color=col_unsup, lw=0.95, zorder=2.5)
        ax.plot(r["U"], r["v_at_U"], marker="o", ms=3.0, color=col_unsup, mec="none", zorder=4)

    ax.text(0.85, 0.25, "no root", fontsize=7.0, color="#646D78", ha="left", va="center")
    for r in unsup:
        ax.annotate(
            "", xy=(r["U"], r["v_at_U"] * 0.93), xytext=(0.82, 0.28),
            arrowprops=dict(arrowstyle="-", color="#949CA6", lw=0.45, shrinkA=0, shrinkB=1.5),
            zorder=2,
        )

    for rk in (7, 3, 2, 1):
        r = by_rank[rk]
        zz = np.asarray(r["z"], float)
        vv = np.asarray(r["v"], float)
        c = colors[rk]
        ax.plot(zz, vv, color=c, lw=1.1, zorder=3.2)
        ax.plot(r["U"], r["v_at_U"], marker="o", ms=3.3, color=c, mec="white", mew=0.35, zorder=5)

    # Place rank labels strictly outside the corridor swept by con_top and con_bot
    ax.text(0.72, 12.8, "1", fontsize=7.0, fontweight="bold", color=colors[1], ha="center", va="bottom")
    ax.text(2.15, 21.5, "2", fontsize=7.0, fontweight="bold", color=colors[2], ha="center", va="bottom")
    ax.text(1.42, 7.6, "3", fontsize=7.0, fontweight="bold", color=colors[3], ha="left", va="center")
    ax.text(13.5, 48.0, "7", fontsize=7.0, fontweight="bold", color=colors[7], ha="right", va="bottom")

    phi_z = np.asarray(data["phi"]["z"], float)
    z_phi_dense = np.geomspace(phi_z.min(), phi_z.max(), 600)
    v_phi_dense = f2 * z_phi_dense / (z_phi_dense - f1)
    ax.plot(z_phi_dense, v_phi_dense, color=col_phi, lw=1.1, ls=(0, (3.2, 1.8)), zorder=4.5)
    ax.text(16.0, 0.72, "$\u03c6_f$", fontsize=8.2, color=col_phi, ha="center", va="bottom")

    for rk in (1, 2, 3, 7):
        Zj = float(by_rank[rk]["Z"])
        vj = f2 * Zj / (Zj - f1)
        ax.plot(Zj, vj, marker="o", ms=3.2, mfc="white", mec=colors[rk], mew=0.85, zorder=6)

    # Compact marker key (8.0pt base so subscripts >= 5.6pt)
    ax.plot([0.056], [34.0], marker="o", ms=3.1, color="#475569", zorder=5)
    ax.text(0.074, 34.0, "cap $U_j$", fontsize=8.0, color="#334155", ha="left", va="center")
    ax.plot([0.056], [15.0], marker="o", ms=3.1, mfc="white", mec="#475569", mew=0.85, zorder=5)
    ax.text(0.074, 15.0, "root $Z_j$", fontsize=8.0, color="#334155", ha="left", va="center")

    zx0, zx1 = 0.52, 0.58
    zy0, zy1 = 3.5, 9.8
    rect = Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0, fill=False, ec="#64748B", lw=0.55, zorder=5.5)
    ax.add_patch(rect)

    ax_z.set_xlim(zx0, zx1)
    ax_z.set_ylim(zy0, zy1)
    for sp in ax_z.spines.values():
        sp.set_linewidth(0.55)
        sp.set_edgecolor("#64748B")
    ax_z.xaxis.set_major_locator(FixedLocator([0.52, 0.55, 0.58]))
    ax_z.yaxis.set_major_locator(FixedLocator([5, 7, 9]))
    ax_z.tick_params(axis="both", labelsize=6.8, length=2.2, width=0.55, colors="#2B3038", pad=1.8)
    ax_z.set_xlabel("$z$ (bar)", fontsize=8.2, color="#1F242B", labelpad=2.5)

    con_top = ConnectionPatch(xyA=(zx1, zy1), coordsA=ax.transData,
                              xyB=(zx0, zy1), coordsB=ax_z.transData,
                              color="#64748B", lw=0.45, ls="--", clip_on=False, zorder=2.2)
    con_bot = ConnectionPatch(xyA=(zx1, zy0), coordsA=ax.transData,
                              xyB=(zx0, zy0), coordsB=ax_z.transData,
                              color="#64748B", lw=0.45, ls="--", clip_on=False, zorder=2.2)
    fig.add_artist(con_top)
    fig.add_artist(con_bot)

    z_zoom = np.linspace(zx0, zx1, 250)
    ax_z.axvline(z3, color=col_z3, lw=0.75, ls="-.", zorder=2)
    ax_z.text(z3 + 0.0018, 9.55, "$z_3$", fontsize=8.0, color=col_z3, ha="left", va="top")

    ax_z.plot(z_zoom, f2 * z_zoom / (z_zoom - f1), color=col_phi, lw=1.1, ls=(0, (3.2, 1.8)), zorder=4)
    ax_z.text(0.575, 5.05, "$\u03c6_f$", fontsize=8.0, color=col_phi, ha="right", va="bottom")

    label_cfg = {
        1: (0.573, 0.36),
        2: (0.573, 0.30),
        3: (0.573, -0.50),
        7: (0.530, 0.40),
    }
    for rk in (7, 3, 2, 1):
        r = by_rank[rk]
        zz = np.asarray(r["z"], float)
        vv = np.asarray(r["v"], float)
        mask = (zz >= 0.50) & (zz <= 0.60)
        ax_z.plot(zz[mask], vv[mask], color=colors[rk], lw=1.1, zorder=3.5)
        Zj = float(r["Z"])
        vj = f2 * Zj / (Zj - f1)
        ax_z.plot(Zj, vj, marker="o", ms=3.8, mfc="white", mec=colors[rk], mew=0.95, zorder=6)
        lx, dy = label_cfg[rk]
        ly = float(np.interp(lx, zz, vv)) + dy
        ax_z.text(lx, ly, str(rk), fontsize=7.0, fontweight="bold", color=colors[rk],
                  ha="center", va="center")

    pdf_path = out_stem.with_suffix(".pdf")
    png_path = out_stem.with_suffix(".png")
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=300)
    verify_render(fig, pdf_path)
    plt.close(fig)


if __name__ == "__main__":
    draw_fig2_B(OUT_STEM)
