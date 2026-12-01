"""Figure 1 Option C (two columns, 7.16 in wide, <= 2.2 in tall):
(a) Real operating-window top-1 map with 31x31 lattice and zoom box;
(b) Zoom panel showing both missed strips (63 and 60) passing between 2x2 = 4 lattice points;
(c) Aggregate windows missing an answer >= 0.1% of the window (%) vs relative cost.
Writes figures/fig1_optC.pdf and figures/fig1_optC.png.
"""
import json
import re
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib.patches import Ellipse, Rectangle
from matplotlib.ticker import FixedLocator, NullLocator

ROOT = Path(__file__).resolve().parents[1]
FONT_DIR = ROOT / "refs" / "fonts"
WIN_PATH = ROOT / "figdata" / "fig1_window.json"
SUM_PATH = ROOT / "figdata" / "results_summary.json"
OUT_STEM = ROOT / "figures" / "fig1_optC"

ZOOM_LNP0, ZOOM_LNP1 = -1.644, -1.494
ZOOM_Y0, ZOOM_Y1 = 0.528, 0.556
ZOOM_DOT_MS = 2.25
ZOOM_OUTLINE_PT = 0.50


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
        "xtick.direction": "out",
        "ytick.direction": "out",
    })


def load_and_verify():
    wdata = json.loads(WIN_PATH.read_text())
    rsum = json.loads(SUM_PATH.read_text())

    w = wdata["window"]
    assert round(w["P0"], 5) == 0.01617 and round(w["P1"], 4) == 1.0204
    assert round(w["y0"], 4) == 0.1984 and round(w["y1"], 4) == 0.7864
    assert len(wdata["pieces"]) == 805

    laf = wdata["label_area_frac"]
    assert len(laf) == 16
    assert abs(sum(x["area_frac"] for x in laf) - 1.0) < 1e-6
    assert [x["label"][0] for x in laf[:3]] == [11, 59, 55]
    assert abs(laf[0]["area_frac"] - 0.302) < 1e-3
    assert abs(laf[1]["area_frac"] - 0.250) < 1e-3
    assert abs(laf[2]["area_frac"] - 0.231) < 1e-3

    lat = wdata["lattice"]
    assert lat["n"] == 31
    lat_lnP = np.asarray(lat["lnP"], dtype=float)
    lat_y = np.asarray(lat["y"], dtype=float)
    assert len(lat_lnP) == 961 and len(lat_y) == 961 and len(lat["label"]) == 961
    assert lat["missing"] == [[63], [60]]
    assert [round(a, 5) for a in lat["missing_area"]] == [0.00121, 0.00045]

    in_zoom = (lat_lnP >= ZOOM_LNP0) & (lat_lnP <= ZOOM_LNP1) & (lat_y >= ZOOM_Y0) & (lat_y <= ZOOM_Y1)
    assert int(np.sum(in_zoom)) == 4, f"Expected 4 lattice points (2x2) in zoom box, got {int(np.sum(in_zoom))}"

    prim = rsum["ladder"]["Prim"]
    assert prim["1"]["65"]["miss_Milli"] == 0 and prim["1"]["33"]["miss_Milli"] == 7
    assert prim["10"]["257"]["miss_Milli"] == 0 and prim["10"]["129"]["miss_Milli"] == 5
    assert prim["50"]["257"]["miss_Milli"] == 0
    assert prim["50"]["e33"]["miss_Milli"] == 208 and prim["50"]["e33"]["n"] == 432
    return wdata, prim


def extract_map_geometry(wdata):
    w = wdata["window"]
    P0, P1, y0, y1 = float(w["P0"]), float(w["P1"]), float(w["y0"]), float(w["y1"])
    pcs = wdata["pieces"]
    n_pcs = len(pcs)

    mat_ids = np.array([int(p["label"][0]) for p in pcs], dtype=int)
    feed_polys = []
    bboxes = np.zeros((n_pcs, 4), dtype=float)
    for i, p in enumerate(pcs):
        fp = np.asarray(p["feed"], dtype=float)
        sa = 0.5 * np.sum(fp[:, 0] * np.roll(fp[:, 1], -1) - np.roll(fp[:, 0], -1) * fp[:, 1])
        if sa < 0:
            fp = fp[::-1].copy()
        feed_polys.append(fp)
        bboxes[i] = [fp[:, 0].min(), fp[:, 0].max(), fp[:, 1].min(), fp[:, 1].max()]

    adj = {int(x["label"][0]): set() for x in wdata["label_area_frac"]}
    white_segs = []
    missed_set = {63, 60}

    for i in range(n_pcs):
        fp = feed_polys[i]
        mi = int(mat_ids[i])
        m = len(fp)
        for e in range(m):
            v0, v1 = fp[e], fp[(e + 1) % m]
            dv = v1 - v0
            L = float(np.hypot(dv[0], dv[1]))
            if L < 1e-11:
                continue
            mid = 0.5 * (v0 + v1)
            Pm = mid[0] + mid[1]
            ym = mid[0] / Pm
            if (abs(Pm - P0) < 2e-6 or abs(Pm - P1) < 2e-6 or
                    abs(ym - y0) < 2e-6 or abs(ym - y1) < 2e-6):
                continue
            n_out = np.array([dv[1], -dv[0]]) / L
            pr = mid + min(1e-5, 0.02 * L) * n_out
            cands = np.flatnonzero(
                (bboxes[:, 0] <= pr[0] + 1e-6) & (bboxes[:, 1] >= pr[0] - 1e-6) &
                (bboxes[:, 2] <= pr[1] + 1e-6) & (bboxes[:, 3] >= pr[1] - 1e-6)
            )
            mj = None
            for j in cands:
                if j == i:
                    continue
                poly_j = feed_polys[j]
                e_vec = np.roll(poly_j, -1, axis=0) - poly_j
                p_vec = pr[None, :] - poly_j
                cross = e_vec[:, 0] * p_vec[:, 1] - e_vec[:, 1] * p_vec[:, 0]
                if np.all(cross >= -1e-9):
                    mj = int(mat_ids[j])
                    break
            if mj is not None and mj != mi:
                adj[mi].add(mj)
                adj[mj].add(mi)
                if i < j and mi not in missed_set and mj not in missed_set:
                    ts = np.linspace(0.0, 1.0, 18)
                    seg = v0[None, :] + ts[:, None] * dv[None, :]
                    Ps = seg[:, 0] + seg[:, 1]
                    des_seg = np.column_stack([np.log(Ps), seg[:, 0] / Ps])
                    white_segs.append(des_seg)

    palette = [
        "#C8DDF0", "#E3EEF8", "#DAE8D8", "#EFE3CE",
        "#C7E2DF", "#DFDDF0", "#F6EFE2", "#B5CFE6",
        "#E6D3B8", "#D0E7E3", "#ECEAF6", "#D4DCE4",
    ]
    rgb_pal = np.array([mpl.colors.to_rgb(c) for c in palette])

    mat_color = {63: "#E03550", 60: "#E03550", 11: "#CFE1F2", 59: "#E5F0EC", 55: "#F3E5CF"}
    ordered_mats = [int(x["label"][0]) for x in wdata["label_area_frac"] if int(x["label"][0]) not in missed_set]
    used_counts = {c: 0 for c in palette}
    for m_id in ordered_mats:
        if m_id in mat_color:
            continue
        nbr_cols = [np.array(mpl.colors.to_rgb(mat_color[nb])) for nb in adj[m_id] if nb in mat_color and nb not in missed_set]
        best_c, best_score = palette[0], -1.0
        for idx_c, c in enumerate(palette):
            rc = rgb_pal[idx_c]
            min_d = min((float(np.linalg.norm(rc - nc)) for nc in nbr_cols), default=1.0)
            score = min_d - 0.04 * used_counts[c]
            if score > best_score:
                best_score = score
                best_c = c
        mat_color[m_id] = best_c
        used_counts[best_c] += 1

    y_targets = {63: 0.675, 60: 0.27}
    focal = {}
    for m_id, share in zip([63, 60], wdata["lattice"]["missing_area"]):
        dense_pts = []
        for p in pcs:
            if int(p["label"][0]) == m_id:
                dp = np.asarray(p["design"], float)
                for e in range(len(dp)):
                    v0, v1 = dp[e], dp[(e + 1) % len(dp)]
                    ts = np.linspace(0.0, 1.0, 25)
                    dense_pts.append(v0[None, :] + ts[:, None] * (v1 - v0)[None, :])
        pts = np.vstack(dense_pts)
        yt = y_targets[m_id]
        band = pts[np.abs(pts[:, 1] - yt) < 0.012]
        assert len(band) > 0, f"Material {m_id} has no points near y={yt}"
        fx = float(np.median(band[:, 0]))
        fy = float(np.median(band[:, 1]))
        focal[m_id] = dict(fx=fx, fy=fy, share=float(share), pts=pts)
    return mat_ids, mat_color, white_segs, focal


def draw_map(ax, wdata, mat_ids, mat_color, white_segs, dot_size=0.90, is_zoom=False):
    pcs = wdata["pieces"]
    polys_found = [np.asarray(pcs[i]["design"], float) for i in range(len(pcs)) if mat_ids[i] not in (63, 60)]
    cols_found = [mat_color[int(mat_ids[i])] for i in range(len(pcs)) if mat_ids[i] not in (63, 60)]
    ax.add_collection(PolyCollection(polys_found, facecolors=cols_found, edgecolors=cols_found, linewidths=0.20, zorder=1))

    if white_segs:
        ax.add_collection(LineCollection(white_segs, colors="#FFFFFF", linewidths=0.55 if not is_zoom else 0.75, zorder=2))

    polys_miss = [np.asarray(pcs[i]["design"], float) for i in range(len(pcs)) if mat_ids[i] in (63, 60)]
    if is_zoom:
        ax.add_collection(PolyCollection(polys_miss, facecolors="#1E242B", edgecolors="#1E242B", linewidths=ZOOM_OUTLINE_PT, zorder=3.4))
        ax.add_collection(PolyCollection(polys_miss, facecolors="#E03550", edgecolors="#E03550", linewidths=0.12, zorder=3.6))
    else:
        ax.add_collection(PolyCollection(polys_miss, facecolors="#1E242B", edgecolors="#1E242B", linewidths=1.05, zorder=3.4))
        ax.add_collection(PolyCollection(polys_miss, facecolors="#E03550", edgecolors="#E03550", linewidths=0.42, zorder=3.6))

    lat = wdata["lattice"]
    ax.plot(lat["lnP"], lat["y"], linestyle="none", marker="o", ms=dot_size,
            mfc="#0B0F19" if is_zoom else "#1E293B", mec="none", mew=0.0,
            alpha=1.0 if is_zoom else 0.60, zorder=4.8)


def ribbon_x_at_y(pts, y_val):
    band = pts[np.abs(pts[:, 1] - y_val) < 0.006]
    return float(np.median(band[:, 0]))


def _seg_hits_rect(p0, p1, x0, y0, x1, y1):
    if max(p0[0], p1[0]) < x0 or min(p0[0], p1[0]) > x1:
        return False
    if max(p0[1], p1[1]) < y0 or min(p0[1], p1[1]) > y1:
        return False
    ts = np.linspace(0.0, 1.0, 41)
    xs = p0[0] + ts * (p1[0] - p0[0])
    ys = p0[1] + ts * (p1[1] - p0[1])
    return bool(np.any((xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)))


def verify_render(fig, pdf_path, wdata, focal, ax_a, ax_b, ax_c, white_segs, zoom_rect_data):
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
        fs = t.get_fontsize()
        if "_" in s or "^" in s:
            assert fs * 0.70 >= 5.5 - 1e-6, f"Subscript in '{s}' too small: base={fs}pt"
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
    axb_bb = ax_b.get_window_extent(renderer)
    ylab_b_bb = ax_b.yaxis.label.get_window_extent(renderer)
    ylab_c_bb = ax_c.yaxis.label.get_window_extent(renderer)
    assert ylab_b_bb.x0 - axa_bb.x1 >= 6.0 / px_to_pt, "Panel (b) y-label too close to panel (a)"
    assert ylab_c_bb.x0 - axb_bb.x1 >= 6.0 / px_to_pt, "Panel (c) y-label too close to panel (b)"

    zr_px0 = ax_a.transData.transform((zoom_rect_data[0], zoom_rect_data[2]))
    zr_px1 = ax_a.transData.transform((zoom_rect_data[1], zoom_rect_data[3]))
    for t, s, bb, _ in texts:
        if t.axes in (ax_a, ax_b):
            assert "%" not in s, f"Unexpected area percentage in concrete panel: '{s}'"
        if t.axes is ax_a and t in ax_a.texts:
            assert (bb.x0 >= axa_bb.x0 + 1.5 and bb.x1 <= axa_bb.x1 - 1.5 and
                    bb.y0 >= axa_bb.y0 + 1.5 and bb.y1 <= axa_bb.y1 - 1.5), f"Map text '{s}' crosses map frame"
            if not (bb.x1 < zr_px0[0] or bb.x0 > zr_px1[0] or bb.y1 < zr_px0[1] or bb.y0 > zr_px1[1]):
                raise AssertionError(f"Map text '{s}' overlaps zoom box on map")
            if s in ("11", "59", "55"):
                for seg in white_segs:
                    pts = ax_a.transData.transform(seg)
                    for k in range(len(pts) - 1):
                        if _seg_hits_rect(pts[k], pts[k + 1], bb.x0, bb.y0, bb.x1, bb.y1):
                            raise AssertionError(f"Material label '{s}' touches region boundary")

    for ax in fig.axes:
        for ln in ax.lines:
            if ln.get_gid() == "leader":
                pts = ax.transData.transform(np.column_stack([ln.get_xdata(), ln.get_ydata()]))
                for k in range(len(pts) - 1):
                    for _, s, bb, _ in texts:
                        if _seg_hits_rect(pts[k], pts[k + 1], bb.x0, bb.y0, bb.x1, bb.y1):
                            raise AssertionError(f"Explicit leader passes through text '{s}'")

    lat_x = np.asarray(wdata["lattice"]["lnP"], float)
    lat_y = np.asarray(wdata["lattice"]["y"], float)
    vis_dots = (lat_x >= ZOOM_LNP0) & (lat_x <= ZOOM_LNP1) & (lat_y >= ZOOM_Y0) & (lat_y <= ZOOM_Y1)
    dot_px = ax_b.transData.transform(np.column_stack([lat_x[vis_dots], lat_y[vis_dots]]))

    # Assert display-space clearance (in points) from every zoom dot centre to every missed-strip polygon >= 0.8 pt
    dot_pts = dot_px * px_to_pt
    miss_polys_pt = [
        ax_b.transData.transform(np.asarray(p["design"], float)) * px_to_pt
        for p in wdata["pieces"] if int(p["label"][0]) in (63, 60)
    ]
    min_gap_pt = float("inf")
    for p_pt in dot_pts:
        for poly_pt in miss_polys_pt:
            # Winding / cross-product check for convex polygon interior
            sa = 0.5 * np.sum(poly_pt[:, 0] * np.roll(poly_pt[:, 1], -1) - np.roll(poly_pt[:, 0], -1) * poly_pt[:, 1])
            poly_ccw = poly_pt if sa >= 0 else poly_pt[::-1]
            ev = np.roll(poly_ccw, -1, axis=0) - poly_ccw
            pv = p_pt[None, :] - poly_ccw
            if np.all(ev[:, 0] * pv[:, 1] - ev[:, 1] * pv[:, 0] >= 0.0):
                dist_pt = 0.0
            else:
                dist_pt = float("inf")
                for e_idx in range(len(poly_ccw)):
                    a_pt = poly_ccw[e_idx]
                    b_pt = poly_ccw[(e_idx + 1) % len(poly_ccw)]
                    ab = b_pt - a_pt
                    ab_sq = float(np.dot(ab, ab))
                    t_proj = 0.0 if ab_sq == 0.0 else float(np.clip(np.dot(p_pt - a_pt, ab) / ab_sq, 0.0, 1.0))
                    proj = a_pt + t_proj * ab
                    d_edge = float(np.hypot(p_pt[0] - proj[0], p_pt[1] - proj[1]))
                    if d_edge < dist_pt:
                        dist_pt = d_edge
            gap_pt = dist_pt - 0.5 * ZOOM_DOT_MS - 0.5 * ZOOM_OUTLINE_PT
            if gap_pt < min_gap_pt:
                min_gap_pt = gap_pt
    print(f"[fig1_optC panel (b)] smallest dot-to-strip gap = {min_gap_pt:.3f} pt "
          f"(ms={ZOOM_DOT_MS} pt, outline={ZOOM_OUTLINE_PT} pt)")
    assert min_gap_pt >= 0.8, f"Dot-to-strip gap too small: {min_gap_pt:.3f} pt (< 0.8 pt)"

    r_dot = (0.5 * ZOOM_DOT_MS + 0.4) / px_to_pt
    for t, s, bb, _ in texts:
        if t.axes is ax_b and t in ax_b.texts:
            assert (bb.x0 >= axb_bb.x0 + 1.5 and bb.x1 <= axb_bb.x1 - 1.5 and
                    bb.y0 >= axb_bb.y0 + 1.5 and bb.y1 <= axb_bb.y1 - 1.5), f"Zoom text '{s}' crosses frame"
            for dx, dy in dot_px:
                if bb.x0 - r_dot <= dx <= bb.x1 + r_dot and bb.y0 - r_dot <= dy <= bb.y1 + r_dot:
                    raise AssertionError(f"Zoom text '{s}' overlaps lattice dot")
            for m_id in (63, 60):
                pts_m = focal[m_id]["pts"]
                vis_m = ((pts_m[:, 0] >= ZOOM_LNP0) & (pts_m[:, 0] <= ZOOM_LNP1) &
                         (pts_m[:, 1] >= ZOOM_Y0) & (pts_m[:, 1] <= ZOOM_Y1))
                for rx, ry in ax_b.transData.transform(pts_m[vis_m]):
                    if bb.x0 <= rx <= bb.x1 and bb.y0 <= ry <= bb.y1:
                        raise AssertionError(f"Zoom text '{s}' covers strip {m_id}")

    axc_bb = ax_c.get_window_extent(renderer)
    leg_bb = ax_c.get_legend().get_window_extent(renderer)
    agg_texts = [(s, bb) for t, s, bb, _ in texts if t.axes is ax_c and t in ax_c.texts]
    found_op_lbl = False
    for s, bb in agg_texts:
        if s.startswith("binary64 operator"):
            found_op_lbl = True
            assert (bb.x1 < leg_bb.x0 or bb.x0 > leg_bb.x1 or
                    bb.y1 < leg_bb.y0 or bb.y0 > leg_bb.y1), (
                f"Panel (c) label '{s}' intersects legend"
            )
        assert (bb.x0 >= axc_bb.x0 + 2.0 and bb.x1 <= axc_bb.x1 - 2.0 and
                bb.y0 >= axc_bb.y0 + 2.0 and bb.y1 <= axc_bb.y1 - 2.0), (
            f"Panel (c) label '{s}' touches or crosses axis boundary"
        )
        for ln in ax_c.lines:
            xd = np.asarray(ln.get_xdata(), float)
            yd = np.asarray(ln.get_ydata(), float)
            pts = ln.get_transform().transform(np.column_stack([xd, yd]))
            if len(pts) >= 2 and ln.get_linestyle() not in ("None", "none", ""):
                for k in range(len(pts) - 1):
                    if _seg_hits_rect(pts[k], pts[k + 1], bb.x0, bb.y0, bb.x1, bb.y1):
                        raise AssertionError(f"Panel (c) label '{s}' intersects plotted line")
            if ln.get_marker() not in (None, "None", "none", ""):
                r_mk = (0.5 * float(ln.get_markersize()) + 0.5 * float(ln.get_markeredgewidth())) / px_to_pt
                for mx, my in pts:
                    if bb.x0 - r_mk <= mx <= bb.x1 + r_mk and bb.y0 - r_mk <= my <= bb.y1 + r_mk:
                        raise AssertionError(f"Panel (c) label '{s}' intersects plotted marker")
    assert found_op_lbl, "Missing 'binary64 operator' marker label in panel (c)"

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
    wdata, prim = load_and_verify()
    mat_ids, mat_color, white_segs, focal = extract_map_geometry(wdata)

    w = wdata["window"]
    lnP0, lnP1 = float(np.log(w["P0"])), float(np.log(w["P1"]))
    y0, y1 = float(w["y0"]), float(w["y1"])

    fig = plt.figure(figsize=(7.16, 2.14))

    # ---------------- Panel (a): Full operating-window map + zoom box ----------------
    ax_a = fig.add_axes([0.064, 0.210, 0.285, 0.655])
    draw_map(ax_a, wdata, mat_ids, mat_color, white_segs, dot_size=0.90, is_zoom=False)
    ax_a.set_xlim(lnP0, lnP1)
    ax_a.set_ylim(y0, y1)
    for sp in ax_a.spines.values():
        sp.set_linewidth(0.60)
        sp.set_edgecolor("#252A32")

    p_ticks = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0]
    ax_a.set_xticks([np.log(p) for p in p_ticks])
    ax_a.set_xticklabels(["0.02", "0.05", "0.1", "0.2", "0.5", "1"], fontsize=7.2)
    ax_a.set_yticks([0.2, 0.4, 0.6, 0.78])
    ax_a.set_yticklabels(["0.2", "0.4", "0.6", "0.78"], fontsize=7.2)
    ax_a.tick_params(axis="both", colors="#2B3038", pad=1.8, length=2.3)
    ax_a.set_xlabel("pressure $P$ (bar)", fontsize=8.0, color="#1F242B", labelpad=2.0)
    ax_a.set_ylabel("mole fraction $y$ ($\\mathrm{CH_4}$)", fontsize=8.0, color="#1F242B", labelpad=2.0)
    fig.text(0.064, 0.885, "(a)", fontsize=7.8, fontweight="bold", color="#1F242B", ha="left", va="bottom")

    ax_a.text(-3.55, 0.56, "11", fontsize=8.0, fontweight="bold", color="#1E3A5F", ha="center", va="center",
              bbox=dict(boxstyle="round,pad=0.06", facecolor=mat_color[11], edgecolor="none", alpha=0.88), zorder=6)
    ax_a.text(-2.52, 0.70, "59", fontsize=8.0, fontweight="bold", color="#1F4A46", ha="center", va="center",
              bbox=dict(boxstyle="round,pad=0.06", facecolor=mat_color[59], edgecolor="none", alpha=0.88), zorder=6)
    ax_a.text(-0.42, 0.49, "55", fontsize=8.0, fontweight="bold", color="#5C3D1E", ha="center", va="center",
              bbox=dict(boxstyle="round,pad=0.06", facecolor=mat_color[55], edgecolor="none", alpha=0.88), zorder=6)

    ax_a.add_patch(Rectangle((ZOOM_LNP0, ZOOM_Y0), ZOOM_LNP1 - ZOOM_LNP0, ZOOM_Y1 - ZOOM_Y0,
                             fill=False, edgecolor="#1E242B", lw=0.90, zorder=6.2))

    f63, f60 = focal[63], focal[60]
    rw, rh = 0.24, 0.035
    ax_a.add_patch(Ellipse((f63["fx"], f63["fy"]), width=rw, height=rh, fill=False, edgecolor="#B82E43", lw=1.0, zorder=6.3))
    ax_a.add_patch(Ellipse((f60["fx"], f60["fy"]), width=rw, height=rh, fill=False, edgecolor="#B82E43", lw=1.0, zorder=6.3))

    ax_a.plot([f63["fx"] + 0.125, -1.04], [f63["fy"] + 0.008, 0.705], color="#B82E43", lw=0.55, zorder=6.5, gid="leader")
    ax_a.text(-0.98, 0.710, "missed:\nmaterial 63", fontsize=7.0, fontweight="bold", color="#9F1D32",
              ha="left", va="center", linespacing=0.92,
              bbox=dict(boxstyle="round,pad=0.05", facecolor=mat_color[55], edgecolor="none", alpha=0.90), zorder=7)

    ax_a.plot([f60["fx"] - 0.125, -1.52], [f60["fy"] + 0.004, 0.282], color="#B82E43", lw=0.55, zorder=6.5, gid="leader")
    ax_a.text(-1.58, 0.285, "missed:\nmaterial 60", fontsize=7.0, fontweight="bold", color="#9F1D32",
              ha="right", va="center", linespacing=0.92,
              bbox=dict(boxstyle="round,pad=0.05", facecolor=mat_color[59], edgecolor="none", alpha=0.90), zorder=7)

    # ---------------- Panel (b): Zoom showing both strips & 4 lattice points (2x2) ----------------
    ax_b = fig.add_axes([0.415, 0.210, 0.189, 0.655])
    draw_map(ax_b, wdata, mat_ids, mat_color, white_segs, dot_size=ZOOM_DOT_MS, is_zoom=True)
    ax_b.set_xlim(ZOOM_LNP0, ZOOM_LNP1)
    ax_b.set_ylim(ZOOM_Y0, ZOOM_Y1)
    for sp in ax_b.spines.values():
        sp.set_linewidth(0.75)
        sp.set_edgecolor("#1E242B")

    ax_b.set_xticks([np.log(0.20), np.log(0.21), np.log(0.22)])
    ax_b.set_xticklabels(["0.20", "0.21", "0.22"], fontsize=7.2)
    ax_b.set_yticks([0.53, 0.54, 0.55])
    ax_b.set_yticklabels(["0.53", "0.54", "0.55"], fontsize=7.2)
    ax_b.tick_params(axis="both", colors="#2B3038", pad=1.6, length=2.2)
    ax_b.set_xlabel("pressure $P$ (bar)", fontsize=8.0, color="#1F242B", labelpad=2.0)
    ax_b.set_ylabel("$y$", fontsize=8.0, color="#1F242B", labelpad=1.5)

    fig.text(0.415, 0.885, "(b) zoom: both strips pass\nbetween lattice points",
             fontsize=7.3, fontweight="bold", color="#1F242B", ha="left", va="bottom", linespacing=0.95)

    y_tag63 = 0.5370
    x_63 = ribbon_x_at_y(focal[63]["pts"], y_tag63)
    ax_b.plot([x_63 + 0.007, x_63 + 0.022], [y_tag63, y_tag63], color="#9F1D32", lw=0.55, zorder=7, gid="leader")
    ax_b.text(x_63 + 0.025, y_tag63, "63", fontsize=7.2, fontweight="bold", color="#9F1D32",
              ha="left", va="center",
              bbox=dict(boxstyle="round,pad=0.05", facecolor="white", edgecolor="none", alpha=0.86), zorder=8)

    y_tag60 = 0.5485
    x_60 = ribbon_x_at_y(focal[60]["pts"], y_tag60)
    ax_b.plot([x_60 - 0.022, x_60 - 0.007], [y_tag60, y_tag60], color="#9F1D32", lw=0.55, zorder=7, gid="leader")
    ax_b.text(x_60 - 0.025, y_tag60, "60", fontsize=7.2, fontweight="bold", color="#9F1D32",
              ha="right", va="center",
              bbox=dict(boxstyle="round,pad=0.05", facecolor="white", edgecolor="none", alpha=0.86), zorder=8)

    # ---------------- Panel (c): Aggregate (>= 0.1% window floor, miss_Milli) ----------------
    ax_c = fig.add_axes([0.692, 0.210, 0.292, 0.655])
    ax_c.set_xscale("log")
    ax_c.set_xlim(0.0025, 22000.0)
    ax_c.set_ylim(-4.5, 102.0)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.spines["left"].set_color("#2B3038")
    ax_c.spines["bottom"].set_color("#2B3038")

    ax_c.xaxis.set_major_locator(FixedLocator([0.01, 0.1, 1.0, 10.0, 100.0, 10000.0]))
    ax_c.xaxis.set_minor_locator(NullLocator())
    ax_c.set_xticklabels(["0.01", "0.1", "1", "10", "100", "$10^4$"], fontsize=8.0)
    ax_c.set_yticks([0, 25, 50, 75, 100])
    ax_c.set_yticklabels(["0", "25", "50", "75", "100"], fontsize=7.2)
    ax_c.tick_params(axis="both", colors="#2B3038", pad=1.8, length=2.3)

    ax_c.set_xlabel("cost relative to the binary64 operator", fontsize=7.6, color="#1F242B", labelpad=2.0)
    ax_c.set_ylabel("windows missing an answer\n\u2265 0.1% of the window (%)", fontsize=7.4, color="#1F242B", labelpad=2.0)
    fig.text(0.692, 0.885, "(c)", fontsize=7.8, fontweight="bold", color="#1F242B", ha="left", va="bottom")

    ax_c.axvline(1.0, color="#CBD5E1", lw=0.65, ls=":", zorder=1)

    sizes = ["3", "5", "9", "17", "33", "65", "129", "257"]
    k_cfg = [
        ("50", "#BD7232", "^", "$k = 50$"),
        ("10", "#2B5C8F", "s", "$k = 10$"),
        ("1", "#36828A", "o", "$k = 1$"),
    ]
    for k_str, col, mk, lbl in k_cfg:
        kd = prim[k_str]
        xs = [float(kd[s]["cost_med"]) for s in sizes]
        ys = [100.0 * float(kd[s]["miss_Milli"]) / float(kd[s]["n"]) for s in sizes]
        ax_c.plot(xs, ys, color=col, lw=1.15, marker=mk, ms=3.0, label=lbl, zorder=3.5)
        e33 = kd["e33"]
        ax_c.plot(float(e33["cost_med"]), 100.0 * float(e33["miss_Milli"]) / float(e33["n"]),
                  marker=mk, ms=4.0, mfc="white", mec=col, mew=0.95, zorder=5)

    leg = ax_c.legend(loc="upper right", frameon=False, fontsize=7.3, handlelength=1.5,
                      handletextpad=0.45, labelspacing=0.25, borderaxespad=0.1)
    for txt in leg.get_texts():
        txt.set_color("#1F242B")

    e33_50_x = float(prim["50"]["e33"]["cost_med"])
    e33_50_y = 100.0 * float(prim["50"]["e33"]["miss_Milli"]) / float(prim["50"]["e33"]["n"])
    ax_c.plot([e33_50_x * 0.90, 420.0], [e33_50_y + 2.4, 57.5], color="#64748B", lw=0.50, gid="leader")
    ax_c.text(420.0, 58.8, "index-free\n33\u00d733", fontsize=7.2, color="#475569",
              ha="center", va="bottom", linespacing=0.94)

    ax_c.plot(1.0, 0.0, marker="*", ms=7.4, mfc="#E03550", mec="#7F1D2D", mew=0.50, zorder=7)
    ax_c.plot([5.0, 1.26], [18.5, 2.2], color="#B82E43", lw=0.55, gid="leader")
    ax_c.text(5.8, 19.5, "binary64 operator\n(returned answers,\nwith areas)", fontsize=7.1,
              fontweight="bold", color="#9F1D32", ha="left", va="bottom", linespacing=0.93)

    pdf_path = OUT_STEM.with_suffix(".pdf")
    png_path = OUT_STEM.with_suffix(".png")
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=300)
    verify_render(fig, pdf_path, wdata, focal, ax_a, ax_b, ax_c, white_segs, (ZOOM_LNP0, ZOOM_LNP1, ZOOM_Y0, ZOOM_Y1))
    plt.close(fig)


if __name__ == "__main__":
    main()
