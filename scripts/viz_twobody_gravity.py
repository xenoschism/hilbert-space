#!/usr/bin/env python3
"""Generate Fig 6 (Two-Body Emergent Gravity & Curvature Waves) as SVG and PNG
using only Python standard library + rsvg-convert."""

from __future__ import annotations

import csv
import math
import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PLOTS = RESULTS / "plots"


def load_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def lerp_color(c1: tuple[int, int, int], c2: tuple[int, int, int], t: float) -> str:
    t = max(0.0, min(1.0, t))
    r = int(round(c1[0] + (c2[0] - c1[0]) * t))
    g = int(round(c1[1] + (c2[1] - c1[1]) * t))
    b = int(round(c1[2] + (c2[2] - c1[2]) * t))
    return f"rgb({r},{g},{b})"


def inferno_like(t: float) -> str:
    stops = [
        (0.00, (16, 18, 44)),
        (0.25, (72, 34, 114)),
        (0.50, (166, 54, 96)),
        (0.75, (236, 122, 46)),
        (1.00, (252, 232, 112)),
    ]
    t = max(0.0, min(1.0, t))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            return lerp_color(c0, c1, (t - t0) / (t1 - t0))
    return "rgb(252,232,112)"


def svg_header(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f"<title>{title}</title>",
        "<style>",
        '  text { font-family: "DejaVu Sans", Arial, sans-serif; fill: #1e293b; }',
        "  .title { font-size: 18px; font-weight: 700; }",
        "  .subtitle { font-size: 11.5px; fill: #475569; }",
        "  .panel-title { font-size: 13.5px; font-weight: 700; fill: #0f172a; }",
        "  .sub-panel { font-size: 11px; font-weight: 700; fill: #334155; }",
        "  .axis-label { font-size: 11.5px; font-weight: 600; fill: #334155; }",
        "  .tick { font-size: 10px; fill: #475569; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
    ]


def save_svg_and_png(stem: str, lines: list[str]) -> None:
    lines.append("</svg>")
    svg_path = PLOTS / f"{stem}.svg"
    png_path = PLOTS / f"{stem}.png"
    svg_path.write_text("\n".join(lines), encoding="utf-8")
    subprocess.run(
        ["rsvg-convert", "-d", "180", "-p", "180", str(svg_path), "-o", str(png_path)],
        check=True,
    )


def fit_origin_v(t_arr: list[float]) -> float:
    srt = sum(r * t_arr[r] for r in range(1, len(t_arr)) if t_arr[r] > 0)
    sr2 = sum(r * r for r in range(1, len(t_arr)) if t_arr[r] > 0)
    return sr2 / srt if srt > 1e-12 else 0.0


def compute_wave_speeds(wave_rows: list[dict[str, str]], regime: str) -> tuple[float, float, dict[tuple[float, int], float]]:
    rows = [r for r in wave_rows if r["regime"] == regime]
    times = sorted({round(float(r["t"]), 4) for r in rows})
    shell_dx: dict[tuple[float, int], list[float]] = {}
    shell_dr: dict[tuple[float, int], list[float]] = {}
    for r in rows:
        t = round(float(r["t"]), 4)
        sh = int(r["r_from_A"])
        shell_dx.setdefault((t, sh), []).append(abs(float(r["delta_X_A"])))
        shell_dr.setdefault((t, sh), []).append(float(r["delta_R_A"]))

    mean_dx = {k: sum(v) / len(v) for k, v in shell_dx.items()}
    mean_dr = {k: sum(v) / len(v) for k, v in shell_dr.items()}

    t_lr = [-1.0] * 6
    t_ron = [-1.0] * 6
    for sh in range(6):
        min_r = 0.0
        for t in times:
            if t_lr[sh] < 0 and mean_dx[(t, sh)] >= 0.03:
                t_lr[sh] = t
            if t <= 2.5 and mean_dr[(t, sh)] < min_r:
                min_r = mean_dr[(t, sh)]
        for t in times:
            if t_ron[sh] < 0 and -mean_dr[(t, sh)] >= 0.25 * (-min_r):
                t_ron[sh] = t
                break

    return fit_origin_v(t_lr), fit_origin_v(t_ron), mean_dr


def draw_polyline(
    s: list[str],
    pts: list[tuple[float, float]],
    color: str,
    width: float = 2.2,
    dash: str | None = None,
) -> None:
    attr = f' stroke-dasharray="{dash}"' if dash else ""
    coord_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    s.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width:.2f}"{attr} points="{coord_str}"/>')


def make_fig6(wave_rows: list[dict[str, str]], sep_rows: list[dict[str, str]]) -> None:
    W, H = 1120, 820
    s = svg_header(W, H, "Two-Body Emergent Gravity &amp; Curvature Waves")
    s.append(
        '<text x="28" y="32" class="title">Fig 6. Two-Body Emergent Gravity, Forman–Ricci Curvature Waves &amp; Attraction (3×4 Lattice, N=12)</text>'
    )
    s.append(
        '<text x="28" y="52" class="subtitle">Real-time Krylov evolution of Z₀Z₁₁|ψ₀⟩ (t ∈ [0, 5.0], norm drift ≤ 7.7×10⁻¹⁵): comparing Near-Critical (hₓ=2.1, ΔE=1.50) vs. Paramagnetic (hₓ=3.8, ΔE=4.39) vacua.</text>'
    )

    v_lr_nc, v_rip_nc, dr_sh_nc = compute_wave_speeds(wave_rows, "near_critical")
    v_lr_pm, v_rip_pm, dr_sh_pm = compute_wave_speeds(wave_rows, "paramagnetic")

    # =========================================================================
    # PANEL A: Curvature-Well Light Cone & v_LR vs v_ripple (top-left)
    # =========================================================================
    px, py, pw, ph = 28, 70, 524, 355
    s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">A. Curvature-Well Propagation -δR(r, t) vs. Lieb–Robinson Cone</text>')

    t_win = [round(0.05 * k, 4) for k in range(61)]  # t in [0, 3.0]
    nt = len(t_win)
    n_sh = 6
    max_t_hm = 3.0

    for sub_i, (label, dr_map, v_lr, v_rip, sx0) in enumerate([
        ("Near-Critical (hₓ=2.1)", dr_sh_nc, v_lr_nc, v_rip_nc, px + 46),
        ("Paramagnetic (hₓ=3.8)", dr_sh_pm, v_lr_pm, v_rip_pm, px + 276),
    ]):
        hy, hw, hh = py + 52, 198, 222
        s.append(f'<text x="{sx0 + hw / 2:.1f}" y="{py + 44}" text-anchor="middle" class="sub-panel">{label}</text>')
        max_well = max(max(-dr_map[(tv, r)] for tv in t_win for r in range(n_sh)), 1e-6)
        cw = hw / n_sh
        ch = hh / nt
        for ti, tv in enumerate(t_win):
            for r in range(n_sh):
                val = max(0.0, -dr_map[(tv, r)]) / max_well
                col = inferno_like(math.pow(val, 0.72))
                rx = sx0 + r * cw
                ry = hy + hh - (ti + 1) * ch
                s.append(f'<rect x="{rx:.2f}" y="{ry:.2f}" width="{cw + 0.4:.2f}" height="{ch + 0.4:.2f}" fill="{col}"/>')

        s.append(f'<rect x="{sx0}" y="{hy}" width="{hw}" height="{hh}" fill="none" stroke="#334155" stroke-width="1"/>')

        # Light cone lines from r=0.5 center of shell 0
        x0 = sx0 + 0.5 * cw
        y0 = hy + hh - 0.5 * ch
        for v_line, col_line, dash_line in [
            (v_lr, "#ffffff", "5,3"),
            (v_rip, "#38bdf8", None),
        ]:
            t_end = min(max_t_hm, 5.0 / v_line)
            x_end = x0 + v_line * t_end * cw
            y_end = y0 - (t_end / max_t_hm) * hh
            dash_attr = f' stroke-dasharray="{dash_line}"' if dash_line else ""
            s.append(f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x_end:.1f}" y2="{y_end:.1f}" stroke="{col_line}" stroke-width="2.2"{dash_attr}/>')

        for r in range(n_sh):
            tx = sx0 + (r + 0.5) * cw
            s.append(f'<text x="{tx:.1f}" y="{hy + hh + 14}" text-anchor="middle" class="tick">{r}</text>')
        if sub_i == 0:
            for tv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
                ty = hy + hh - (tv / max_t_hm) * hh
                s.append(f'<text x="{sx0 - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{tv:.1f}</text>')
            s.append(f'<text x="{px + 15}" y="{hy + hh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 15} {hy + hh / 2:.1f})" class="axis-label">Time t</text>')

        s.append(f'<text x="{sx0 + hw / 2:.1f}" y="{hy + hh + 29}" text-anchor="middle" class="axis-label">Manhattan Shell r</text>')
        s.append(
            f'<text x="{sx0 + hw / 2:.1f}" y="{hy + hh + 44}" text-anchor="middle" class="tick">'
            f'v_LR={v_lr:.2f}, v_R={v_rip:.2f} ({100 * v_rip / v_lr:.0f}%)</text>'
        )

    # Colorbar & line legend for Panel A
    cb_x = px + 486
    cb_y, cb_h = py + 52, 222
    for b in range(40):
        frac = b / 39.0
        col = inferno_like(frac)
        by = cb_y + cb_h - (b + 1) * (cb_h / 40.0)
        s.append(f'<rect x="{cb_x}" y="{by:.1f}" width="12" height="{cb_h / 40.0 + 0.5:.1f}" fill="{col}"/>')
    s.append(f'<text x="{cb_x + 6}" y="{cb_y - 6}" text-anchor="middle" class="tick">Well</text>')
    s.append(f'<text x="{cb_x + 15}" y="{cb_y + 8}" class="tick">Max</text>')
    s.append(f'<text x="{cb_x + 15}" y="{cb_y + cb_h}" class="tick">0</text>')
    s.append(f'<line x1="{px + 18}" y1="{py + ph - 12}" x2="{px + 38}" y2="{py + ph - 12}" stroke="#475569" stroke-width="2" stroke-dasharray="4,2"/>')
    s.append(f'<text x="{px + 42}" y="{py + ph - 8}" class="tick">White dashed: v_LR cone</text>')
    s.append(f'<line x1="{px + 205}" y1="{py + ph - 12}" x2="{px + 225}" y2="{py + ph - 12}" stroke="#0284c7" stroke-width="2.2"/>')
    s.append(f'<text x="{px + 229}" y="{py + ph - 8}" class="tick">Cyan solid: v_ripple curvature wavefront</text>')

    # Helper to extract regime rows sorted by t
    def get_series(regime: str) -> list[dict[str, float]]:
        out = []
        for r in sep_rows:
            if r["regime"] == regime:
                out.append({k: float(v) for k, v in r.items() if k != "regime"})
        out.sort(key=lambda d: d["t"])
        return out

    nc_sep = get_series("near_critical")
    pm_sep = get_series("paramagnetic")
    t_max = 5.0

    # =========================================================================
    # PANEL B: Two-Body Curvature Interference (top-right)
    # =========================================================================
    qx, qy = 568, 70
    s.append(f'<rect x="{qx}" y="{qy}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{qx + 16}" y="{qy + 24}" class="panel-title">B. Two-Body Forman–Ricci Curvature Collision (δR_mid &amp; δR_ends)</text>')

    bx, by, bw, bh = qx + 58, qy + 44, 444, 252
    s.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#ffffff" stroke="#cbd5e1"/>')

    all_r_vals = (
        [d["delta_R_mid_AB"] for d in nc_sep]
        + [d["delta_R_mid_AB"] for d in pm_sep]
        + [d["delta_R_ends"] for d in nc_sep]
        + [d["delta_R_ends"] for d in pm_sep]
    )
    r_min = min(all_r_vals) * 1.08
    r_max = max(max(all_r_vals) * 1.15, 2.0)

    def map_b(t_v: float, y_v: float) -> tuple[float, float]:
        return bx + (t_v / t_max) * bw, by + bh - ((y_v - r_min) / (r_max - r_min)) * bh

    _, y0_b = map_b(0.0, 0.0)
    s.append(f'<line x1="{bx}" y1="{y0_b:.1f}" x2="{bx + bw}" y2="{y0_b:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3"/>')

    draw_polyline(s, [map_b(d["t"], d["delta_R_ends"]) for d in nc_sep], "#7dd3fc", 1.8, "5,3")
    draw_polyline(s, [map_b(d["t"], d["delta_R_ends"]) for d in pm_sep], "#fca5a5", 1.8, "5,3")
    draw_polyline(s, [map_b(d["t"], d["delta_R_mid_AB"]) for d in nc_sep], "#0284c7", 2.5)
    draw_polyline(s, [map_b(d["t"], d["delta_R_mid_AB"]) for d in pm_sep], "#dc2626", 2.5)

    for tv in [0, 1, 2, 3, 4, 5]:
        tx, _ = map_b(float(tv), 0.0)
        s.append(f'<text x="{tx:.1f}" y="{by + bh + 16}" text-anchor="middle" class="tick">{tv}</text>')
    for k in range(5):
        yv = r_min + (r_max - r_min) * k / 4.0
        _, ty = map_b(0.0, yv)
        s.append(f'<text x="{bx - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    s.append(f'<text x="{bx + bw / 2:.1f}" y="{by + bh + 34}" text-anchor="middle" class="axis-label">Time t</text>')
    s.append(f'<text x="{qx + 18}" y="{by + bh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {qx + 18} {by + bh / 2:.1f})" class="axis-label">Forman–Ricci Curvature Shift δR</text>')

    # Legend inside Panel B bottom-right
    lx, ly = bx + 205, by + bh - 56
    s.append(f'<rect x="{lx}" y="{ly}" width="232" height="50" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    s.append(f'<line x1="{lx + 8}" y1="{ly + 14}" x2="{lx + 28}" y2="{ly + 14}" stroke="#0284c7" stroke-width="2.5"/>')
    s.append(f'<text x="{lx + 34}" y="{ly + 18}" class="tick">Near-Crit δR_mid (min -9.59 @ t=1.1)</text>')
    s.append(f'<line x1="{lx + 8}" y1="{ly + 29}" x2="{lx + 28}" y2="{ly + 29}" stroke="#dc2626" stroke-width="2.5"/>')
    s.append(f'<text x="{lx + 34}" y="{ly + 33}" class="tick">Paramag δR_mid (min -18.02 @ t=1.35)</text>')
    s.append(f'<line x1="{lx + 8}" y1="{ly + 43}" x2="{lx + 28}" y2="{ly + 43}" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    s.append(f'<text x="{lx + 34}" y="{ly + 46}" class="tick">Dashed: source corners δR_ends(t)</text>')

    # =========================================================================
    # PANEL C: Emergent Metric Distance Shift (bottom-left)
    # =========================================================================
    cx, cy = 28, 442
    s.append(f'<rect x="{cx}" y="{cy}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{cx + 16}" y="{cy + 24}" class="panel-title">C. Emergent Distance Contraction δd(x_A, x_B; t)</text>')

    dx, dy, dw, dh = cx + 58, cy + 44, 444, 252
    s.append(f'<rect x="{dx}" y="{dy}" width="{dw}" height="{dh}" fill="#ffffff" stroke="#cbd5e1"/>')

    all_d_vals = (
        [d["delta_d_MI"] for d in nc_sep]
        + [d["delta_d_MI"] for d in pm_sep]
        + [d["delta_d_path_vac"] for d in nc_sep]
        + [d["delta_d_path_vac"] for d in pm_sep]
    )
    d_min = min(all_d_vals) * 1.08
    d_max = max(max(all_d_vals) * 1.15, 2.0)

    def map_c(t_v: float, y_v: float) -> tuple[float, float]:
        return dx + (t_v / t_max) * dw, dy + dh - ((y_v - d_min) / (d_max - d_min)) * dh

    _, y0_c = map_c(0.0, 0.0)
    s.append(f'<line x1="{dx}" y1="{y0_c:.1f}" x2="{dx + dw}" y2="{y0_c:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3"/>')

    draw_polyline(s, [map_c(d["t"], d["delta_d_path_vac"]) for d in nc_sep], "#0284c7", 1.9, "5,3")
    draw_polyline(s, [map_c(d["t"], d["delta_d_path_vac"]) for d in pm_sep], "#dc2626", 1.9, "5,3")
    draw_polyline(s, [map_c(d["t"], d["delta_d_MI"]) for d in nc_sep], "#0284c7", 2.6)
    draw_polyline(s, [map_c(d["t"], d["delta_d_MI"]) for d in pm_sep], "#dc2626", 2.6)

    for tv in [0, 1, 2, 3, 4, 5]:
        tx, _ = map_c(float(tv), 0.0)
        s.append(f'<text x="{tx:.1f}" y="{dy + dh + 16}" text-anchor="middle" class="tick">{tv}</text>')
    for k in range(5):
        yv = d_min + (d_max - d_min) * k / 4.0
        _, ty = map_c(0.0, yv)
        s.append(f'<text x="{dx - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    s.append(f'<text x="{dx + dw / 2:.1f}" y="{dy + dh + 34}" text-anchor="middle" class="axis-label">Time t</text>')
    s.append(f'<text x="{cx + 18}" y="{dy + dh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {cx + 18} {dy + dh / 2:.1f})" class="axis-label">Emergent Distance Shift δd</text>')

    lx_c, ly_c = dx + 12, dy + dh - 64
    s.append(f'<rect x="{lx_c}" y="{ly_c}" width="252" height="56" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    s.append(f'<line x1="{lx_c + 8}" y1="{ly_c + 14}" x2="{lx_c + 28}" y2="{ly_c + 14}" stroke="#0284c7" stroke-width="2.6"/>')
    s.append(f'<text x="{lx_c + 34}" y="{ly_c + 18}" class="tick">Near-Crit δd_MI (min -3.34)</text>')
    s.append(f'<line x1="{lx_c + 8}" y1="{ly_c + 29}" x2="{lx_c + 28}" y2="{ly_c + 29}" stroke="#dc2626" stroke-width="2.6"/>')
    s.append(f'<text x="{lx_c + 34}" y="{ly_c + 33}" class="tick">Paramag δd_MI (min -7.36)</text>')
    s.append(f'<line x1="{lx_c + 8}" y1="{ly_c + 44}" x2="{lx_c + 28}" y2="{ly_c + 44}" stroke="#475569" stroke-width="1.9" stroke-dasharray="5,3"/>')
    s.append(f'<text x="{lx_c + 34}" y="{ly_c + 48}" class="tick">Dashed: geodesic path shift δd_path</text>')

    # =========================================================================
    # PANEL D: Entanglement-Mediated Attraction (bottom-right)
    # =========================================================================
    ex, ey = 568, 442
    s.append(f'<rect x="{ex}" y="{ey}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{ex + 16}" y="{ey + 24}" class="panel-title">D. Two-Body Attraction: Centroid Pull ΔD_com &amp; Midpoint Energy Excess</text>')

    fx, fy, fw, fh = ex + 58, ey + 44, 404, 252
    s.append(f'<rect x="{fx}" y="{fy}" width="{fw}" height="{fh}" fill="#ffffff" stroke="#cbd5e1"/>')

    dd_vals = [d["delta_D_com_int"] for d in nc_sep] + [d["delta_D_com_int"] for d in pm_sep]
    dd_min = min(dd_vals) * 1.12
    dd_max = max(max(dd_vals) * 1.15, 0.6)

    em_vals = [d["delta_E_mid_int"] for d in nc_sep] + [d["delta_E_mid_int"] for d in pm_sep]
    em_min = min(min(em_vals) * 1.15, -1.5)
    em_max = max(em_vals) * 1.12

    def map_d_left(t_v: float, y_v: float) -> tuple[float, float]:
        return fx + (t_v / t_max) * fw, fy + fh - ((y_v - dd_min) / (dd_max - dd_min)) * fh

    def map_d_right(t_v: float, y_v: float) -> tuple[float, float]:
        return fx + (t_v / t_max) * fw, fy + fh - ((y_v - em_min) / (em_max - em_min)) * fh

    _, y0_d = map_d_left(0.0, 0.0)
    s.append(f'<line x1="{fx}" y1="{y0_d:.1f}" x2="{fx + fw}" y2="{y0_d:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3"/>')

    draw_polyline(s, [map_d_right(d["t"], d["delta_E_mid_int"]) for d in nc_sep], "#0284c7", 1.8, "5,3")
    draw_polyline(s, [map_d_right(d["t"], d["delta_E_mid_int"]) for d in pm_sep], "#dc2626", 1.8, "5,3")
    draw_polyline(s, [map_d_left(d["t"], d["delta_D_com_int"]) for d in nc_sep], "#0284c7", 2.6)
    draw_polyline(s, [map_d_left(d["t"], d["delta_D_com_int"]) for d in pm_sep], "#dc2626", 2.6)

    for tv in [0, 1, 2, 3, 4, 5]:
        tx, _ = map_d_left(float(tv), 0.0)
        s.append(f'<text x="{tx:.1f}" y="{fy + fh + 16}" text-anchor="middle" class="tick">{tv}</text>')
    for k in range(5):
        yv_l = dd_min + (dd_max - dd_min) * k / 4.0
        _, ty = map_d_left(0.0, yv_l)
        s.append(f'<text x="{fx - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{yv_l:.2f}</text>')
        yv_r = em_min + (em_max - em_min) * k / 4.0
        s.append(f'<text x="{fx + fw + 6}" y="{ty + 3:.1f}" text-anchor="start" class="tick" style="fill:#64748b">{yv_r:.1f}</text>')

    s.append(f'<text x="{fx + fw / 2:.1f}" y="{fy + fh + 34}" text-anchor="middle" class="axis-label">Time t</text>')
    s.append(f'<text x="{ex + 16}" y="{fy + fh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {ex + 16} {fy + fh / 2:.1f})" class="axis-label">Centroid Shift ΔD_com (AB − A − B)</text>')
    s.append(f'<text x="{ex + pw - 14}" y="{fy + fh / 2:.1f}" text-anchor="middle" transform="rotate(90 {ex + pw - 14} {fy + fh / 2:.1f})" class="axis-label" style="fill:#64748b">Midpoint Energy Excess ΔE_mid^int</text>')

    lx_d, ly_d = fx + 10, fy + fh - 64
    s.append(f'<rect x="{lx_d}" y="{ly_d}" width="256" height="56" rx="4" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0"/>')
    s.append(f'<line x1="{lx_d + 8}" y1="{ly_d + 14}" x2="{lx_d + 28}" y2="{ly_d + 14}" stroke="#0284c7" stroke-width="2.6"/>')
    s.append(f'<text x="{lx_d + 34}" y="{ly_d + 18}" class="tick">Near-Crit ΔD_com (min -0.46 @ t=2.65)</text>')
    s.append(f'<line x1="{lx_d + 8}" y1="{ly_d + 29}" x2="{lx_d + 28}" y2="{ly_d + 29}" stroke="#dc2626" stroke-width="2.6"/>')
    s.append(f'<text x="{lx_d + 34}" y="{ly_d + 33}" class="tick">Paramag ΔD_com (min -0.97 @ t=2.30)</text>')
    s.append(f'<line x1="{lx_d + 8}" y1="{ly_d + 44}" x2="{lx_d + 28}" y2="{ly_d + 44}" stroke="#64748b" stroke-width="1.8" stroke-dasharray="5,3"/>')
    s.append(f'<text x="{lx_d + 34}" y="{ly_d + 48}" class="tick">Dashed (right): ΔE_mid^int (&gt;0 = attraction)</text>')

    save_svg_and_png("fig6_twobody_gravity", s)


def main() -> int:
    PLOTS.mkdir(parents=True, exist_ok=True)
    wave_rows = load_csv("twobody_curvature_waves.csv")
    sep_rows = load_csv("twobody_separation.csv")
    make_fig6(wave_rows, sep_rows)
    print("Generated", PLOTS / "fig6_twobody_gravity.svg", "and .png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
