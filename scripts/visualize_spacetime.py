#!/usr/bin/env python3
"""Generate publication-quality SVG/PNG figures and an interactive offline HTML5
3D dashboard from the spacetime/gravity/ether simulation CSVs in results/."""

from __future__ import annotations

import csv
import json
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


def viridis_like(t: float) -> str:
    stops = [
        (0.00, (18, 22, 58)),
        (0.25, (38, 86, 142)),
        (0.50, (32, 148, 140)),
        (0.75, (145, 206, 82)),
        (1.00, (253, 231, 37)),
    ]
    t = max(0.0, min(1.0, t))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            return lerp_color(c0, c1, (t - t0) / (t1 - t0))
    return "rgb(253,231,37)"


def diverging_color(val: float, max_abs: float) -> str:
    if max_abs <= 1e-12:
        return "rgb(220,224,230)"
    t = max(-1.0, min(1.0, val / max_abs))
    if t >= 0:
        return lerp_color((235, 238, 244), (217, 72, 65), t)
    return lerp_color((235, 238, 244), (49, 130, 189), -t)


def svg_header(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<title>{title}</title>',
        '<style>',
        '  text { font-family: "DejaVu Sans", Arial, sans-serif; fill: #1e293b; }',
        '  .title { font-size: 18px; font-weight: 700; }',
        '  .subtitle { font-size: 12px; fill: #475569; }',
        '  .panel-title { font-size: 14px; font-weight: 700; fill: #0f172a; }',
        '  .axis-label { font-size: 12px; font-weight: 600; fill: #334155; }',
        '  .tick { font-size: 10px; fill: #475569; }',
        '  .node-label { font-size: 10px; font-weight: 700; fill: #0f172a; }',
        '</style>',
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


def iso_project(x: float, y: float, z: float, cx: float, cy: float, scale: float) -> tuple[float, float, float]:
    # Nice 3D camera rotation (yaw=36 deg, pitch=22 deg)
    yaw = math.radians(36.0)
    pitch = math.radians(22.0)
    x1 = x * math.cos(yaw) - y * math.sin(yaw)
    y1 = x * math.sin(yaw) + y * math.cos(yaw)
    z1 = z
    y2 = y1 * math.cos(pitch) - z1 * math.sin(pitch)
    z2 = y1 * math.sin(pitch) + z1 * math.cos(pitch)
    return cx + scale * x1, cy - scale * z2, y2


def make_fig1(emb_rows: list[dict[str, str]], edge_rows: list[dict[str, str]]) -> None:
    W, H = 1120, 520
    s = svg_header(W, H, "Emergent 3D Space from Vacuum Entanglement")
    s.append('<text x="32" y="34" class="title">Fig 1. Emergent 3D Space from Bare Vacuum Entanglement (2×2×3 Lattice, N=12)</text>')
    s.append('<text x="32" y="54" class="subtitle">Left: True 3D lattice. Center: 3D MDS reconstruction from d(i,j) = -ln(I(i:j)/I_max) (r = 0.9916, RMSE = 0.077). Right: Mutual information gap &amp; MDS spectrum.</text>')

    nodes = []
    for r in emb_rows:
        nodes.append({
            "id": int(r["node"]),
            "tx": float(r["tx"]) - 0.5,
            "ty": float(r["ty"]) - 0.5,
            "tz": float(r["tz"]) - 1.0,
            "mx": float(r["mx"]) - 0.5,
            "my": float(r["my"]) - 0.5,
            "mz": float(r["mz"]) - 1.0,
            "S": float(r["S_i"]),
            "R": float(r["R_i"]),
        })

    edges = [r for r in edge_rows if int(r["is_emergent_edge"]) == 1]
    imax = max(float(e["I_ij"]) for e in edge_rows)

    for p_idx, (title, cx, key_prefix) in enumerate([
        ("True 2×2×3 Lattice", 205.0, "t"),
        ("Emergent 3D Space (MDS from I(i:j))", 545.0, "m"),
    ]):
        px = 28 + p_idx * 340
        s.append(f'<rect x="{px}" y="72" width="320" height="420" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
        s.append(f'<text x="{px + 16}" y="96" class="panel-title">{title}</text>')

        proj = {}
        for nd in nodes:
            sx, sy, depth = iso_project(nd[f"{key_prefix}x"], nd[f"{key_prefix}y"], nd[f"{key_prefix}z"], cx, 290.0, 95.0)
            proj[nd["id"]] = (sx, sy, depth, nd["S"])

        # Draw edges sorted back to front
        edge_draw = []
        for e in edges:
            i, j = int(e["i"]), int(e["j"])
            x1, y1, d1, _ = proj[i]
            x2, y2, d2, _ = proj[j]
            edge_draw.append(((d1 + d2) * 0.5, x1, y1, x2, y2, float(e["I_ij"]) / imax))
        edge_draw.sort(key=lambda t: t[0])
        for _, x1, y1, x2, y2, rel in edge_draw:
            col = viridis_like(rel)
            sw = 1.8 + 2.4 * rel
            s.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{col}" stroke-width="{sw:.2f}" stroke-opacity="0.88"/>')

        # Draw nodes sorted back to front
        node_draw = [(proj[nd["id"]][2], nd["id"], proj[nd["id"]][0], proj[nd["id"]][1], nd["S"]) for nd in nodes]
        node_draw.sort(key=lambda t: t[0])
        for _, nid, nx, ny, s_val in node_draw:
            rad = 9.0 + 18.0 * s_val
            fill = "#38bdf8" if nid != 4 else "#f59e0b"
            s.append(f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="{rad:.1f}" fill="{fill}" stroke="#0f172a" stroke-width="1.5"/>')
            s.append(f'<text x="{nx:.1f}" y="{ny + 3.5:.1f}" text-anchor="middle" class="node-label">{nid}</text>')

    # Right panel: Distance correlation scatter + variance callout
    rx = 708
    s.append(f'<rect x="{rx}" y="72" width="384" height="420" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{rx + 16}" y="96" class="panel-title">Emergent vs. Euclidean Distance</text>')

    ax_x, ax_y, ax_w, ax_h = rx + 58, 124, 295, 230
    s.append(f'<rect x="{ax_x}" y="{ax_y}" width="{ax_w}" height="{ax_h}" fill="#ffffff" stroke="#cbd5e1"/>')
    max_td = max(float(r["true_dist"]) for r in edge_rows)
    max_ed = max(float(r["d_ij"]) for r in edge_rows)
    for r in edge_rows:
        td = float(r["true_dist"])
        ed = float(r["d_ij"])
        is_lat = int(r["is_lattice_edge"]) == 1
        px = ax_x + 15 + (td / (max_td * 1.08)) * (ax_w - 30)
        py = ax_y + ax_h - 15 - (ed / (max_ed * 1.08)) * (ax_h - 30)
        col = "#0284c7" if is_lat else "#94a3b8"
        rad = 4.5 if is_lat else 3.2
        s.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{rad}" fill="{col}" fill-opacity="0.85"/>')

    # Axis ticks
    for v in [1.0, 1.414, 1.732, 2.0, 2.236]:
        tx = ax_x + 15 + (v / (max_td * 1.08)) * (ax_w - 30)
        s.append(f'<line x1="{tx:.1f}" y1="{ax_y + ax_h}" x2="{tx:.1f}" y2="{ax_y + ax_h + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{tx:.1f}" y="{ax_y + ax_h + 16}" text-anchor="middle" class="tick">{v:.2f}</text>')
    for v in [0.0, 0.5, 1.0, 1.5]:
        ty = ax_y + ax_h - 15 - (v / (max_ed * 1.08)) * (ax_h - 30)
        s.append(f'<line x1="{ax_x - 4}" y1="{ty:.1f}" x2="{ax_x}" y2="{ty:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{ax_x - 8}" y="{ty + 3.5:.1f}" text-anchor="end" class="tick">{v:.1f}</text>')

    s.append(f'<text x="{ax_x + ax_w/2:.1f}" y="{ax_y + ax_h + 34}" text-anchor="middle" class="axis-label">True 3D Euclidean Distance r(i,j)</text>')
    s.append(f'<text x="{rx + 18}" y="{ax_y + ax_h/2:.1f}" text-anchor="middle" transform="rotate(-90 {rx + 18} {ax_y + ax_h/2:.1f})" class="axis-label">Emergent Distance d(i,j)</text>')

    # Legend & MDS Variance bar summary
    s.append(f'<circle cx="{ax_x + 18}" cy="{ax_y + 18}" r="4.5" fill="#0284c7"/>')
    s.append(f'<text x="{ax_x + 28}" y="{ax_y + 22}" class="tick">20 Lattice edges (I/I_max ≥ 0.92)</text>')
    s.append(f'<circle cx="{ax_x + 18}" cy="{ax_y + 36}" r="3.2" fill="#94a3b8"/>')
    s.append(f'<text x="{ax_x + 28}" y="{ax_y + 40}" class="tick">46 Non-nearest pairs (I/I_max ≤ 0.56)</text>')

    s.append(f'<text x="{rx + 24}" y="410" class="axis-label">MDS Positive Variance Explained:</text>')
    for idx, (lbl, val, col) in enumerate([("1D", 0.6363, "#64748b"), ("2D", 0.8181, "#0284c7"), ("3D", 1.0000, "#16a34a")]):
        bx = rx + 24 + idx * 116
        s.append(f'<text x="{bx}" y="432" class="tick">{lbl}: {val*100:.1f}%</text>')
        s.append(f'<rect x="{bx}" y="438" width="98" height="14" rx="3" fill="#e2e8f0"/>')
        s.append(f'<rect x="{bx}" y="438" width="{98*val:.1f}" height="14" rx="3" fill="{col}"/>')
    s.append(f'<text x="{rx + 24}" y="474" class="tick">0/66 topology mismatches | Pearson r = 0.9916</text>')

    save_svg_and_png("fig1_emergent_3d_space", s)


def make_fig2(resp_rows: list[dict[str, str]], field_rows: list[dict[str, str]]) -> None:
    W, H = 1040, 480
    s = svg_header(W, H, "Emergent Gravity: Entanglement &amp; Ricci Curvature Response")
    s.append('<text x="28" y="34" class="title">Fig 2. Emergent Gravity Backreaction on the 3D Qubit Lattice (x₀ = node 4)</text>')
    s.append('<text x="28" y="54" class="subtitle">Local excitation e^{-iθY₄} evolved by τ=0.5 under H: vacuum entanglement &amp; Forman–Ricci curvature backreact proportionally to injected energy δE.</text>')

    # Left panel: dS_tot and -dR_tot vs delta_E
    px, py, pw, ph = 32, 74, 470, 376
    s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">A. Global Backreaction vs. Injected Energy δE</text>')

    ax, ay, aw, ah = px + 62, py + 44, 340, 274
    s.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#cbd5e1"/>')
    dEs = [float(r["delta_E"]) for r in resp_rows]
    dSs = [float(r["delta_S_tot"]) for r in resp_rows]
    dRs = [-float(r["delta_R_x0"]) for r in resp_rows]
    max_e = max(dEs)
    max_s = max(dSs) * 1.1
    min_r, max_r = min(dRs), max(dRs)
    span_r = max(max_r - min_r, 1e-6) * 1.15

    pts_s = []
    pts_r = []
    for e, ds, dr in zip(dEs, dSs, dRs):
        x = ax + (e / max_e) * aw
        ys = ay + ah - (ds / max_s) * ah
        yr = ay + ah - ((dr - (min_r - 0.05 * span_r)) / span_r) * ah
        pts_s.append((x, ys))
        pts_r.append((x, yr))

    s.append('<polyline fill="none" stroke="#0284c7" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_s) + '"/>')
    s.append('<polyline fill="none" stroke="#dc2626" stroke-width="2.5" stroke-dasharray="6,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_r) + '"/>')
    for x, ys in pts_s:
        s.append(f'<circle cx="{x:.1f}" cy="{ys:.1f}" r="3.6" fill="#0284c7"/>')
    for x, yr in pts_r:
        s.append(f'<rect x="{x - 3:.1f}" y="{yr - 3:.1f}" width="6" height="6" fill="#dc2626"/>')

    for k in range(5):
        ev = max_e * k / 4.0
        tx = ax + (ev / max_e) * aw
        s.append(f'<text x="{tx:.1f}" y="{ay + ah + 16}" text-anchor="middle" class="tick">{ev:.1f}</text>')
        sv = max_s * k / 4.0
        ty = ay + ah - (sv / max_s) * ah
        s.append(f'<text x="{ax - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{sv:.2f}</text>')
        rv = (min_r - 0.05 * span_r) + span_r * k / 4.0
        s.append(f'<text x="{ax + aw + 6}" y="{ty + 3:.1f}" text-anchor="start" class="tick" style="fill:#dc2626">{rv:.1f}</text>')

    s.append(f'<text x="{ax + aw/2:.1f}" y="{ay + ah + 36}" text-anchor="middle" class="axis-label">Injected Energy δE</text>')
    s.append(f'<text x="{px + 18}" y="{ay + ah/2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {ay + ah/2:.1f})" class="axis-label" style="fill:#0284c7">Total Entanglement Shift δS_tot</text>')
    s.append(f'<text x="{px + pw - 16}" y="{ay + ah/2:.1f}" text-anchor="middle" transform="rotate(90 {px + pw - 16} {ay + ah/2:.1f})" class="axis-label" style="fill:#dc2626">Curvature Well -δR(x₀)</text>')
    s.append(f'<line x1="{ax + 12}" y1="{ay + 18}" x2="{ax + 34}" y2="{ay + 18}" stroke="#0284c7" stroke-width="2.5"/>')
    s.append(f'<text x="{ax + 40}" y="{ay + 22}" class="tick">δS_tot (entanglement)</text>')
    s.append(f'<line x1="{ax + 12}" y1="{ay + 36}" x2="{ax + 34}" y2="{ay + 36}" stroke="#dc2626" stroke-width="2.5" stroke-dasharray="6,3"/>')
    s.append(f'<text x="{ax + 40}" y="{ay + 40}" class="tick">-δR(x₀) (Ricci well)</text>')

    # Right panel: Spatial profile vs r_from_x0
    qx = 532
    s.append(f'<rect x="{qx}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{qx + 16}" y="{py + 24}" class="panel-title">B. Spatial Decay of Backreaction vs. 3D Distance r(i, x₀)</text>')

    bx, by, bw, bh = qx + 62, py + 44, 340, 274
    s.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#ffffff" stroke="#cbd5e1"/>')
    rs = [float(r["r_from_x0"]) for r in field_rows]
    ds_i = [float(r["delta_S_i"]) for r in field_rows]
    dr_i = [float(r["delta_R_i"]) for r in field_rows]
    dd_i = [float(r["delta_d_mean_i"]) for r in field_rows]
    max_dist = max(rs) * 1.1

    # Aggregate by unique radial shell
    shells = {}
    for r, ds, dr, dd in zip(rs, ds_i, dr_i, dd_i):
        key = round(r, 3)
        shells.setdefault(key, []).append((ds, dr, dd))
    sorted_r = sorted(shells.keys())

    # Plot shells for dS_i (blue) and -dd_i (green) and dR_i (red)
    max_ds_shell = max(ds_i) * 1.15
    min_dr_shell = min(dr_i) * 1.15
    max_dr_shell = max(max(dr_i) * 1.3, 1.0)
    span_dr = max_dr_shell - min_dr_shell

    pts_ds_sh = []
    pts_dr_sh = []
    for r_val in sorted_r:
        vals = shells[r_val]
        avg_ds = sum(v[0] for v in vals) / len(vals)
        avg_dr = sum(v[1] for v in vals) / len(vals)
        x = bx + 15 + (r_val / max_dist) * (bw - 30)
        y1 = by + bh - (avg_ds / max_ds_shell) * bh
        y2 = by + bh - ((avg_dr - min_dr_shell) / span_dr) * bh
        pts_ds_sh.append((x, y1))
        pts_dr_sh.append((x, y2))

    # Zero line for dR
    y_zero = by + bh - ((0.0 - min_dr_shell) / span_dr) * bh
    s.append(f'<line x1="{bx}" y1="{y_zero:.1f}" x2="{bx + bw}" y2="{y_zero:.1f}" stroke="#cbd5e1" stroke-dasharray="3,3"/>')
    s.append('<polyline fill="none" stroke="#0284c7" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_ds_sh) + '"/>')
    s.append('<polyline fill="none" stroke="#dc2626" stroke-width="2.5" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_dr_sh) + '"/>')

    for r, ds, dr in zip(rs, ds_i, dr_i):
        x = bx + 15 + (r / max_dist) * (bw - 30)
        y1 = by + bh - (ds / max_ds_shell) * bh
        y2 = by + bh - ((dr - min_dr_shell) / span_dr) * bh
        s.append(f'<circle cx="{x:.1f}" cy="{y1:.1f}" r="4" fill="#0284c7" fill-opacity="0.8"/>')
        s.append(f'<rect x="{x - 3.5:.1f}" y="{y2 - 3.5:.1f}" width="7" height="7" fill="#dc2626" fill-opacity="0.8"/>')

    for rv in [0.0, 1.0, 1.414, 1.732]:
        tx = bx + 15 + (rv / max_dist) * (bw - 30)
        s.append(f'<text x="{tx:.1f}" y="{by + bh + 16}" text-anchor="middle" class="tick">{rv:.2f}</text>')
    for k in range(5):
        ty = by + bh - bh * k / 4.0
        sv = max_ds_shell * k / 4.0
        rv = min_dr_shell + span_dr * k / 4.0
        s.append(f'<text x="{bx - 6}" y="{ty + 3:.1f}" text-anchor="end" class="tick">{sv:.2f}</text>')
        s.append(f'<text x="{bx + bw + 6}" y="{ty + 3:.1f}" text-anchor="start" class="tick" style="fill:#dc2626">{rv:.1f}</text>')

    s.append(f'<text x="{bx + bw/2:.1f}" y="{by + bh + 36}" text-anchor="middle" class="axis-label">3D Lattice Distance r(i, x₀)</text>')
    s.append(f'<text x="{qx + 18}" y="{by + bh/2:.1f}" text-anchor="middle" transform="rotate(-90 {qx + 18} {by + bh/2:.1f})" class="axis-label" style="fill:#0284c7">Local Entropy Shift δS_i</text>')
    s.append(f'<text x="{qx + pw - 14}" y="{by + bh/2:.1f}" text-anchor="middle" transform="rotate(90 {qx + pw - 14} {by + bh/2:.1f})" class="axis-label" style="fill:#dc2626">Ricci Shift δR_i</text>')
    s.append(f'<circle cx="{bx + 18}" cy="{by + bh - 40}" r="4" fill="#0284c7"/>')
    s.append(f'<text x="{bx + 28}" y="{by + bh - 36}" class="tick">δS_i (decays w/ r)</text>')
    s.append(f'<rect x="{bx + 14.5}" y="{by + bh - 24.5}" width="7" height="7" fill="#dc2626"/>')
    s.append(f'<text x="{bx + 28}" y="{by + bh - 18}" class="tick">δR_i (curvature well)</text>')

    save_svg_and_png("fig2_emergent_gravity", s)


def make_fig3(lc_rows: list[dict[str, str]], v_lr: float) -> None:
    W, H = 1040, 480
    s = svg_header(W, H, "Quantum Ether Light Cone (N=14)")
    s.append('<text x="28" y="34" class="title">Fig 3. Emergent Causality &amp; Light Cone in the Qubit Ether (N=14 Chain, D=16,384)</text>')
    s.append(f'<text x="28" y="54" class="subtitle">Real-time Krylov evolution of Z₆|ψ₀⟩ (t ∈ [0, 5.0], norm drift ≤ 7.3×10⁻¹⁵). Dashed white line: emergent Lieb–Robinson cone v_LR ≈ {v_lr:.2f} sites/time.</text>')

    times = sorted({float(r["t"]) for r in lc_rows})
    sites = sorted({int(r["site"]) for r in lc_rows})
    nt, nx = len(times), len(sites)
    grid_x = {(round(float(r["t"]), 4), int(r["site"])): float(r["delta_X"]) for r in lc_rows}
    grid_s = {(round(float(r["t"]), 4), int(r["site"])): float(r["delta_S"]) for r in lc_rows}
    max_dx = max(grid_x.values())
    max_ds = max(max(abs(v) for v in grid_s.values()), 1e-6)

    for p_idx, (title, grid, is_div, max_v) in enumerate([
        ("A. Signal Propagation |⟨X_j(t)⟩ - ⟨X_j⟩₀|", grid_x, False, max_dx),
        ("B. Entanglement Wake δS_j(t)", grid_s, True, max_ds),
    ]):
        px = 28 + p_idx * 500
        py, pw, ph = 74, 480, 380
        s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
        s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">{title}</text>')

        hx, hy, hw, hh = px + 56, py + 42, 360, 286
        cw, ch = hw / nx, hh / nt
        for ti, tv in enumerate(times):
            for si, sv in enumerate(sites):
                val = grid[(round(tv, 4), sv)]
                col = diverging_color(val, max_v) if is_div else viridis_like(val / max_v)
                rx = hx + si * cw
                ry = hy + hh - (ti + 1) * ch
                s.append(f'<rect x="{rx:.2f}" y="{ry:.2f}" width="{cw + 0.3:.2f}" height="{ch + 0.3:.2f}" fill="{col}"/>')

        s.append(f'<rect x="{hx}" y="{hy}" width="{hw}" height="{hh}" fill="none" stroke="#334155" stroke-width="1"/>')

        # Light cone lines from site 6
        x0_px = hx + 6.5 * cw
        y0_px = hy + hh - 0.5 * ch
        for sign in (-1.0, 1.0):
            t_end = min(times[-1], (6.5 / v_lr) if sign < 0 else (7.5 / v_lr))
            x_end = x0_px + sign * v_lr * t_end * cw
            y_end = y0_px - t_end * (hh / times[-1])
            s.append(f'<line x1="{x0_px:.1f}" y1="{y0_px:.1f}" x2="{x_end:.1f}" y2="{y_end:.1f}" stroke="#ffffff" stroke-width="2" stroke-dasharray="5,4"/>')

        for j in range(0, nx, 2):
            cx = hx + (j + 0.5) * cw
            s.append(f'<text x="{cx:.1f}" y="{hy + hh + 15}" text-anchor="middle" class="tick">{j}</text>')
        for tv in [0, 1, 2, 3, 4, 5]:
            cy = hy + hh - (tv / times[-1]) * hh
            s.append(f'<text x="{hx - 6}" y="{cy + 3:.1f}" text-anchor="end" class="tick">{tv}</text>')
        s.append(f'<text x="{hx + hw/2:.1f}" y="{hy + hh + 34}" text-anchor="middle" class="axis-label">Qubit Site j</text>')
        s.append(f'<text x="{px + 18}" y="{hy + hh/2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {hy + hh/2:.1f})" class="axis-label">Time t</text>')

        # Colorbar
        cb_x = hx + hw + 14
        for b in range(40):
            frac = b / 39.0
            col = diverging_color((2 * frac - 1) * max_v, max_v) if is_div else viridis_like(frac)
            by = hy + hh - (b + 1) * (hh / 40.0)
            s.append(f'<rect x="{cb_x}" y="{by:.1f}" width="14" height="{hh/40.0 + 0.5:.1f}" fill="{col}"/>')
        s.append(f'<text x="{cb_x + 18}" y="{hy + 8}" class="tick">{max_v:.2f}</text>')
        s.append(f'<text x="{cb_x + 18}" y="{hy + hh}" class="tick">{-max_v if is_div else 0:.2f}</text>')

    save_svg_and_png("fig3_ether_lightcone", s)


def make_fig4(tc_rows: list[dict[str, str]]) -> None:
    W, H = 1040, 440
    s = svg_header(W, H, "Toric Code Qubit Ether &amp; Emergent Gauge Defects")
    s.append('<text x="28" y="34" class="title">Fig 4. Emergent Gauge Defects ("Whirls of Ether") on 2×3 Toric Code (N=12 Edge Qubits)</text>')
    s.append('<text x="28" y="54" class="subtitle">Perturbed vacuum H = -∑A_v - ∑B_p - 0.15∑(X_e+Z_e) (E₀ = -12.21). Left: Electric e-anyon pair via Z₀ (δE = 3.97). Right: Magnetic m-anyon pair via X₀ (δE = 3.95).</text>')

    for p_idx, (sector, title) in enumerate([
        ("e_pair", "A. Electric Charge Pair (Z₀ → Flipped Stars A_v)"),
        ("m_pair", "B. Magnetic Flux Pair (X₀ → Flipped Plaquettes B_p)"),
    ]):
        px = 28 + p_idx * 500
        py, pw, ph = 74, 480, 340
        s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
        s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">{title}</text>')

        sec_rows = [r for r in tc_rows if r["sector"] == sector]
        stars = {(int(r["r_or_edge"]), int(r["c_or_kind"])): float(r["val_exc"]) for r in sec_rows if r["op_type"] == "A_v"}
        plaqs = {(int(r["r_or_edge"]), int(r["c_or_kind"])): float(r["val_exc"]) for r in sec_rows if r["op_type"] == "B_p"}
        edges_ds = {int(r["r_or_edge"]): float(r["delta"]) for r in sec_rows if r["op_type"] == "S_edge"}
        max_abs_ds = max(max(abs(v) for v in edges_ds.values()), 1e-4)

        gx, gy = px + 95, py + 76
        dx, dy = 115, 95
        # Plaquettes (colored squares)
        for r in range(2):
            for c in range(3):
                bval = plaqs[(r, c)]
                col = "#fee2e2" if bval < 0 else "#e0f2fe"
                stroke = "#dc2626" if bval < 0 else "#94a3b8"
                x0 = gx + c * dx
                y0 = gy + r * dy
                s.append(f'<rect x="{x0}" y="{y0}" width="{dx}" height="{dy}" fill="{col}" stroke="{stroke}" stroke-dasharray="3,3"/>')
                s.append(f'<text x="{x0 + dx/2:.1f}" y="{y0 + dy/2 + 4:.1f}" text-anchor="middle" class="tick">B={bval:+.2f}</text>')

        # Edges (colored by dS_e)
        for r in range(2):
            for c in range(3):
                he = r * 3 + c
                ve = 6 + r * 3 + c
                x0, y0 = gx + c * dx, gy + r * dy
                # Horizontal
                col_h = diverging_color(edges_ds[he], max_abs_ds)
                w_h = 8.0 if he == 0 else 5.0
                s.append(f'<line x1="{x0}" y1="{y0}" x2="{x0 + dx}" y2="{y0}" stroke="{col_h}" stroke-width="{w_h}"/>')
                if he == 0:
                    s.append(f'<text x="{x0 + dx/2:.1f}" y="{y0 - 8}" text-anchor="middle" class="node-label" style="fill:#b91c1c">e₀ (op)</text>')
                # Vertical
                col_v = diverging_color(edges_ds[ve], max_abs_ds)
                s.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0 + dy}" stroke="{col_v}" stroke-width="5.0"/>')

        # Vertices (circles colored by A_v)
        for r in range(2):
            for c in range(3):
                aval = stars[(r, c)]
                vx, vy = gx + c * dx, gy + r * dy
                fill = "#ef4444" if aval < 0 else "#10b981"
                s.append(f'<circle cx="{vx}" cy="{vy}" r="14" fill="{fill}" stroke="#0f172a" stroke-width="1.5"/>')
                s.append(f'<text x="{vx}" y="{vy + 3.5}" text-anchor="middle" class="tick" style="fill:#ffffff;font-weight:700">{aval:+.2f}</text>')

        s.append(f'<text x="{px + 18}" y="{py + ph - 16}" class="tick">Vertices ⟨A_v⟩: green ≈ +1, red ≈ -1 (e) | Plaquettes ⟨B_p⟩: blue ≈ +1, red ≈ -1 (m)</text>')

    save_svg_and_png("fig4_toric_ether", s)


def make_dashboard(
    emb_rows: list[dict[str, str]],
    edge_rows: list[dict[str, str]],
    resp_rows: list[dict[str, str]],
    field_rows: list[dict[str, str]],
    lc_rows: list[dict[str, str]],
    tc_rows: list[dict[str, str]],
) -> None:
    payload = {
        "nodes": [
            {
                "id": int(r["node"]),
                "tx": float(r["tx"]) - 0.5,
                "ty": float(r["ty"]) - 0.5,
                "tz": float(r["tz"]) - 1.0,
                "mx": float(r["mx"]) - 0.5,
                "my": float(r["my"]) - 0.5,
                "mz": float(r["mz"]) - 1.0,
                "S": float(r["S_i"]),
                "R": float(r["R_i"]),
            }
            for r in emb_rows
        ],
        "edges": [
            {
                "i": int(r["i"]),
                "j": int(r["j"]),
                "I": float(r["I_ij"]),
                "d": float(r["d_ij"]),
                "active": int(r["is_emergent_edge"]),
            }
            for r in edge_rows
            if int(r["is_emergent_edge"]) == 1
        ],
        "field": [
            {
                "node": int(r["node"]),
                "r": float(r["r_from_x0"]),
                "dS": float(r["delta_S_i"]),
                "dR": float(r["delta_R_i"]),
                "dd": float(r["delta_d_mean_i"]),
            }
            for r in field_rows
        ],
        "gravity_curve": [
            {
                "dE": float(r["delta_E"]),
                "dS": float(r["delta_S_tot"]),
                "dR": float(r["delta_R_x0"]),
            }
            for r in resp_rows
        ],
        "lightcone": [
            {
                "t": float(r["t"]),
                "site": int(r["site"]),
                "dX": float(r["delta_X"]),
                "dS": float(r["delta_S"]),
            }
            for r in lc_rows
        ],
    }

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<title>Hilbert-Space 3D Spacetime &amp; Qubit Ether Explorer</title>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif; background: #0b1120; color: #e2e8f0; margin: 0; padding: 20px; }}
  h1 {{ margin: 0 0 6px; font-size: 22px; color: #f8fafc; }}
  p.sub {{ margin: 0 0 18px; color: #94a3b8; font-size: 13px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr)); gap: 16px; }}
  .card {{ background: #111827; border: 1px solid #1e293b; border-radius: 10px; padding: 14px; }}
  .card h2 {{ margin: 0 0 8px; font-size: 15px; color: #38bdf8; }}
  canvas {{ width: 100%; height: 340px; background: #0f172a; border-radius: 8px; display: block; }}
  .controls {{ display: flex; gap: 10px; align-items: center; margin-top: 8px; font-size: 12px; color: #cbd5e1; flex-wrap: wrap; }}
  button, input[type=range] {{ accent-color: #38bdf8; }}
  button {{ background: #1e293b; color: #f8fafc; border: 1px solid #334155; border-radius: 6px; padding: 5px 10px; cursor: pointer; }}
  button.active {{ background: #0284c7; border-color: #38bdf8; }}
</style>
</head>
<body>
<h1>Hilbert-Space Fundamentalism: 3D Emergent Spacetime, Gravity &amp; Qubit Ether</h1>
<p class="sub">Interactive visualization of C++20 Krylov/Lanczos simulations (N=12–14, D=4,096–16,384). Drag the 3D canvas to rotate the emergent entanglement geometry.</p>

<div class="grid">
  <div class="card">
    <h2>1. Interactive 3D Emergent Space &amp; Gravity Well (2×2×3, N=12)</h2>
    <canvas id="c3d" width="560" height="360"></canvas>
    <div class="controls">
      <button id="btnMds" class="active">MDS Emergent Coords</button>
      <button id="btnTrue">True Lattice Coords</button>
      <button id="btnGrav">Toggle Mass Perturbation (x₀=4)</button>
      <span id="info3d">Mode: Vacuum (r = 0.9916)</span>
    </div>
  </div>

  <div class="card">
    <h2>2. Quantum Ether Light-Cone Wavefront (N=14 Chain)</h2>
    <canvas id="cLc" width="560" height="360"></canvas>
    <div class="controls">
      <label>Time t: <input id="tSlider" type="range" min="0" max="50" value="15"/></label>
      <span id="tLabel">t = 1.5</span>
      <button id="btnPlay">Play</button>
    </div>
  </div>

  <div class="card">
    <h2>3. Emergent Gravity Curve: δS_tot &amp; -δR(x₀) vs δE</h2>
    <canvas id="cGrav" width="560" height="320"></canvas>
  </div>

  <div class="card">
    <h2>4. Radial Backreaction Profile vs 3D Distance r(i, x₀)</h2>
    <canvas id="cRad" width="560" height="320"></canvas>
  </div>
</div>

<script>
const DATA = {json.dumps(payload)};

// --- 1. Interactive 3D Canvas ---
const c3d = document.getElementById('c3d');
const ctx3 = c3d.getContext('2d');
let yaw = 0.65, pitch = 0.38, useTrue = false, showGrav = false, dragging = false, lx = 0, ly = 0;

c3d.addEventListener('mousedown', e => {{ dragging = true; lx = e.clientX; ly = e.clientY; }});
window.addEventListener('mouseup', () => dragging = false);
window.addEventListener('mousemove', e => {{
  if (!dragging) return;
  yaw += (e.clientX - lx) * 0.01;
  pitch = Math.max(-1.4, Math.min(1.4, pitch + (e.clientY - ly) * 0.01));
  lx = e.clientX; ly = e.clientY;
  draw3D();
}});

document.getElementById('btnMds').onclick = () => {{ useTrue = false; btnMds.classList.add('active'); btnTrue.classList.remove('active'); draw3D(); }};
document.getElementById('btnTrue').onclick = () => {{ useTrue = true; btnTrue.classList.add('active'); btnMds.classList.remove('active'); draw3D(); }};
document.getElementById('btnGrav').onclick = () => {{
  showGrav = !showGrav;
  btnGrav.classList.toggle('active', showGrav);
  document.getElementById('info3d').textContent = showGrav ? 'Mass θ=π/2 at x₀=4 (δE=7.33, δR(x₀)=-14.58)' : 'Mode: Vacuum (r = 0.9916)';
  draw3D();
}};

function project3D(x, y, z) {{
  const x1 = x * Math.cos(yaw) - y * Math.sin(yaw);
  const y1 = x * Math.sin(yaw) + y * Math.cos(yaw);
  const y2 = y1 * Math.cos(pitch) - z * Math.sin(pitch);
  const z2 = y1 * Math.sin(pitch) + z * Math.cos(pitch);
  return [c3d.width / 2 + 115 * x1, c3d.height / 2 - 115 * z2, y2];
}}

function draw3D() {{
  ctx3.clearRect(0, 0, c3d.width, c3d.height);
  const pts = {{}};
  DATA.nodes.forEach((n, idx) => {{
    const x = useTrue ? n.tx : n.mx;
    const y = useTrue ? n.ty : n.my;
    const z = useTrue ? n.tz : n.mz;
    const f = DATA.field[idx];
    const [sx, sy, depth] = project3D(x, y, z);
    pts[n.id] = {{ sx, sy, depth, S: n.S + (showGrav ? f.dS : 0), dR: f.dR }};
  }});

  const edges = DATA.edges.map(e => ({{
    ...e,
    depth: 0.5 * (pts[e.i].depth + pts[e.j].depth)
  }})).sort((a, b) => a.depth - b.depth);

  for (const e of edges) {{
    const a = pts[e.i], b = pts[e.j];
    ctx3.strokeStyle = 'rgba(56, 189, 248, 0.75)';
    ctx3.lineWidth = 2.5;
    ctx3.beginPath();
    ctx3.moveTo(a.sx, a.sy);
    ctx3.lineTo(b.sx, b.sy);
    ctx3.stroke();
  }}

  const ordered = Object.entries(pts).sort((a, b) => a[1].depth - b[1].depth);
  for (const [id, p] of ordered) {{
    const r = 9 + 20 * p.S;
    ctx3.fillStyle = showGrav ? (p.dR < -1 ? '#ef4444' : '#38bdf8') : (id === '4' ? '#f59e0b' : '#38bdf8');
    ctx3.beginPath();
    ctx3.arc(p.sx, p.sy, r, 0, Math.PI * 2);
    ctx3.fill();
    ctx3.strokeStyle = '#0f172a';
    ctx3.lineWidth = 1.5;
    ctx3.stroke();
    ctx3.fillStyle = '#0f172a';
    ctx3.font = 'bold 11px sans-serif';
    ctx3.textAlign = 'center';
    ctx3.fillText(id, p.sx, p.sy + 4);
  }}
}}
draw3D();

// --- 2. Light-cone wave profile ---
const cLc = document.getElementById('cLc');
const ctxLc = cLc.getContext('2d');
const tSlider = document.getElementById('tSlider');
let playing = false, timer = null;

function drawLC() {{
  const step = parseInt(tSlider.value);
  const t = (step * 0.1).toFixed(1);
  document.getElementById('tLabel').textContent = 't = ' + t;
  const rows = DATA.lightcone.filter(r => Math.abs(r.t - step * 0.1) < 1e-4);
  ctxLc.clearRect(0, 0, cLc.width, cLc.height);
  const pad = 44, w = cLc.width - 2 * pad, h = cLc.height - 2 * pad;
  ctxLc.strokeStyle = '#334155';
  ctxLc.strokeRect(pad, pad, w, h);

  ctxLc.strokeStyle = '#38bdf8';
  ctxLc.lineWidth = 2.5;
  ctxLc.beginPath();
  rows.forEach((r, i) => {{
    const x = pad + (r.site / 13) * w;
    const y = pad + h - Math.min(1, r.dX / 0.75) * h;
    if (i === 0) ctxLc.moveTo(x, y); else ctxLc.lineTo(x, y);
  }});
  ctxLc.stroke();

  ctxLc.strokeStyle = '#f59e0b';
  ctxLc.lineWidth = 2;
  ctxLc.beginPath();
  rows.forEach((r, i) => {{
    const x = pad + (r.site / 13) * w;
    const y = pad + h - Math.min(1, Math.max(0, r.dS) / 0.5) * h;
    if (i === 0) ctxLc.moveTo(x, y); else ctxLc.lineTo(x, y);
  }});
  ctxLc.stroke();

  ctxLc.fillStyle = '#cbd5e1';
  ctxLc.font = '12px sans-serif';
  ctxLc.fillText('Blue: |δ⟨X_j(t)⟩|   Orange: δS_j(t)', pad + 10, pad + 20);
}}
tSlider.oninput = drawLC;
document.getElementById('btnPlay').onclick = () => {{
  playing = !playing;
  btnPlay.textContent = playing ? 'Pause' : 'Play';
  if (playing) {{
    timer = setInterval(() => {{
      tSlider.value = (parseInt(tSlider.value) + 1) % 51;
      drawLC();
    }}, 90);
  }} else clearInterval(timer);
}};
drawLC();

// --- 3 & 4. Gravity & Radial Curves ---
function drawLinePlot(canvasId, xs, ys1, ys2, label1, label2, xLabel) {{
  const c = document.getElementById(canvasId);
  const ctx = c.getContext('2d');
  ctx.clearRect(0, 0, c.width, c.height);
  const pad = 44, w = c.width - 2 * pad, h = c.height - 2 * pad;
  ctx.strokeStyle = '#334155';
  ctx.strokeRect(pad, pad, w, h);
  const maxX = Math.max(...xs) || 1;
  const plotSeries = (ys, col) => {{
    const mn = Math.min(...ys), mx = Math.max(...ys), sp = (mx - mn) || 1;
    ctx.strokeStyle = col; ctx.lineWidth = 2.5; ctx.beginPath();
    xs.forEach((x, i) => {{
      const px = pad + (x / maxX) * w;
      const py = pad + h - ((ys[i] - mn) / sp) * h;
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }});
    ctx.stroke();
    xs.forEach((x, i) => {{
      const px = pad + (x / maxX) * w;
      const py = pad + h - ((ys[i] - mn) / sp) * h;
      ctx.fillStyle = col; ctx.beginPath(); ctx.arc(px, py, 3.5, 0, Math.PI * 2); ctx.fill();
    }});
  }};
  plotSeries(ys1, '#38bdf8');
  plotSeries(ys2, '#ef4444');
  ctx.fillStyle = '#cbd5e1'; ctx.font = '12px sans-serif';
  ctx.fillText('Blue: ' + label1 + '   Red: ' + label2, pad + 10, pad + 20);
  ctx.fillText(xLabel, pad + w / 2 - 40, c.height - 12);
}}

drawLinePlot(
  'cGrav',
  DATA.gravity_curve.map(d => d.dE),
  DATA.gravity_curve.map(d => d.dS),
  DATA.gravity_curve.map(d => -d.dR),
  'δS_tot', '-δR(x₀)', 'Injected Energy δE'
);

const sortedF = [...DATA.field].sort((a, b) => a.r - b.r);
drawLinePlot(
  'cRad',
  sortedF.map(d => d.r),
  sortedF.map(d => d.dS),
  sortedF.map(d => d.dR),
  'δS_i', 'δR_i', 'Distance r(i, x₀)'
);
</script>
</body>
</html>
"""
    (PLOTS / "dashboard.html").write_text(html, encoding="utf-8")


def main() -> int:
    PLOTS.mkdir(parents=True, exist_ok=True)
    emb = load_csv("spacetime_3d_embedding.csv")
    edg = load_csv("spacetime_3d_edges.csv")
    resp = load_csv("spacetime_gravity_response.csv")
    field = load_csv("spacetime_gravity_field.csv")
    lc = load_csv("spacetime_lightcone.csv")
    tc = load_csv("spacetime_toric_ether.csv")

    # Read estimated v_LR from summary if present
    v_lr = 2.54
    sum_path = RESULTS / "spacetime_summary.txt"
    if sum_path.exists():
        for line in sum_path.read_text(encoding="utf-8").splitlines():
            if "v_LR =" in line:
                v_lr = float(line.split("v_LR =")[1].split()[0])

    make_fig1(emb, edg)
    make_fig2(resp, field)
    make_fig3(lc, v_lr)
    make_fig4(tc)
    make_dashboard(emb, edg, resp, field, lc, tc)

    print("Generated plots in", PLOTS)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
