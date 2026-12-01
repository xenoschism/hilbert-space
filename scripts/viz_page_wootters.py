#!/usr/bin/env python3
"""Generate publication-quality SVG and PNG figure (fig7_page_wootters.{svg,png})
from results/page_wootters_evolution.csv and results/page_wootters_arrow.csv
using zero external Python dependencies plus rsvg-convert."""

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


def svg_header(w: int, h: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f"<title>{title}</title>",
        "<style>",
        '  text { font-family: "DejaVu Sans", Arial, sans-serif; fill: #1e293b; }',
        "  .title { font-size: 18px; font-weight: 700; fill: #0f172a; }",
        "  .subtitle { font-size: 11.5px; fill: #475569; }",
        "  .panel-title { font-size: 13.5px; font-weight: 700; fill: #0f172a; }",
        "  .axis-label { font-size: 11.5px; font-weight: 600; fill: #334155; }",
        "  .tick { font-size: 10px; fill: #475569; }",
        "  .legend { font-size: 10px; fill: #1e293b; }",
        "  .annot { font-size: 9.8px; fill: #334155; }",
        "</style>",
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
    ]


def save_svg_and_png(stem: str, lines: list[str]) -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    lines.append("</svg>")
    svg_path = PLOTS / f"{stem}.svg"
    png_path = PLOTS / f"{stem}.png"
    svg_path.write_text("\n".join(lines), encoding="utf-8")
    subprocess.run(
        ["rsvg-convert", "-d", "180", "-p", "180", str(svg_path), "-o", str(png_path)],
        check=True,
    )


def polyline(pts: list[tuple[float, float]], color: str, width: float = 2.3, dash: str = "") -> str:
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    coord_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    return f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{dash_attr} points="{coord_str}"/>'


def make_fig7(evo_rows: list[dict[str, str]], arr_rows: list[dict[str, str]]) -> None:
    W, H = 1140, 840
    s = svg_header(W, H, "Emergent Time and the Arrow of Time (Page-Wootters Mechanism)")

    s.append(
        '<text x="28" y="32" class="title">'
        "Fig 7. Emergent Schrödinger Time &amp; Thermodynamic Arrow from Timeless Wheeler–DeWitt State (N=12, D=4,096)"
        "</text>"
    )
    s.append(
        '<text x="28" y="52" class="subtitle">'
        "4-qubit discrete Salecker–Wigner–Peres clock (d_C=16, δt=0.5) ⊗ 8-qubit System–Memory–Bath: "
        "exact Ĉ|Ψ⟩ = 0 (residual 6.57×10⁻¹⁵), conditioning fidelity 1 - F ≤ 8.9×10⁻¹⁶."
        "</text>"
    )

    def by_regime(reg: str) -> list[dict[str, str]]:
        return sorted([r for r in evo_rows if r["regime"] == reg], key=lambda r: int(r["tick"]))

    def by_boundary(bnd: str) -> list[dict[str, str]]:
        return sorted([r for r in arr_rows if r["boundary"] == bnd], key=lambda r: int(r["tick"]))

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Schrodinger Fidelity & Discrete-Clock Convergence
    # ------------------------------------------------------------------
    px, py, pw, ph = 28, 72, 530, 360
    s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">A. Emergent Schrödinger Fidelity &amp; Clock Convergence</text>')

    ax, ay, aw, ah = px + 60, py + 44, 444, 250
    s.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#cbd5e1"/>')

    # Grid lines
    for yv in [0.6, 0.7, 0.8, 0.9, 1.0]:
        yy = ay + ah - ((yv - 0.55) / 0.48) * ah
        s.append(f'<line x1="{ax}" y1="{yy:.1f}" x2="{ax + aw}" y2="{yy:.1f}" stroke="#f1f5f9"/>')
        s.append(f'<line x1="{ax - 4}" y1="{yy:.1f}" x2="{ax}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{ax - 8}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')

    t_max_a = 4.0
    for tv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        xx = ax + 14 + (tv / t_max_a) * (aw - 28)
        s.append(f'<line x1="{xx:.1f}" y1="{ay + ah}" x2="{xx:.1f}" y2="{ay + ah + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{ay + ah + 16}" text-anchor="middle" class="tick">{tv:.1f}</text>')

    def map_a(t: float, f: float) -> tuple[float, float]:
        x = ax + 14 + (t / t_max_a) * (aw - 28)
        y = ay + ah - ((f - 0.55) / 0.48) * ah
        return x, y

    main_fwd = [r for r in by_regime("main_dC16") if float(r["t"]) <= 4.001]
    c16 = by_regime("conv_dC16")
    c32 = by_regime("conv_dC32")
    c64 = by_regime("conv_dC64")

    series_a = [
        (main_fwd, "fidelity_comm", "#0f172a", 2.8, "", "circle", "Exact PW (d_C=16, N=12): F_comm = 1.000"),
        (c64, "fidelity_bare", "#16a34a", 2.3, "", "circle", "Bare H_SMB (d_C=64, N=12): F_bare(4.0)=0.974"),
        (c32, "fidelity_bare", "#0284c7", 2.3, "6,3", "circle", "Bare H_SMB (d_C=32, N=11): F_bare(4.0)=0.894"),
        (c16, "fidelity_bare", "#d97706", 2.2, "4,3", "square", "Bare H_SMB (d_C=16, N=10): F_bare(4.0)=0.799"),
        (main_fwd, "fidelity_bare", "#dc2626", 2.2, "2,3", "square", "Bare H_SMB (d_C=16, N=12): F_bare(4.0)=0.613"),
    ]

    for rows, col_key, color, sw, dash, marker, _ in series_a:
        pts = [map_a(float(r["t"]), float(r[col_key])) for r in rows]
        s.append(polyline(pts, color, sw, dash))
        for x, y in pts:
            if marker == "circle":
                s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')
            else:
                s.append(f'<rect x="{x - 2.8:.1f}" y="{y - 2.8:.1f}" width="5.6" height="5.6" fill="{color}"/>')

    # Legend inside Panel A bottom-left
    lx, ly = ax + 14, ay + 126
    s.append(f'<rect x="{lx - 6}" y="{ly - 12}" width="268" height="106" rx="5" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    for idx, (_, _, color, sw, dash, _, lbl) in enumerate(series_a):
        yy = ly + idx * 19
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<line x1="{lx}" y1="{yy}" x2="{lx + 22}" y2="{yy}" stroke="{color}" stroke-width="{sw}"{dash_attr}/>')
        s.append(f'<text x="{lx + 28}" y="{yy + 3.5}" class="legend">{lbl}</text>')

    s.append(f'<text x="{ax + aw / 2:.1f}" y="{ay + ah + 36}" text-anchor="middle" class="axis-label">Emergent Clock Time t = k·δt</text>')
    s.append(f'<text x="{px + 18}" y="{ay + ah / 2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {ay + ah / 2:.1f})" class="axis-label">State Fidelity |⟨ψ_cond(t)|e^(-iHt)|ψ(0)⟩|</text>')

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Entanglement Entropy Growth & Arrow of Time
    # ------------------------------------------------------------------
    qx = 582
    s.append(f'<rect x="{qx}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{qx + 16}" y="{py + 24}" class="panel-title">B. Thermodynamic Arrow: Entropy Growth from t=0 Boundary</text>')

    bx, by, bw, bh = qx + 60, py + 44, 444, 250
    s.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#ffffff" stroke="#cbd5e1"/>')

    # Shaded forward arrow (t in [0, 4.0]) vs Janus cyclic return (t in [4.0, 7.5])
    x_half = bx + 14 + (4.0 / 7.5) * (bw - 28)
    s.append(f'<rect x="{bx}" y="{by}" width="{x_half - bx:.1f}" height="{bh}" fill="#ecfeff" fill-opacity="0.45"/>')
    s.append(f'<rect x="{x_half:.1f}" y="{by}" width="{bx + bw - x_half:.1f}" height="{bh}" fill="#fef3c7" fill-opacity="0.35"/>')
    s.append(f'<line x1="{x_half:.1f}" y1="{by}" x2="{x_half:.1f}" y2="{by + bh}" stroke="#64748b" stroke-dasharray="4,3"/>')
    s.append(f'<text x="{(bx + x_half) / 2:.1f}" y="{by + 16}" text-anchor="middle" class="annot" style="fill:#0369a1;font-weight:700">Forward Arrow (t ∈ [0, T/2])</text>')
    s.append(f'<text x="{(x_half + bx + bw) / 2:.1f}" y="{by + 16}" text-anchor="middle" class="annot" style="fill:#b45309;font-weight:700">Cyclic SWP Janus Return</text>')

    max_s = 2.6
    for sv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = by + bh - (sv / max_s) * bh
        s.append(f'<line x1="{bx}" y1="{yy:.1f}" x2="{bx + bw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-opacity="0.6"/>')
        s.append(f'<line x1="{bx - 4}" y1="{yy:.1f}" x2="{bx}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{bx - 8}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{sv:.1f}</text>')

    for tv in [0.0, 1.5, 3.0, 4.0, 5.5, 7.5]:
        xx = bx + 14 + (tv / 7.5) * (bw - 28)
        s.append(f'<line x1="{xx:.1f}" y1="{by + bh}" x2="{xx:.1f}" y2="{by + bh + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{by + bh + 16}" text-anchor="middle" class="tick">{tv:.1f}</text>')

    # 2*ln(2) reference line
    y_2ln2 = by + bh - (2.0 * math.log(2.0) / max_s) * bh
    s.append(f'<line x1="{bx}" y1="{y_2ln2:.1f}" x2="{bx + bw}" y2="{y_2ln2:.1f}" stroke="#94a3b8" stroke-dasharray="3,3"/>')
    s.append(f'<text x="{bx + 8}" y="{y_2ln2 - 5:.1f}" text-anchor="start" class="tick">2 ln 2 = 1.386 (max S_Sys)</text>')

    def map_b(t: float, val: float) -> tuple[float, float]:
        x = bx + 14 + (t / 7.5) * (bw - 28)
        y = by + bh - (val / max_s) * bh
        return x, y

    arr_low = by_boundary("low_entropy")
    arr_eq = by_boundary("equilibrium")
    arr_bare = by_boundary("low_entropy_bare")

    series_b = [
        (arr_low, "S_bath", "#7c3aed", 2.4, "", "Low-Ent S_Bath (PW)"),
        (arr_low, "S_sys", "#0284c7", 2.6, "", "Low-Ent S_Sys (PW)"),
        (arr_bare, "S_sys", "#0d9488", 2.0, "2,3", "Low-Ent S_Sys (Bare H)"),
        (arr_eq, "S_bath", "#64748b", 1.9, "6,3", "Equilibrium S_Bath"),
        (arr_eq, "S_sys", "#94a3b8", 1.9, "4,3", "Equilibrium S_Sys"),
    ]
    for rows, key, col, sw, dash, _ in series_b:
        pts = [map_b(float(r["t"]), float(r[key])) for r in rows]
        s.append(polyline(pts, col, sw, dash))
        if not dash:
            for x, y in pts:
                s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{col}"/>')

    # Legend in Panel B open center-bottom cavity (between t=2.0 and t=5.2, S < 1.0)
    lx_b, ly_b = bx + 146, by + 178
    s.append(f'<rect x="{lx_b - 6}" y="{ly_b - 10}" width="174" height="74" rx="5" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0"/>')
    for idx, (_, _, col, sw, dash, lbl) in enumerate(series_b):
        yy = ly_b + idx * 13.5
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<line x1="{lx_b}" y1="{yy}" x2="{lx_b + 18}" y2="{yy}" stroke="{col}" stroke-width="{sw}"{dash_attr}/>')
        s.append(f'<text x="{lx_b + 24}" y="{yy + 3.2}" class="tick">{lbl}</text>')

    s.append(f'<text x="{bx + bw / 2:.1f}" y="{by + bh + 36}" text-anchor="middle" class="axis-label">Emergent Clock Time t = k·δt</text>')
    s.append(f'<text x="{qx + 18}" y="{by + bh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {qx + 18} {by + bh / 2:.1f})" class="axis-label">Von Neumann Entropy S(t) [nats]</text>')

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Unidirectional Memory Record I(Mem:Sys; t)
    # ------------------------------------------------------------------
    cy_panel = 454
    s.append(f'<rect x="{px}" y="{cy_panel}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{px + 16}" y="{cy_panel + 24}" class="panel-title">C. Unidirectional Memory Recording I(Mem:Sys; t) &amp; Pointer Corr.</text>')

    cx, cy, cw, ch = px + 60, cy_panel + 44, 444, 250
    s.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" fill="#ffffff" stroke="#cbd5e1"/>')
    x_half_c = cx + 14 + (4.0 / 7.5) * (cw - 28)
    s.append(f'<rect x="{cx}" y="{cy}" width="{x_half_c - cx:.1f}" height="{ch}" fill="#ecfdf5" fill-opacity="0.45"/>')
    s.append(f'<line x1="{x_half_c:.1f}" y1="{cy}" x2="{x_half_c:.1f}" y2="{cy + ch}" stroke="#64748b" stroke-dasharray="4,3"/>')

    max_i = 1.95
    for iv in [0.0, 0.3, 0.6, 0.9, 1.2, 1.5, 1.8]:
        yy = cy + ch - (iv / max_i) * ch
        s.append(f'<line x1="{cx}" y1="{yy:.1f}" x2="{cx + cw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-opacity="0.6"/>')
        s.append(f'<line x1="{cx - 4}" y1="{yy:.1f}" x2="{cx}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{cx - 8}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{iv:.1f}</text>')

    for tv in [0.0, 1.5, 3.0, 4.0, 5.5, 7.5]:
        xx = cx + 14 + (tv / 7.5) * (cw - 28)
        s.append(f'<line x1="{xx:.1f}" y1="{cy + ch}" x2="{xx:.1f}" y2="{cy + ch + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{cy + ch + 16}" text-anchor="middle" class="tick">{tv:.1f}</text>')

    y_2ln2_c = cy + ch - (2.0 * math.log(2.0) / max_i) * ch
    s.append(f'<line x1="{cx}" y1="{y_2ln2_c:.1f}" x2="{cx + cw}" y2="{y_2ln2_c:.1f}" stroke="#94a3b8" stroke-dasharray="3,3"/>')
    s.append(f'<text x="{cx + 8}" y="{y_2ln2_c - 4:.1f}" class="tick">2 ln 2 = 1.386 (max 2-qubit MI)</text>')

    def map_c(t: float, val: float) -> tuple[float, float]:
        x = cx + 14 + (t / 7.5) * (cw - 28)
        y = cy + ch - (val / max_i) * ch
        return x, y

    series_c = [
        (arr_low, "I_mem_sys", "#15803d", 2.6, "", "I(Mem:Sys) Low-Ent PW"),
        (arr_bare, "I_mem_sys", "#10b981", 2.1, "3,3", "I(Mem:Sys) Bare H_SMB"),
        (arr_low, "mem_z_corr", "#ea580c", 2.4, "", "⟨Z_S Z_M⟩ Low-Ent PW"),
        (arr_bare, "mem_z_corr", "#f59e0b", 2.0, "3,3", "⟨Z_S Z_M⟩ Bare H_SMB"),
        (arr_eq, "I_mem_sys", "#64748b", 1.8, "6,3", "I(Mem:Sys) Equilibrium"),
        (arr_eq, "mem_z_corr", "#94a3b8", 1.8, "2,3", "⟨Z_S Z_M⟩ Equilibrium"),
    ]
    for rows, key, col, sw, dash, _ in series_c:
        pts = [map_c(float(r["t"]), float(r[key])) for r in rows]
        s.append(polyline(pts, col, sw, dash))
        if not dash:
            for x, y in pts:
                s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="{col}"/>')

    # Compact 2-column legend in completely open top band (y = 1.48..1.95)
    lx_c, ly_c = cx + 10, cy + 12
    s.append(f'<rect x="{lx_c - 4}" y="{ly_c - 8}" width="428" height="46" rx="5" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0"/>')
    for idx, (_, _, col, sw, dash, lbl) in enumerate(series_c):
        col_idx = idx // 3
        row_idx = idx % 3
        xx = lx_c + col_idx * 212
        yy = ly_c + row_idx * 13.5
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<line x1="{xx}" y1="{yy}" x2="{xx + 16}" y2="{yy}" stroke="{col}" stroke-width="{sw}"{dash_attr}/>')
        s.append(f'<text x="{xx + 22}" y="{yy + 3.2}" class="tick">{lbl}</text>')

    s.append(f'<text x="{cx + cw / 2:.1f}" y="{cy + ch + 36}" text-anchor="middle" class="axis-label">Emergent Clock Time t = k·δt</text>')
    s.append(f'<text x="{px + 18}" y="{cy + ch / 2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {cy + ch / 2:.1f})" class="axis-label">Mutual Info [nats] / Pointer ⟨Z_S Z_M⟩</text>')

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): Finite-Clock Phase Drift, Clock Entropy & Aliasing
    # ------------------------------------------------------------------
    s.append(f'<rect x="{qx}" y="{cy_panel}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{qx + 16}" y="{cy_panel + 24}" class="panel-title">D. Discrete-Clock Subtleties: Trace Distance &amp; Clock Entropy</text>')

    dx, dy, dw, dh = qx + 60, cy_panel + 44, 444, 250
    s.append(f'<rect x="{dx}" y="{dy}" width="{dw}" height="{dh}" fill="#ffffff" stroke="#cbd5e1"/>')

    for tv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        yy = dy + dh - tv * dh
        s.append(f'<line x1="{dx}" y1="{yy:.1f}" x2="{dx + dw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-opacity="0.6"/>')
        s.append(f'<line x1="{dx - 4}" y1="{yy:.1f}" x2="{dx}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{dx - 8}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{tv:.1f}</text>')

    for tv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        xx = dx + 14 + (tv / 4.0) * (dw - 28)
        s.append(f'<line x1="{xx:.1f}" y1="{dy + dh}" x2="{xx:.1f}" y2="{dy + dh + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{dy + dh + 16}" text-anchor="middle" class="tick">{tv:.1f}</text>')

    def map_d(t: float, td: float) -> tuple[float, float]:
        x = dx + 14 + (t / 4.0) * (dw - 28)
        y = dy + dh - td * dh
        return x, y

    series_d = [
        (main_fwd, "#dc2626", 2.4, "2,3", "N=12, d_C=16: D_tr(4.0)=0.790"),
        (c16, "#d97706", 2.3, "4,3", "N=10, d_C=16: D_tr(4.0)=0.601"),
        (c32, "#0284c7", 2.4, "6,3", "N=11, d_C=32: D_tr(4.0)=0.447"),
        (c64, "#16a34a", 2.5, "", "N=12, d_C=64: D_tr(4.0)=0.226"),
    ]
    for rows, col, sw, dash, _ in series_d:
        pts = [map_d(float(r["t"]), float(r["trace_dist_bare"])) for r in rows]
        s.append(polyline(pts, col, sw, dash))
        for x, y in pts:
            s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    # Legend + Clock entanglement / Nyquist aliasing diagnostic box
    s_clk16 = float(c16[0]["S_clock"])
    s_clk32 = float(c32[0]["S_clock"])
    s_clk64 = float(c64[0]["S_clock"])
    e_unaliased = float(c16[0]["H_S_expectation"])
    aliased_rows = by_regime("aliased_dC16")
    e_aliased = float(aliased_rows[0]["H_S_expectation"])

    lx_d, ly_d = dx + 14, dy + 14
    s.append(f'<rect x="{lx_d - 4}" y="{ly_d - 6}" width="218" height="68" rx="5" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0"/>')
    for idx, (_, col, sw, dash, lbl) in enumerate(series_d):
        yy = ly_d + 8 + idx * 15.5
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<line x1="{lx_d + 4}" y1="{yy}" x2="{lx_d + 24}" y2="{yy}" stroke="{col}" stroke-width="{sw}"{dash_attr}/>')
        s.append(f'<text x="{lx_d + 30}" y="{yy + 3.5}" class="tick">{lbl}</text>')

    bx_d, by_d = dx + 14, dy + 92
    s.append(f'<rect x="{bx_d - 4}" y="{by_d - 8}" width="286" height="64" rx="5" fill="#f1f5f9" fill-opacity="0.94" stroke="#cbd5e1"/>')
    s.append(f'<text x="{bx_d + 4}" y="{by_d + 5}" class="annot" style="font-weight:700">Clock-System Entanglement &amp; Aliasing Check:</text>')
    s.append(f'<text x="{bx_d + 4}" y="{by_d + 20}" class="tick">S(ρ_C): {s_clk16:.3f} (d_C=16) → {s_clk32:.3f} (32) → {s_clk64:.3f} (64)</text>')
    s.append(f'<text x="{bx_d + 4}" y="{by_d + 35}" class="tick">Unaliased ⟨H_S⟩ (δt=0.5): {e_unaliased:+.3f} (conserved)</text>')
    s.append(f'<text x="{bx_d + 4}" y="{by_d + 50}" class="tick">Nyquist-aliased ⟨H_S⟩ (δt=1.6): {e_aliased:+.3f} (band wrap!)</text>')

    s.append(f'<text x="{dx + dw / 2:.1f}" y="{dy + dh + 36}" text-anchor="middle" class="axis-label">Emergent Clock Time t = k·δt</text>')
    s.append(f'<text x="{qx + 18}" y="{dy + dh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {qx + 18} {dy + dh / 2:.1f})" class="axis-label">Trace Distance D_tr(ψ_cond, ψ_bare)</text>')

    save_svg_and_png("fig7_page_wootters", s)


def main() -> None:
    evo_rows = load_csv("page_wootters_evolution.csv")
    arr_rows = load_csv("page_wootters_arrow.csv")
    make_fig7(evo_rows, arr_rows)
    print("Generated results/plots/fig7_page_wootters.svg and .png")


if __name__ == "__main__":
    main()
