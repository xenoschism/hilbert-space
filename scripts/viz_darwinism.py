#!/usr/bin/env python3
"""Generate publication-quality SVG/PNG figure (fig5_quantum_darwinism) from
results/darwinism_coherence.csv and results/darwinism_plateau.csv using pure
Python 3 + rsvg-convert (no matplotlib/numpy required)."""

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
        "  .title { font-size: 18px; font-weight: 700; }",
        "  .subtitle { font-size: 11.5px; fill: #475569; }",
        "  .panel-title { font-size: 14px; font-weight: 700; fill: #0f172a; }",
        "  .axis-label { font-size: 12px; font-weight: 600; fill: #334155; }",
        "  .tick { font-size: 10px; fill: #475569; }",
        "  .legend { font-size: 10px; fill: #1e293b; }",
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


def estimate_branching_time(coh_rows: list[dict[str, str]], t_meas: float = 0.10) -> tuple[float, float]:
    """Return (tau_1e, t_half) for ||rho_SO^(01)||_F measured relative to t = t_meas."""
    post = [r for r in coh_rows if float(r["t"]) >= t_meas - 1e-9]
    c0 = float(post[0]["coherence_SO_block"])
    target_1e = c0 / math.e
    target_half = 0.5 * c0

    def interp_crossing(target: float) -> float:
        for i in range(len(post) - 1):
            t1, c1 = float(post[i]["t"]), float(post[i]["coherence_SO_block"])
            t2, c2 = float(post[i + 1]["t"]), float(post[i + 1]["coherence_SO_block"])
            if c1 >= target >= c2:
                frac = (c1 - target) / max(c1 - c2, 1e-15)
                return (t1 + frac * (t2 - t1)) - t_meas
        return float("nan")

    return interp_crossing(target_1e), interp_crossing(target_half)


def make_fig5(coh_rows: list[dict[str, str]], plat_rows: list[dict[str, str]]) -> None:
    W, H = 1140, 510
    s = svg_header(W, H, "Emergent Branching &amp; Quantum Darwinism (N=14)")

    max_drift = max(float(r["norm_drift"]) for r in coh_rows)
    tau_1e, t_half = estimate_branching_time(coh_rows, t_meas=0.10)
    h_s_ref = -0.35 * math.log(0.35) - 0.65 * math.log(0.65)

    s.append('<text x="28" y="34" class="title">Fig 5. Emergent Branching &amp; Quantum Darwinism in a Non-Collapsing 14-Qubit Wavefunction</text>')
    s.append(
        f'<text x="28" y="54" class="subtitle">'
        f'S(1) ⊗ O(1) ⊗ E(12), D=16,384 | Krylov evolution (max norm drift {max_drift:.2e}) | '
        f'Branching time τ_D(1/e) = {tau_1e:.3f} (t_1/2 = {t_half:.3f}) | H(S) = {h_s_ref:.4f} nats'
        f"</text>"
    )

    # =========================================================================
    # Panel A: Branching & Coherence Decay vs Time
    # =========================================================================
    px, py, pw, ph = 28, 74, 526, 408
    s.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{px + 16}" y="{py + 24}" class="panel-title">A. Pre-Measurement &amp; Branch Decoherence Dynamics</text>')

    ax, ay, aw, ah = px + 62, py + 44, 386, 294
    s.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" fill="#ffffff" stroke="#cbd5e1"/>')

    ts = [float(r["t"]) for r in coh_rows]
    max_t = max(ts)
    coh_s = [float(r["coherence_S"]) for r in coh_rows]
    coh_so = [float(r["coherence_SO_block"]) for r in coh_rows]
    i_so = [float(r["I_SO"]) for r in coh_rows]
    pop_s1 = [float(r["pop_S1"]) for r in coh_rows]

    max_coh = 0.52
    max_iso = 1.30

    def tx(t_val: float) -> float:
        return ax + (t_val / max_t) * aw

    def yc(c_val: float) -> float:
        return ay + ah - (c_val / max_coh) * ah

    def yi(i_val: float) -> float:
        return ay + ah - (i_val / max_iso) * ah

    # Shaded measurement window t in [0, 0.10]
    x_meas_end = tx(0.10)
    s.append(f'<rect x="{ax:.1f}" y="{ay}" width="{x_meas_end - ax:.1f}" height="{ah}" fill="#fef3c7" fill-opacity="0.75"/>')
    s.append(f'<line x1="{x_meas_end:.1f}" y1="{ay}" x2="{x_meas_end:.1f}" y2="{ay + ah}" stroke="#d97706" stroke-width="1.2" stroke-dasharray="4,3"/>')

    # Vertical line at t = 0.10 + tau_1e
    x_tau = tx(0.10 + tau_1e)
    s.append(f'<line x1="{x_tau:.1f}" y1="{ay}" x2="{x_tau:.1f}" y2="{ay + ah}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="3,3"/>')
    s.append(f'<text x="{x_tau + 4:.1f}" y="{ay + 15}" class="tick" style="fill:#475569">t_meas + τ_D ({0.10 + tau_1e:.2f})</text>')

    # Horizontal reference gridlines
    for k in range(1, 5):
        gy = ay + ah - ah * (k / 5.0)
        s.append(f'<line x1="{ax}" y1="{gy:.1f}" x2="{ax + aw}" y2="{gy:.1f}" stroke="#f1f5f9"/>')

    # Polylines
    pts_pop = " ".join(f"{tx(t):.1f},{yc(p * max_coh / 1.0):.1f}" for t, p in zip(ts, pop_s1))
    # Plot pop_S1 on coherence axis? No, better plot pop_S1? Actually coherence axis goes 0..0.52,
    # whereas P(S=1)=0.65 is outside 0.52; instead plot H(S) on right axis (I_SO axis) as classical limit!
    y_hs_right = yi(h_s_ref)
    s.append(f'<line x1="{ax}" y1="{y_hs_right:.1f}" x2="{ax + aw}" y2="{y_hs_right:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="5,4"/>')
    s.append(f'<text x="{ax + aw - 4:.1f}" y="{y_hs_right - 5:.1f}" text-anchor="end" class="tick" style="fill:#059669">H(S) = {h_s_ref:.3f}</text>')

    pts_cs = " ".join(f"{tx(t):.1f},{yc(c):.1f}" for t, c in zip(ts, coh_s))
    pts_cso = " ".join(f"{tx(t):.1f},{yc(c):.1f}" for t, c in zip(ts, coh_so))
    pts_iso = " ".join(f"{tx(t):.1f},{yi(v):.1f}" for t, v in zip(ts, i_so))

    s.append(f'<polyline fill="none" stroke="#0284c7" stroke-width="2.2" stroke-dasharray="6,3" points="{pts_cs}"/>')
    s.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.6" points="{pts_cso}"/>')
    s.append(f'<polyline fill="none" stroke="#059669" stroke-width="2.3" points="{pts_iso}"/>')

    # Ticks
    for tv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        xx = tx(tv)
        s.append(f'<line x1="{xx:.1f}" y1="{ay + ah}" x2="{xx:.1f}" y2="{ay + ah + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{ay + ah + 16}" text-anchor="middle" class="tick">{tv:.1f}</text>')
    for cv in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]:
        yy = yc(cv)
        s.append(f'<line x1="{ax - 4}" y1="{yy:.1f}" x2="{ax}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{ax - 7}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{cv:.1f}</text>')
    for iv in [0.0, 0.3, 0.6, 0.9, 1.2]:
        yy = yi(iv)
        s.append(f'<line x1="{ax + aw}" y1="{yy:.1f}" x2="{ax + aw + 4}" y2="{yy:.1f}" stroke="#059669"/>')
        s.append(f'<text x="{ax + aw + 7}" y="{yy + 3.5:.1f}" text-anchor="start" class="tick" style="fill:#059669">{iv:.1f}</text>')

    s.append(f'<text x="{ax + aw / 2:.1f}" y="{ay + ah + 34}" text-anchor="middle" class="axis-label">Time t</text>')
    s.append(f'<text x="{px + 18}" y="{ay + ah / 2:.1f}" text-anchor="middle" transform="rotate(-90 {px + 18} {ay + ah / 2:.1f})" class="axis-label" style="fill:#dc2626">Reduced Coherence</text>')
    s.append(f'<text x="{px + pw - 14}" y="{ay + ah / 2:.1f}" text-anchor="middle" transform="rotate(90 {px + pw - 14} {ay + ah / 2:.1f})" class="axis-label" style="fill:#059669">S–O Mutual Information I(S:O) [nats]</text>')

    # Legend box inside Panel A (bottom of card)
    ly = ay + ah + 48
    s.append(f'<line x1="{px + 22}" y1="{ly}" x2="{px + 44}" y2="{ly}" stroke="#dc2626" stroke-width="2.6"/>')
    s.append(f'<text x="{px + 50}" y="{ly + 3.5}" class="legend">‖ρ_SO^(01)‖_F (branch coherence)</text>')
    s.append(f'<line x1="{px + 230}" y1="{ly}" x2="{px + 252}" y2="{ly}" stroke="#0284c7" stroke-width="2.2" stroke-dasharray="6,3"/>')
    s.append(f'<text x="{px + 258}" y="{ly + 3.5}" class="legend">|ρ_S,01| (system coherence)</text>')
    s.append(f'<line x1="{px + 408}" y1="{ly}" x2="{px + 430}" y2="{ly}" stroke="#059669" stroke-width="2.3"/>')
    s.append(f'<text x="{px + 436}" y="{ly + 3.5}" class="legend">I(S:O)</text>')

    # =========================================================================
    # Panel B: Quantum Darwinism Redundancy Plateau
    # =========================================================================
    qx, qy, qw, qh = 574, 74, 538, 408
    s.append(f'<rect x="{qx}" y="{qy}" width="{qw}" height="{qh}" rx="8" fill="#f8fafc" stroke="#e2e8f0"/>')
    s.append(f'<text x="{qx + 16}" y="{qy + 24}" class="panel-title">B. Quantum Darwinism Redundancy Plateau I(· : F_f)</text>')

    bx, by, bw, bh = qx + 62, qy + 44, 444, 294
    s.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" fill="#ffffff" stroke="#cbd5e1"/>')

    max_y_mi = 1.52

    def fx(f_val: float) -> float:
        return bx + f_val * bw

    def ym(mi_val: float) -> float:
        return by + bh - (mi_val / max_y_mi) * bh

    # Gridlines
    for mv in [0.3, 0.6, 0.9, 1.2]:
        gy = ym(mv)
        s.append(f'<line x1="{bx}" y1="{gy:.1f}" x2="{bx + bw}" y2="{gy:.1f}" stroke="#f1f5f9"/>')

    # Classical plateau reference H(S)
    y_hs_b = ym(h_s_ref)
    s.append(f'<line x1="{bx}" y1="{y_hs_b:.1f}" x2="{bx + bw}" y2="{y_hs_b:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="5,4"/>')
    s.append(f'<text x="{bx + bw - 8}" y="{y_hs_b + 15:.1f}" text-anchor="end" class="tick" style="fill:#0f172a;font-weight:700">H(S) = {h_s_ref:.3f} nats (classical plateau)</text>')

    # Group plateau rows by time
    by_t: dict[float, list[dict[str, str]]] = {}
    for r in plat_rows:
        t_val = round(float(r["t"]), 3)
        by_t.setdefault(t_val, []).append(r)

    # Plot t = 1.00 I(S:F_f) ± 1 sigma shaded band first
    rows_t1 = sorted(by_t[1.0], key=lambda r: float(r["f"]))
    upper = [(fx(float(r["f"])), ym(float(r["I_SF_mean"]) + float(r["I_SF_std"]))) for r in rows_t1]
    lower = [(fx(float(r["f"])), ym(max(0.0, float(r["I_SF_mean"]) - float(r["I_SF_std"])))) for r in rows_t1]
    poly_pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in upper + list(reversed(lower)))
    s.append(f'<polygon points="{poly_pts}" fill="#dc2626" fill-opacity="0.14"/>')

    # Curves for I(S:F_f) at multiple times + I(O:F_f) and I(SO:F_f) at t = 1.00
    curves = [
        (0.10, "I_SF_mean", "#94a3b8", "2.0", "4,3", "I(S:F_f), t=0.10 (pre-meas)"),
        (0.30, "I_SF_mean", "#f59e0b", "2.2", "", "I(S:F_f), t=0.30"),
        (0.60, "I_SF_mean", "#0284c7", "2.2", "", "I(S:F_f), t=0.60"),
        (1.00, "I_SF_mean", "#dc2626", "2.8", "", "I(S:F_f), t=1.00 (±1σ)"),
        (1.00, "I_OF_mean", "#059669", "2.2", "6,3", "I(O:F_f), t=1.00"),
        (1.00, "I_SOF_mean", "#7c3aed", "2.0", "2,3", "I(SO:F_f), t=1.00 (quantum jump at f=1)"),
    ]

    for t_key, col_name, color, sw, dash, _ in curves:
        rows = sorted(by_t[t_key], key=lambda r: float(r["f"]))
        pts = " ".join(f"{fx(float(r['f'])):.1f},{ym(float(r[col_name])):.1f}" for r in rows)
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<polyline fill="none" stroke="{color}" stroke-width="{sw}"{dash_attr} points="{pts}"/>')
        if t_key == 1.00 and col_name == "I_SF_mean":
            for r in rows:
                s.append(f'<circle cx="{fx(float(r["f"])):.1f}" cy="{ym(float(r[col_name])):.1f}" r="3.2" fill="{color}"/>')
        elif t_key == 1.00 and col_name == "I_SOF_mean":
            for r in rows:
                s.append(f'<rect x="{fx(float(r["f"])) - 2.5:.1f}" y="{ym(float(r[col_name])) - 2.5:.1f}" width="5" height="5" fill="{color}"/>')

    # Ticks
    for fv in [0.0, 0.25, 0.50, 0.75, 1.0]:
        xx = fx(fv)
        s.append(f'<line x1="{xx:.1f}" y1="{by + bh}" x2="{xx:.1f}" y2="{by + bh + 4}" stroke="#64748b"/>')
        s.append(f'<text x="{xx:.1f}" y="{by + bh + 16}" text-anchor="middle" class="tick">{fv:.2f}</text>')
    for mv in [0.0, 0.3, 0.6, 0.9, 1.2, 1.5]:
        yy = ym(mv)
        s.append(f'<line x1="{bx - 4}" y1="{yy:.1f}" x2="{bx}" y2="{yy:.1f}" stroke="#64748b"/>')
        s.append(f'<text x="{bx - 7}" y="{yy + 3.5:.1f}" text-anchor="end" class="tick">{mv:.1f}</text>')

    s.append(f'<text x="{bx + bw / 2:.1f}" y="{by + bh + 34}" text-anchor="middle" class="axis-label">Environment Fragment Fraction f = |F| / |E| (|E| = 12)</text>')
    s.append(f'<text x="{qx + 18}" y="{by + bh / 2:.1f}" text-anchor="middle" transform="rotate(-90 {qx + 18} {by + bh / 2:.1f})" class="axis-label">Quantum Mutual Information [nats]</text>')

    # Legend inside Panel B (two neat rows at bottom)
    ly1 = by + bh + 46
    ly2 = by + bh + 62
    legend_items = [
        (qx + 22, ly1, "#94a3b8", "4,3", "I(S:F_f) t=0.10"),
        (qx + 148, ly1, "#f59e0b", "", "I(S:F_f) t=0.30"),
        (qx + 272, ly1, "#0284c7", "", "I(S:F_f) t=0.60"),
        (qx + 396, ly1, "#dc2626", "", "I(S:F_f) t=1.00 (±1σ)"),
        (qx + 22, ly2, "#059669", "6,3", "I(O:F_f) t=1.00"),
        (qx + 188, ly2, "#7c3aed", "2,3", "I(SO:F_f) t=1.00 (plateau → 2S_SO at f=1)"),
    ]
    for lx, ly_i, col, dash, lbl in legend_items:
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        s.append(f'<line x1="{lx}" y1="{ly_i}" x2="{lx + 20}" y2="{ly_i}" stroke="{col}" stroke-width="2.4"{dash_attr}/>')
        s.append(f'<text x="{lx + 26}" y="{ly_i + 3.5}" class="legend">{lbl}</text>')

    save_svg_and_png("fig5_quantum_darwinism", s)
    print(f"Saved {PLOTS / 'fig5_quantum_darwinism.svg'} and {PLOTS / 'fig5_quantum_darwinism.png'}")
    print(f"Computed tau_D(1/e) = {tau_1e:.6f}, t_1/2 = {t_half:.6f}, max norm drift = {max_drift:.3e}")


def main() -> None:
    coh_rows = load_csv("darwinism_coherence.csv")
    plat_rows = load_csv("darwinism_plateau.csv")
    make_fig5(coh_rows, plat_rows)


if __name__ == "__main__":
    main()
