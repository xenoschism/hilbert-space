#!/usr/bin/env python3
"""Audit Theorem 1-3 invariants on simulation CSVs, produce a compact digest,
and optionally sync auto-generated tables in docs/experimental_results.md."""

from __future__ import annotations

import argparse
import collections
import csv
import math
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
DOCS_RESULTS = ROOT / "docs" / "experimental_results.md"

START_MARKER = "<!-- AUTO-RESULTS:START -->"
END_MARKER = "<!-- AUTO-RESULTS:END -->"


def load_csv(name: str) -> list[dict[str, str]]:
    path = RESULTS / name
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def audit_invariants(
    exp1: list[dict[str, str]],
    weights: list[dict[str, str]],
    exp2: list[dict[str, str]],
    exp3: list[dict[str, str]],
    exp5: list[dict[str, str]],
) -> list[str]:
    errors: list[str] = []
    tol = 1e-9

    for row in weights:
        total = sum(float(row[f"w{k}"]) for k in range(5))
        if abs(total - 1.0) > 1e-5:
            errors.append(f"exp1_weights {row['model']}/{row['stage']}: sum(w_i)={total:.6f} != 1")

    for row in exp1:
        d2_init = float(row["init_delta2"])
        d2_fin = float(row["final_delta2"])
        if d2_fin > d2_init + 1e-9:
            errors.append(f"exp1 {row['model']}/{row['method']}: Delta_2 did not decrease")

    for row in exp2:
        spec = f"{row['spectrum_type']}(N={row['N']})"
        for num_col, fl_col in [
            ("G_num", "G_floor"),
            ("delta1_num", "delta1_floor"),
            ("delta2_num", "delta2_floor"),
        ]:
            num, fl = float(row[num_col]), float(row[fl_col])
            if num + tol < fl:
                errors.append(f"exp2 {spec}: {num_col}={num:.6g} < {fl_col}={fl:.6g}")

    for row in exp3:
        g_opt = float(row["G_opt"])
        g_fl = float(row["G_floor"])
        if g_opt + tol < g_fl:
            errors.append(
                f"exp3 N={row['N']} {row['class']}#{row['sample_id']}: G_opt={g_opt:.6g} < G_floor={g_fl:.6g}"
            )

    for row in exp5:
        d1_ex = float(row["delta1_exact"])
        d1_num = float(row["delta1_num"])
        if d1_num + 1e-8 < d1_ex:
            errors.append(
                f"exp5 N={row['N']} r={row['r']}: delta1_num={d1_num:.8g} < delta1_exact={d1_ex:.8g}"
            )
        if abs(d1_num - d1_ex) > 1e-4:
            errors.append(
                f"exp5 N={row['N']} r={row['r']}: |delta1_num - delta1_exact|={abs(d1_num - d1_ex):.3e} > 1e-4"
            )
        if row["G_min_exact"] != "NA":
            g_ex = float(row["G_min_exact"])
            g_num = float(row["G_num"])
            if abs(g_num - g_ex) > 1e-5:
                errors.append(
                    f"exp5 N={row['N']} r={row['r']}: |G_num - G_min_exact|={abs(g_num - g_ex):.3e} > 1e-5"
                )

    return errors


def build_digest(
    exp1: list[dict[str, str]],
    exp2: list[dict[str, str]],
    exp3: list[dict[str, str]],
    exp4: list[dict[str, str]],
    exp5: list[dict[str, str]],
) -> str:
    lines: list[str] = [
        "=== HILBERT-SPACE RESEARCH DIGEST (invariants: PASS) ===",
        "Exp1 (N=4 Locality Emergence):",
    ]
    for r in exp1:
        lines.append(
            f"  {r['model']} [{r['method']}]: D2 {float(r['init_delta2']):.4f}->{float(r['final_delta2']):.2e}, "
            f"G={float(r['final_G']):.4f}"
        )

    lines.append("Exp2 (Spectral Obstruction Floors, worst-case margin):")
    min_g_margin = min(float(r["G_num"]) - float(r["G_floor"]) for r in exp2)
    n6_row = next((r for r in exp2 if r["N"] == "6"), None)
    n6_note = (
        f"; N=6 Rank1 D2*={float(n6_row['delta2_num']):.4f}>={float(n6_row['delta2_floor']):.2e}"
        if n6_row
        else ""
    )
    lines.append(f"  All {len(exp2)} spectra satisfy Theorem 2 floors (min G margin={min_g_margin:.4f}{n6_note})")

    lines.append("Exp3 (Phase Diagram means):")
    groups: dict[tuple[int, str], list[dict[str, str]]] = collections.defaultdict(list)
    for r in exp3:
        groups[(int(r["N"]), r["class"])].append(r)
    for (n_q, cls), items in sorted(groups.items()):
        k4 = sum(float(x["kurtosis"]) for x in items) / len(items)
        g_opt = sum(float(x["G_opt"]) for x in items) / len(items)
        d2 = sum(float(x["delta2_opt"]) for x in items) / len(items)
        lines.append(f"  N={n_q} {cls:13s}: k4={k4:6.3f}, G*={g_opt:.4f}, D2*={d2:.4f}")

    lines.append("Exp4 (N=4 Emergent Geometry RMSE):")
    by_model: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for r in exp4:
        by_model[r["model"]].append(r)
    for model, rows in by_model.items():
        j_rmse = math.sqrt(
            sum((float(x["J_orig"]) - float(x["J_rec_aligned"])) ** 2 for x in rows) / len(rows)
        )
        d_rmse = math.sqrt(
            sum((float(x["d_orig"]) - float(x["d_rec_aligned"])) ** 2 for x in rows) / len(rows)
        )
        lines.append(f"  {model}: J_ij RMSE={j_rmse:.4f}, d_ij RMSE={d_rmse:.4f}")

    if exp5:
        max_diff = max(float(r["abs_diff"]) for r in exp5)
        lines.append(
            f"Exp5 (Exact Rank-r Projector Minima, {len(exp5)} cases): max |D1_num - D1_exact| = {max_diff:.2e}"
        )

    return "\n".join(lines) + "\n"


def render_auto_tables(
    exp1: list[dict[str, str]],
    weights: list[dict[str, str]],
    exp2: list[dict[str, str]],
    exp3: list[dict[str, str]],
    exp4: list[dict[str, str]],
    exp5: list[dict[str, str]],
) -> str:
    w_map = {(r["model"], r["stage"]): r for r in weights}
    e1_map = {(r["model"], r["method"]): r for r in exp1}

    out: list[str] = [
        "## 2. Experiment 1: Spontaneous Emergence of Locality from Bare Spectrum ($N=4, D=16$)",
        "",
        "| Model | Stage / Method | $\\Delta_2$ | $\\Delta_1$ | $\\mathcal{G}$ | Weight $w=1$ | Weight $w=2$ | Weight $w>2$ |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for model in ["TFIM_1D_N4", "Heisenberg_1D_N4"]:
        w_orig = w_map[(model, "original")]
        w_scr = w_map[(model, "scrambled")]
        w_d2 = w_map[(model, "recovered_Delta2")]
        w_g = w_map[(model, "recovered_G")]
        e_d2 = e1_map[(model, "Homotopy_Delta2")]
        e_g = e1_map[(model, "CarrollSingh_G")]

        out.append(
            f"| `{model}` | Original | `0.000000` | `{1.0 - float(w_orig['w1']):.6f}` | — | "
            f"`{float(w_orig['w1']):.6f}` | `{float(w_orig['w2']):.6f}` | `0.000000` |"
        )
        out.append(
            f"| `{model}` | Scrambled (Haar) | `{float(e_d2['init_delta2']):.6f}` | "
            f"`{float(e_d2['init_delta1']):.6f}` | `{float(e_d2['init_G']):.6f}` | "
            f"`{float(w_scr['w1']):.6f}` | `{float(w_scr['w2']):.6f}` | "
            f"`{float(w_scr['w3']) + float(w_scr['w4']):.6f}` |"
        )
        out.append(
            f"| `{model}` | Homotopy $\\Delta_2$ | **`{float(e_d2['final_delta2']):.2e}`** | "
            f"`{float(e_d2['final_delta1']):.6f}` | `{float(e_d2['final_G']):.6f}` | "
            f"`{float(w_d2['w1']):.6f}` | `{float(w_d2['w2']):.6f}` | "
            f"`{float(w_d2['w3']) + float(w_d2['w4']):.2e}` |"
        )
        out.append(
            f"| `{model}` | Pure Carroll–Singh $\\mathcal{{G}}$ | `{float(e_g['final_delta2']):.6f}` | "
            f"`{float(e_g['final_delta1']):.6f}` | **`{float(e_g['final_G']):.6f}`** | "
            f"`{float(w_g['w1']):.6f}` | `{float(w_g['w2']):.6f}` | "
            f"`{float(w_g['w3']) + float(w_g['w4']):.6f}` |"
        )

    out += [
        "",
        "## 3. Experiment 2: Spectral Obstruction Floors ($N = 3, 4, 5, 6$)",
        "",
        "| Spectrum | $N$ | $D$ | $\\kappa_4$ | $1$-Local Ceiling | $\\mathcal{G}_{\\text{floor}}$ | $\\mathcal{G}^*_{\\text{num}}$ | $\\Delta_{1,\\text{floor}}$ | $\\Delta_{1,\\text{num}}^*$ | $\\Delta_{2,\\text{floor}}$ | $\\Delta_{2,\\text{num}}^*$ |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in exp2:
        d2_num = float(r["delta2_num"])
        d2_str = f"{d2_num:.2e}" if d2_num < 1e-4 and d2_num > 0 else f"{d2_num:.5f}"
        d2_fl = float(r["delta2_floor"])
        d2_fl_str = "0" if d2_fl == 0 else f"{d2_fl:.2e}"
        g_fl = float(r["G_floor"])
        d1_fl = float(r["delta1_floor"])
        out.append(
            f"| `{r['spectrum_type']}` | {r['N']} | {r['D']} | `{float(r['kurtosis']):.4f}` | "
            f"`{float(r['k1_ceiling']):.4f}` | `{'0' if g_fl == 0 else f'{g_fl:.5f}'}` | "
            f"`{float(r['G_num']):.5f}` | `{'0' if d1_fl == 0 else f'{d1_fl:.5f}'}` | "
            f"`{float(r['delta1_num']):.5f}` | `{d2_fl_str}` | `{d2_str}` |"
        )

    out += [
        "",
        "## 4. Experiment 3: Spectrum-to-Locality Phase Diagram ($N = 3, 4$)",
        "",
        "| $N$ | Spectral Class | Mean $\\kappa_4$ | $\\kappa_4$ Range | Mean $\\mathcal{G}^*$ | Mean $\\Delta_2^*$ | Mean $\\mathcal{G}_{\\text{floor}}$ |",
        "| :---: | :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    groups: dict[tuple[int, str], list[dict[str, str]]] = collections.defaultdict(list)
    for r in exp3:
        groups[(int(r["N"]), r["class"])].append(r)
    for (n_q, cls), items in sorted(groups.items()):
        k4s = [float(x["kurtosis"]) for x in items]
        g_opts = [float(x["G_opt"]) for x in items]
        d2s = [float(x["delta2_opt"]) for x in items]
        g_fls = [float(x["G_floor"]) for x in items]
        out.append(
            f"| {n_q} | `{cls}` | `{sum(k4s)/len(k4s):.3f}` | "
            f"`[{min(k4s):.3f}, {max(k4s):.3f}]` | `{sum(g_opts)/len(g_opts):.4f}` | "
            f"`{sum(d2s)/len(d2s):.4f}` | `{sum(g_fls)/len(g_fls):.4f}` |"
        )

    out += ["", "## 5. Experiment 4: Emergent Geometry & Gauge Degeneracy ($N=4$)", ""]
    by_model: dict[str, list[dict[str, str]]] = collections.defaultdict(list)
    for r in exp4:
        by_model[r["model"]].append(r)
    for model, rows in by_model.items():
        j_rmse = math.sqrt(
            sum((float(x["J_orig"]) - float(x["J_rec_aligned"])) ** 2 for x in rows) / len(rows)
        )
        d_rmse = math.sqrt(
            sum((float(x["d_orig"]) - float(x["d_rec_aligned"])) ** 2 for x in rows) / len(rows)
        )
        out.append(
            f"- `{model}`: coupling $J_{{ij}}$ RMSE $= {j_rmse:.6f}$, "
            f"mutual-information distance $d(i,j)$ RMSE $= {d_rmse:.6f}$."
        )

    if exp5:
        out += [
            "",
            "## 6. Experiment 5: Exact Rank-$r$ Projector Minima & Ahlswede–Katona Collapse ($N = 3, 4$)",
            "",
            "| $N$ | $r$ | $\\min \\sum d_H(x,y)$ | $\\Delta_{1,\\text{exact}}^*$ | $\\Delta_{1,\\text{num}}^*$ | $|\\Delta_{1,\\text{num}}^* - \\Delta_{1,\\text{exact}}^*|$ | $\\mathcal{G}_{\\min,\\text{exact}}$ | $\\mathcal{G}_{\\text{num}}^*$ |",
            "| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
        ]
        for r in exp5:
            g_ex = "—" if r["G_min_exact"] == "NA" else f"`{float(r['G_min_exact']):.6f}`"
            out.append(
                f"| {r['N']} | {r['r']} | `{r['min_hamming_sum']}` | `{float(r['delta1_exact']):.6f}` | "
                f"`{float(r['delta1_num']):.6f}` | `{float(r['abs_diff']):.2e}` | "
                f"{g_ex} | `{float(r['G_num']):.6f}` |"
            )

    return "\n".join(out) + "\n"


def update_docs(tables_md: str) -> bool:
    text = DOCS_RESULTS.read_text(encoding="utf-8")
    if START_MARKER not in text or END_MARKER not in text:
        return False
    pre, rest = text.split(START_MARKER, 1)
    _, post = rest.split(END_MARKER, 1)
    updated = f"{pre}{START_MARKER}\n{tables_md}{END_MARKER}{post}"
    if updated != text:
        DOCS_RESULTS.write_text(updated, encoding="utf-8")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--update-docs", action="store_true", help="Sync tables in docs/experimental_results.md")
    parser.add_argument("--compact", action="store_true", help="Print compact digest to stdout")
    args = parser.parse_args()

    exp1 = load_csv("exp1_emergence.csv")
    weights = load_csv("exp1_weights.csv")
    exp2 = load_csv("exp2_obstruction_floors.csv")
    exp3 = load_csv("exp3_phase_diagram.csv")
    exp4 = load_csv("exp4_emergent_geometry.csv")
    exp5 = load_csv("exp5_projector_exact.csv") if (RESULTS / "exp5_projector_exact.csv").exists() else []

    errors = audit_invariants(exp1, weights, exp2, exp3, exp5)
    if errors:
        for err in errors:
            print(f"INVARIANT VIOLATION: {err}", file=sys.stderr)
        return 1

    digest = build_digest(exp1, exp2, exp3, exp4, exp5)
    (RESULTS / "digest.txt").write_text(digest, encoding="utf-8")

    if args.update_docs:
        tables = render_auto_tables(exp1, weights, exp2, exp3, exp4, exp5)
        if not update_docs(tables):
            print("WARNING: AUTO-RESULTS markers not found in docs/experimental_results.md", file=sys.stderr)

    if args.compact:
        print(digest, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
