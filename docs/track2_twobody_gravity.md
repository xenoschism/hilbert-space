# Track 2: Two-Body Emergent Gravity & Curvature Waves in Real Time

This report tests whether two localized energy excitations in the entangled qubit ether emit propagating Forman–Ricci curvature ripples bounded by the emergent Lieb–Robinson speed $v_{\text{LR}}$, and whether their mutual-information metric and energy-centroid dynamics exhibit effective attraction or repulsion.

- **Simulation engine:** [`src/twobody_gravity_sim.cpp`](../src/twobody_gravity_sim.cpp) (reusing [`src/spacetime_ether.hpp`](../src/spacetime_ether.hpp), total runtime `3.455 s`)
- **Time-series datasets:** [`results/twobody_curvature_waves.csv`](../results/twobody_curvature_waves.csv) (site-resolved $\delta E_i, \delta S_i, \delta R_i, \delta X_i$ and interaction residuals) and [`results/twobody_separation.csv`](../results/twobody_separation.csv)
- **Visualization script & figure:** [`scripts/viz_twobody_gravity.py`](../scripts/viz_twobody_gravity.py) → [`results/plots/fig6_twobody_gravity.png`](../results/plots/fig6_twobody_gravity.png) ([SVG](../results/plots/fig6_twobody_gravity.svg))

---

## 1. Lattice Setup & Gapped Vacua ($3 \times 4$, $N = 12$, $D = 4{,}096$)

We study the 2D transverse-field Ising model with a weak $\mathbb{Z}_2$-breaking longitudinal field on a $3 \times 4$ open lattice ($12$ qubits, $17$ nearest-neighbor bonds):
$$H = -J \sum_{\langle i,j \rangle} Z_i Z_j - h_x \sum_{i} X_i - h_z \sum_{i} Z_i, \qquad J = 1.0,\; h_z = 0.1,$$
comparing two regimes:
1. **Near-critical vacuum ($h_x = 2.1$):** Minimal finite-size spectral gap $\Delta E = 1.49643$, ground energy $E_0 = -28.0181$ (Lanczos residual $3.85 \times 10^{-8}$), stronger baseline entanglement ($S_{\text{tot,vac}} = 1.51759$, $I_{\max} = 0.080392$).
2. **Paramagnetic vacuum ($h_x = 3.8$):** Large spectral gap $\Delta E = 4.38977$, ground energy $E_0 = -46.8171$ (Lanczos residual $4.84 \times 10^{-8}$), shorter-range vacuum entanglement ($S_{\text{tot,vac}} = 0.874374$, $I_{\max} = 0.043822$).

In both vacua, thresholding pairwise mutual information at $I(i:j) \ge 0.70\,I_{\max}$ recovers the exact $17$-edge $3 \times 4$ lattice graph with **0/66 topology mismatches**.

Two $\delta$-localized spin-flip excitations are injected at opposite corners $x_A = (0,0)$ and $x_B = (3,2)$ (Manhattan separation $r_{AB} = 5$, Euclidean separation $\sqrt{13} \approx 3.6056$) via $|\psi_{AB}(0)\rangle = Z_{x_A} Z_{x_B} |\psi_0\rangle$, alongside single-body controls $|\psi_A(0)\rangle = Z_{x_A}|\psi_0\rangle$ and $|\psi_B(0)\rangle = Z_{x_B}|\psi_0\rangle$. States are evolved over $t \in [0, 5.0]$ in $100$ Krylov steps ($\Delta t = 0.05$, Krylov dimension $14$).

---

## 2. Quantitative Results

| Quantity | Near-Critical ($h_x = 2.1$) | Paramagnetic ($h_x = 3.8$) |
| :--- | :---: | :---: |
| Spectral gap $\Delta E = E_1 - E_0$ | `1.49643` | `4.38977` |
| Vacuum $I_{\max,0}$ / $d_{\text{MI}}(x_A, x_B; 0)$ | `0.080392` / `3.26689` | `0.043822` / `6.30046` |
| Two-body injected energy $\delta E_{AB}$ | `7.23276` | `14.8801` |
| Max norm drift $\max_t \|\|\psi_{AB}(t)\| - 1\|$ | `5.33e-15` | `7.66e-15` |
| Max energy drift $\max_t |E_{AB}(t) - E_{AB}(0)|$ | `3.06e-13` | `4.83e-13` |
| Lieb–Robinson speed $v_{\text{LR}}$ (`origin` / `slope`) | `3.630` / `3.704` | `4.135` / `3.774` |
| Curvature ripple speed $v_{\text{ripple}}$ (`origin` / `slope`) | `3.284` / `3.415` | `3.064` / `3.004` |
| Speed ratio $v_{\text{ripple}} / v_{\text{LR}}$ | `0.904` | `0.741` |
| Peak midpoint Ricci well $\min_t \delta R_{\text{mid}}(t)$ | `-9.591` ($t = 1.10$) | `-18.020` ($t = 1.35$) |
| Peak MI distance contraction $\min_t \delta d_{\text{MI}}(x_A, x_B; t)$ | `-3.340` ($t = 3.55$) | `-7.360` ($t = 4.90$) |
| Peak lattice-path contraction $\min_t \delta d_{\text{path}}(t)$ | `-3.154` ($t = 0.60$) | `-7.013` ($t = 0.65$) |
| Peak centroid attraction $\min_t \Delta D_{\text{com}}(t)$ | `-0.4629` ($t = 2.65$) | `-0.9712` ($t = 2.30$) |
| Mean centroid shift $\langle \Delta D_{\text{com}} \rangle_{t \in [0.5, 4.0]}$ | `-0.2444` | `-0.3932` |
| Peak midpoint interaction energy excess $\max_t \Delta E_{\text{mid}}^{\text{int}}(t)$ | `+1.3975` ($t = 2.50$) | `+5.4297` ($t = 2.05$) |

![Two-Body Emergent Gravity & Curvature Waves](../results/plots/fig6_twobody_gravity.png)

---

## 3. Key Findings

1. **Causal Forman–Ricci Curvature Waves ($v_{\text{ripple}} \le v_{\text{LR}}$):**
   In single-body propagation from $x_A = (0,0)$, the local spin-flip disturbance $|\delta\langle X_i(t)\rangle| \ge 0.03$ defines a linear Lieb–Robinson light cone across Manhattan shells $r = 1,\dots,5$ with $v_{\text{LR}} = 3.630$ sites/time (near-critical) and $v_{\text{LR}} = 4.135$ sites/time (paramagnetic). The negative Forman–Ricci curvature-well wavefront ($-\delta R_r(t)$ crossing $25\%$ of its outgoing shell minimum) propagates inside the light cone at $v_{\text{ripple}} = 3.284$ ($90.4\%$ of $v_{\text{LR}}$) near criticality and $v_{\text{ripple}} = 3.064$ ($74.1\%$ of $v_{\text{LR}}$) in the paramagnetic regime. Near the critical point, stronger baseline vacuum entanglement couples the curvature wake tightly to the causal boundary.

2. **Two-Body Curvature Collision & Metric Contraction:**
   When the two counter-propagating curvature waves meet at the interior midpoint sites $(1,1)$ and $(2,1)$, Forman–Ricci scalar curvature plunges into a deep negative well ($\delta R_{\text{mid}} = -9.591$ at $t=1.10$ for $h_x=2.1$; $\delta R_{\text{mid}} = -18.020$ at $t=1.35$ for $h_x=3.8$). Simultaneously, emergent shortest-path bond lengths $\delta d_{\text{path}}$ contract initially as the packets traverse the lattice ($-3.154$ and $-7.013$), and once the causal cones intersect, long-range mutual information between $x_A$ and $x_B$ surges, contracting $\delta d_{\text{MI}}(x_A, x_B; t)$ by $-3.340$ (near-critical) and $-7.360$ (paramagnetic).

3. **Effective Entanglement-Mediated Attraction:**
   Comparing the interacting two-body energy distribution $\delta E_i^{(AB)}(t)$ against the non-interacting single-body superposition $\delta E_i^{(A)}(t) + \delta E_i^{(B)}(t)$ isolates genuine two-body interaction dynamics:
   - Before the light cones overlap ($t \le 0.5$), $\Delta D_{\text{com}}(t) = D_{\text{com}}^{(AB)}(t) - D_{\text{com}}^{(A+B)}(t) = 0$ and $\Delta E_{\text{mid}}^{\text{int}}(t) \approx 0$ to causal precision.
   - Upon collision ($t \in [0.75, 4.0]$), the Voronoi energy-centroid separation pulls **inward** ($\Delta D_{\text{com}} < 0$: peaking at $-0.4629$ for $h_x=2.1$ and $-0.9712$ for $h_x=3.8$) while excess energy concentrates in the central interaction zone ($\Delta E_{\text{mid}}^{\text{int}} = +1.3975$ and $+5.4297$, respectively).
   - Notably, the near-critical vacuum initiates this attractive pull earlier (at $t = 1.0$, $\Delta D_{\text{com}} = -0.0499$ vs. $-0.0250$ in paramagnetic) due to its longer baseline correlation length, while also exhibiting a late-time finite-size elastic rebound ($\Delta D_{\text{com}} \to +0.523$ at $t=5.0$).
