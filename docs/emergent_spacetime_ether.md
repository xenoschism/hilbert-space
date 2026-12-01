# 3D Emergent Spacetime, Entanglement Gravity, and the Qubit Ether

This document summarizes our expansion of the Hilbert-space fundamentalism framework ([`docs/paper.md`](paper.md)) into **3D spatial geometry**, **emergent gravity backreaction**, **causal light-cone propagation**, and **emergent gauge defects** using a matrix-free C++20 Krylov/Lanczos engine ([`src/spacetime_ether.hpp`](../src/spacetime_ether.hpp), [`src/spacetime_sim.cpp`](../src/spacetime_sim.cpp)) on $N = 12\text{–}14$ qubits ($D = 4{,}096\text{–}16{,}384$).

Interactive offline 3D explorer: [`results/plots/dashboard.html`](../results/plots/dashboard.html) (total C++ runtime: `0.873 s`).

---

## 1. Experiment A: Emergent 3D Space ($2 \times 2 \times 3$ Lattice, $N = 12, D = 4{,}096$)

For the gapped 3D Transverse-Field Ising vacuum $H = -\sum_{\langle i,j\rangle} Z_i Z_j - 2.5\sum_i X_i - 0.1\sum_i Z_i$ ($E_0 = -32.8501$, Lanczos residual $9.34 \times 10^{-8}$):
- **Exact Topology Recovery:** Pairwise mutual information exhibits a clean spectral gap between nearest-neighbor lattice edges ($I(i:j)/I_{\max} \in [0.923, 1.000]$) and non-adjacent pairs ($I(i:j)/I_{\max} \le 0.558$). Thresholding at $0.70\,I_{\max}$ recovers all $20$ edges of the 3D lattice with **0 mismatches out of 66 pairs**.
- **3D MDS Embedding:** Classical Multidimensional Scaling on the emergent metric $d(i, j) = -\ln(I(i:j)/I_{\max})$ places **100.0% of positive metric variance in 3D** (`1D: 63.6%`, `2D: 81.8%`, `3D: 100.0%`), achieving Pearson correlation **$r = 0.991568$** against true 3D Euclidean distances and Procrustes coordinate RMSE **$0.07726$**.

![Emergent 3D Space](../results/plots/fig1_emergent_3d_space.png)

---

## 2. Experiment B: Emergent Gravity Backreaction & Ricci Curvature

A key subtlety verified in simulation: a purely local unitary pulse $e^{-i\theta Y_{x_0}}|\psi_0\rangle$ leaves all single-qubit entropies $S_i$ and mutual informations $I(i:j)$ invariant by local unitary invariance. Allowing the interacting vacuum medium to evolve dynamically for $\tau = 0.5$ under $H$, $|\psi(\theta)\rangle = e^{-i H \tau} e^{-i\theta Y_{x_0}}|\psi_0\rangle$, produces genuine gravitational-like backreaction centered at $x_0 = \text{node } 4$ (`(0,0,1)`):
- At $\theta = \pi/2$ ($\delta E = 7.33484$): total entanglement shifts by $\delta S_{\text{tot}} = +1.56779$, local incident vacuum-normalized distance contracts by $\delta \bar{d}_{\text{loc}} = -1.05044$, and Forman–Ricci scalar curvature forms a sharp negative curvature well $\delta R_{x_0} = -14.5808$ ($\delta R_{\text{tot}} = -26.404$).
- **Spatial Decay Profile:** $\delta S_i$ decays monotonically with 3D Euclidean distance from the energy source ($+0.4569$ at $r=0$; $+0.2195, +0.1688$ at $r=1$; $+0.0680, +0.0392$ at $r=\sqrt{2}$; $+0.0115$ at $r=\sqrt{3}$).

![Emergent Gravity Response](../results/plots/fig2_emergent_gravity.png)

---

## 3. Experiment C: Quantum Ether Causality & Light Cone ($N = 14, D = 16{,}384$)

Evolving a localized excitation $Z_6|\psi_0\rangle$ at the center of a $14$-qubit chain ($H = -\sum Z_i Z_{i+1} - 1.5\sum X_i$, $E_0 = -23.223$) over $t \in [0, 5.0]$ via $14$-step Krylov exponentials (`max norm drift = 7.33e-15`) produces a sharp causal light cone in both $|\langle X_j(t)\rangle - \langle X_j\rangle_0|$ and the entanglement wake $\delta S_j(t)$, with emergent Lieb–Robinson speed **$v_{\text{LR}} \approx 2.54$ sites/unit-time**.

![Quantum Ether Light Cone](../results/plots/fig3_ether_lightcone.png)

---

## 4. Experiment D: Qubit Ether & Emergent Gauge Defects ($2 \times 3$ Toric Code, $N = 12$)

Simulating a perturbed $2 \times 3$ Toric Code ($H = -\sum_v A_v - \sum_p B_p - 0.15\sum_e (X_e + Z_e)$, $E_0 = -12.2068$) models how gauge charges and fluxes emerge as collective topological defects ("whirls") of the entangled qubit ether:
- Applying $Z_0$ creates an **electric $e$-anyon pair** ($\delta E = 3.9741$), flipping adjacent vertex stars from $\langle A_v\rangle \approx +0.98$ to $-0.9820$ while leaving plaquettes unperturbed ($\langle B_p\rangle \approx +0.98$).
- Applying $X_0$ creates a **magnetic $m$-anyon pair** ($\delta E = 3.9526$), flipping adjacent plaquettes to $\langle B_p\rangle = -0.9820$ while leaving vertex stars at $+0.98$.

![Toric Code Qubit Ether](../results/plots/fig4_toric_ether.png)
