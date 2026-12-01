# Hilbert-Space Fundamentalism: Spectral Obstructions & Exact Quantum Mereology

Research codebase, mathematical proofs, and C++20 simulation suite advancing **Sean M. Carroll's *Reality as a Vector in Hilbert Space* ([arXiv:2103.09780v1](https://arxiv.org/html/2103.09780v1))**.

## Main Discoveries

1. **Exact Equivalence of Quantum Mereology and Spectral Pauli-Weight Locality ([Theorem 1](docs/paper.md#L33)):** The Carroll–Singh short-time entanglement-generation functional $\mathcal{G}(U)$ over Haar-random product states equals an exact Pauli-weight spectral functional:
   $$\mathcal{G}(U) = \frac{4}{3}\sum_{\mu} w(\mu)\left(1 - 3^{-(w(\mu)-1)}\right)|c_\mu(U)|^2.$$
2. **Spectral Obstructions to $k$-Locality and Universal Entanglement Floor ([Theorem 2](docs/paper.md#L64)):** Via quantum hypercontractivity and a sharp $1$-local spectral kurtosis ceiling $\kappa_4(H_1) \le 3 - 2/N$, any spectrum with $\kappa_4(H) > 3 - 2/N$ enforces a strictly positive entanglement floor $\mathcal{G}^*(H) \ge \frac{16}{9}\Delta_1^*(H) > 0$, while spiked/projector spectra are provably obstructed from $k$-local factorizations.
3. **Riemannian Stationarity & Commuting-Layer Theorem ([Theorem 3](docs/paper.md#L101)):** On $U(D)$, $\operatorname{grad} F_\omega(U) = -\frac{2}{D}[H(U), \Phi_\omega(H(U))]U$. Hamiltonians with mutually commuting fixed-weight Pauli layers ($[H_w, H_{w'}]=0$) are simultaneous stationary points of $\mathcal{G}$ and $\Delta_k$ for all $\omega$.
4. **Exact Global Mereological Floor for Rank-1 Projectors ([Theorem 4](docs/paper.md#L121)):** Closed-form subset-purity decompositions of $\Delta_1(\psi)$, $\mathcal{G}_{\mathrm{bip}}(\psi)$, and $\mathcal{G}(\psi)$ prove unconditionally that product-state projectors uniquely minimize all three functionals over $U(2^N)$ for all $N \ge 1$.
5. **Quantum-to-Classical Collapse for Rank-$r$ Projectors ([Theorem 5](docs/paper.md#L153)):** Minimizing $\Delta_1(U)$ over $U(2^N)$ for a rank-$r$ projector reduces identically to the 1977 **Ahlswede–Katona minimum average Hamming distance problem** on $\{0,1\}^N$.
6. **Pure-Math Extensions ([Theorems 6–9](docs/track4_math_extensions.md)):**
   - **Theorem 6:** Product-state projectors uniquely minimize $\Delta_k(\psi)$ for $k = 2$ ($N \ge 3$), $k = 3$ ($N \ge 4$), and $k = N - 1$ ($N \ge 2$), closing all $N \le 5$ unconditionally ($4 \le k \le N - 2$ at $N \ge 6$ verified numerically to $\le 5.1 \times 10^{-15}$).
   - **Theorem 7:** Theorem 5's quantum-to-classical collapse **fails** at $k = 2$ for rank-$r$ projectors: explicit non-commuting $2$-local projectors at $N=3, r=3$ and $N=4, r=6$ achieve $\Delta_2 = 0 < \frac{1}{15}$, with strict quantum advantage also at $N=4, r \in \{5, 7\}$.
   - **Theorems 8 & 9:** Exact $1$-local Wasserstein collapse and deterministic Spectral Form Factor (SFF) obstruction detect GUE chaos where $\kappa_4 \approx 2$ fails ($k=1$); above the CPR threshold ($M(N,k)+1 < 2^N$, e.g., $k=2, N \ge 9$), Mehler's kernel + $\varepsilon$-net bounds prove $\Delta_k^*(\tilde{H}_{\mathrm{GUE}}) > 0$ with overwhelming probability while an explicit $N=9$ $2$-local counterexample rules out any $W_2$-continuous global moment/DOS obstruction.
7. **Numerical & Emergent-Physics Discoveries ([Experimental Results](docs/experimental_results.md), Tracks 1–3):**
   - Pure Carroll–Singh $\mathcal{G}(U)$ minimization on $U(16)$ collapses scrambled 3- and 4-body weight $\Delta_2$ from $0.77\text{–}0.81 \to \sim 0.003$, while homotopy optimization reaches $\Delta_2 \sim 10^{-10}\text{–}10^{-6}$.
   - **Quantum Darwinism ($N=14$, [Track 1](docs/track1_quantum_darwinism.md)):** Two-stage $S\text{–}O\text{–}E$ unitary branching ($\tau_D(1/e)=0.2513$) produces classical redundancy plateaus $I(S:F_f) \approx H(S) = 0.647\text{ nats}$ and $I(O:F_f) \approx H(O) = 0.656\text{ nats}$ across $f \in [0.25, 0.833]$.
   - **Two-Body Emergent Gravity ($3\times 4$, [Track 2](docs/track2_twobody_gravity.md)):** Forman–Ricci curvature ripples propagate inside the Lieb–Robinson cone ($v_{\text{ripple}}/v_{\text{LR}} = 0.904$ near-critical, $0.741$ paramagnetic), collide in central curvature wells ($\delta R_{\text{mid}} = -9.59$ and $-18.02$), contract emergent MI distances, and produce effective centroid attraction ($\min \Delta D_{\text{com}} = -0.463$ and $-0.971$).
   - **Page–Wootters Emergent Time ($N=12$, [Track 3](docs/track3_page_wootters.md)):** A timeless Wheeler–DeWitt state ($\|\hat{C}|\Psi\rangle\| = 6.57 \times 10^{-15}$) reproduces exact Schrödinger evolution ($1 - F \le 8.9 \times 10^{-16}$) and a unidirectional thermodynamic arrow ($S_{\text{Sys}}: 0 \to 1.365\text{ nats}$, $I(\text{Mem}:\text{Sys}): 0 \to 1.123\text{ nats}$) from a $t=0$ Past Hypothesis.

## Project Structure

- [`docs/synthesis_and_roadmap.md`](docs/synthesis_and_roadmap.md) — Executive synthesis of Theorems 1–9, Tracks 1–4, implications for reality, and open questions
- [`docs/paper.md`](docs/paper.md) — Full mathematical paper and rigorous proofs of Theorems 1–5
- [`docs/experimental_results.md`](docs/experimental_results.md) — Quantitative verification tables and analysis (Experiments 1–5)
- [`docs/emergent_spacetime_ether.md`](docs/emergent_spacetime_ether.md) — 3D emergent spacetime, entanglement gravity, light-cone causality, and Toric Code qubit ether (Experiments A–D)
- [`docs/track1_quantum_darwinism.md`](docs/track1_quantum_darwinism.md) — Track 1: $N=14$ decoherence branching & Quantum Darwinism plateau ([`fig5_quantum_darwinism.png`](results/plots/fig5_quantum_darwinism.png))
- [`docs/track2_twobody_gravity.md`](docs/track2_twobody_gravity.md) — Track 2: $3\times 4$ two-body curvature waves & effective attraction ([`fig6_twobody_gravity.png`](results/plots/fig6_twobody_gravity.png))
- [`docs/track3_page_wootters.md`](docs/track3_page_wootters.md) — Track 3: $N=12$ Page–Wootters emergent time & arrow of time ([`fig7_page_wootters.png`](results/plots/fig7_page_wootters.png))
- [`docs/track4_math_extensions.md`](docs/track4_math_extensions.md) — Track 4: Theorems 6–9 proofs, counterexamples, and GUE spectral obstructions
- [`results/plots/dashboard.html`](results/plots/dashboard.html) — Interactive offline 3D HTML5 Canvas explorer + SVG/PNG figures (`fig1`–`fig7`)
- [`src/pauli_transform.hpp`](src/pauli_transform.hpp) — $O(N \cdot 4^N)$ Fast Walsh–Hadamard Pauli transform and $\Phi_\omega$ operator
- [`src/mereology_engine.hpp`](src/mereology_engine.hpp) — Riemannian Barzilai–Borwein optimizer with Cayley retraction on $U(D)$ and Theorem 2 spectral obstruction evaluator
- [`src/emergent_geometry.hpp`](src/emergent_geometry.hpp) — Ground-state mutual information and Cao–Carroll–Michalakis emergent distance analyzer
- [`src/spacetime_ether.hpp`](src/spacetime_ether.hpp) — Matrix-free Krylov/Lanczos solver ($N=12\text{–}14$), 3D MDS embedding, and Forman–Ricci curvature
- [`src/main.cpp`](src/main.cpp) — 5-experiment spectral locality & rank-$r$ projector driver
- [`src/spacetime_sim.cpp`](src/spacetime_sim.cpp) — 3D spacetime, gravity backreaction, light-cone, and Toric Code driver
- [`src/quantum_darwinism_sim.cpp`](src/quantum_darwinism_sim.cpp) — $N=14$ decoherence branching & Quantum Darwinism driver
- [`src/twobody_gravity_sim.cpp`](src/twobody_gravity_sim.cpp) — $3\times 4$ two-body curvature wave & attraction driver
- [`src/page_wootters_sim.cpp`](src/page_wootters_sim.cpp) — $N=12$ Page–Wootters Wheeler–DeWitt & arrow-of-time driver
- [`tests/test_theorems.cpp`](tests/test_theorems.cpp) — Automated theorem verification suite (Theorems 1–5)
- [`tests/test_extensions.cpp`](tests/test_extensions.cpp) — Automated theorem & counterexample verification suite (Theorems 6–9)
- [`scripts/visualize_spacetime.py`](scripts/visualize_spacetime.py), [`viz_darwinism.py`](scripts/viz_darwinism.py), [`viz_twobody_gravity.py`](scripts/viz_twobody_gravity.py), [`viz_page_wootters.py`](scripts/viz_page_wootters.py) — Zero-dependency SVG/PNG/HTML5 plot generators
- [`scripts/analyze_results.py`](scripts/analyze_results.py) — Invariant auditor, compact digest generator (`results/digest.txt`), and table sync for `docs/experimental_results.md`
- [`scripts/run_pipeline.sh`](scripts/run_pipeline.sh) — Token-efficient build/test/sim/audit wrapper logging verbose output to `results/last_run.log`
- [`.agents/hooks.json`](.agents/hooks.json) — Non-blocking Antigravity lifecycle hooks (`SessionStart` digest injection + `PostToolUse` test/table sync via `scripts/hook_session_start.py` and `scripts/hook_post_edit.py`)
- [`results/`](results/) — Generated `.csv` datasets, `digest.txt`, and `summary.txt`

## Build & Run

Requires `g++` (C++20) and LAPACK/BLAS (`-llapack -lblas`).

```bash
./scripts/run_pipeline.sh   # Run tests + simulation + invariant audit and print compact digest
make test                   # Build and run Theorem 1-5 verification suite
make test_extensions        # Build and run Theorem 6-9 verification suite
make sim                    # Build and run spectral locality & projector experiments
make spacetime              # Build and run 3D spacetime, gravity & qubit ether (N=12..14)
make darwinism              # Build and run N=14 Quantum Darwinism branching simulation
make twobody                # Build and run 3x4 two-body curvature wave & attraction simulation
make page_wootters          # Build and run N=12 Page-Wootters emergent time simulation
make viz                    # Generate all SVG/PNG plots (fig1-fig7) and dashboard.html
make analyze                # Audit CSVs, refresh results/digest.txt, and sync docs tables
```
