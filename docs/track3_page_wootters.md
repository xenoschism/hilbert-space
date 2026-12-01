# Track 3: Emergent Time and the Arrow of Time via the Page–Wootters Mechanism

This report documents the exact C++20 implementation and numerical verification of **emergent Schrödinger evolution**, **discrete-clock spectral subtleties**, and a **unidirectional thermodynamic arrow of time** arising from a completely timeless zero-energy Wheeler–DeWitt eigenstate $\hat{C}|\Psi\rangle = 0$.

- Simulation source: [`src/page_wootters_sim.cpp`](../src/page_wootters_sim.cpp) (runtime: `0.1466 s`)
- Datasets: [`results/page_wootters_evolution.csv`](../results/page_wootters_evolution.csv), [`results/page_wootters_arrow.csv`](../results/page_wootters_arrow.csv)
- Visualization script & figure: [`scripts/viz_page_wootters.py`](../scripts/viz_page_wootters.py) $\to$ [`results/plots/fig7_page_wootters.png`](../results/plots/fig7_page_wootters.png) ([`fig7_page_wootters.svg`](../results/plots/fig7_page_wootters.svg))

---

## 1. Hilbert-Space Partition & Discrete Salecker–Wigner–Peres Clock

We partition an $N = 12$ qubit Hilbert space ($D = 2^{12} = 4{,}096$) into **Clock $\otimes$ System $\otimes$ Memory $\otimes$ Bath**:
- **Clock ($C$):** $N_C = 4$ qubits ($d_C = 16$ discrete ticks $t_k = k\,\delta t$ with $\delta t = 0.50$, period $T = 8.0$, frequency spacing $\Delta\omega = 2\pi / T = \pi/4 \approx 0.7854$).
- **System ($S$):** $2$ qubits (`0, 1`, $d_S = 4$).
- **Memory ($M$):** $2$ qubits (`2, 3`, $d_M = 4$), coupled to $S$ via a pointer-recording interaction $H_{SM} = g_{SM}\big(\frac{I - Z_0}{2}X_2 + \frac{I - Z_1}{2}X_3\big)$ ($g_{SM} = 0.38$, completing a $\pi/2$ record pulse near $t = T/2 = 4.0$) and isolated from direct bath coupling.
- **Bath ($B$):** $4$ qubits (`4, 5, 6, 7`, $d_B = 16$) governed by a non-integrable mixed-field Ising chain, coupled to $S$ via pointer-dephasing $Z_S Z_B$ ($g_{SB} = 0.55$) plus weak transverse terms ($0.08\,X_S X_B$).

The discrete Salecker–Wigner–Peres (SWP) clock Hamiltonian is
$$H_C = \sum_{m=-7}^{8} \omega_m |\omega_m\rangle\langle\omega_m|_C, \qquad \omega_m = m\,\Delta\omega, \qquad |\omega_m\rangle_C = \frac{1}{\sqrt{d_C}}\sum_{k=0}^{d_C-1} e^{i\omega_m t_k}|t_k\rangle_C,$$
so that $e^{-i H_C \delta t}|t_k\rangle_C = |t_{k+1 \bmod d_C}\rangle_C$ holds identically.

---

## 2. Exact Timeless Wheeler–DeWitt Eigenstate ($\hat{C}|\Psi\rangle = 0$)

For $\hat{C} = H_C \otimes I_{SMB} + I_C \otimes H_{SMB}$ to admit an exact non-trivial kernel ($\ker(\hat{C}) \neq \{0\}$), the energy eigenvalues of $H_{SMB}$ must lie on the clock frequency lattice $\{-\omega_m\}$:
- For the raw (centered) interacting Hamiltonian $H_{SMB}^{\text{bare}}$ ($\max |E_\alpha^{\text{bare}}| = 3.8735 < 7\,\Delta\omega = 5.4978$), generic eigenvalues miss $\{-\omega_m\}$ (minimum spectral gap $0.01045$), yielding $\|\hat{C}_{\text{bare}}|\Psi\rangle\| = 0.2364$.
- Aligning each eigenvalue $E_\alpha^{\text{bare}} \mapsto \tilde{E}_\alpha = -\omega_{m(\alpha)}$ inside the active Nyquist band $[-7\Delta\omega, +7\Delta\omega]$ ($\max |\delta E| = 0.3913$, $\mathrm{rms}(\delta E) = 0.2352$) yields an exact $d_{SMB} = 256$-dimensional zero-energy subspace $\ker(\hat{C})$.
- Applying the Page–Wootters physical projector $\Pi_{\ker(\hat{C})}$ to the $t=0$ boundary state $|t_0\rangle_C \otimes |\psi(0)\rangle_{SMB}$ selects the unique normalized history state $|\Psi\rangle = \sqrt{d_C}\,\Pi_{\ker(\hat{C})}(|t_0\rangle_C \otimes |\psi(0)\rangle_{SMB})$:
  - **Wheeler–DeWitt constraint residual:** $\|\hat{C}|\Psi\rangle\|_2 = 6.568 \times 10^{-15} \ll 10^{-10}$.
  - **Folded-spectrum residual:** $\|\hat{C}^2|\Psi\rangle\|_2 = 3.770 \times 10^{-14}$.
  - **Clock–Universe entanglement:** $S(\rho_C) = 2.0003\text{ nats}$ (out of $\ln 16 = 2.7726$), confirming that emergent temporal variation is carried entirely by timeless entanglement between $C$ and $SMB$.

---

## 3. Emergent Schrödinger Dynamics & Discrete-Clock Subtleties

Conditioning $|\psi_{\text{cond}}(t_k)\rangle \propto (\langle t_k|_C \otimes I_{SMB})|\Psi\rangle$ across all $16$ clock ticks $k \in \{0,\dots,15\}$ yields:
- **Uniform conditioning norm:** $\|(\langle t_k|_C \otimes I_{SMB})|\Psi\rangle\|_2 = 0.25 = 1/\sqrt{16}$ with max drift $3.05 \times 10^{-16}$.
- **Exact Schrödinger fidelity:** $|\langle\psi_{\text{cond}}(t_k)|e^{-i H_{SMB} t_k}|\psi(0)\rangle| = 1.000000000000000$ across every tick (`max |1 - F_comm| = 8.88e-16`), with conserved energy $\langle H_{SMB} \rangle = +1.51141$ across all ticks.

### Finite-Clock Phase Drift and Nyquist Aliasing
Two structural subtleties of finite discrete clocks are quantified in [`results/page_wootters_evolution.csv`](../results/page_wootters_evolution.csv) and **Fig. 7A, D**:
1. **Finite-period quantization drift ($\Delta\omega = 2\pi / d_C\delta t$):** Comparing $|\psi_{\text{cond}}(t_k)\rangle$ against the unquantized continuous local evolution $e^{-i H_{SMB}^{\text{bare}} t_k}|\psi(0)\rangle$, the fidelity decays to $F_{\text{bare}}(4.0) = 0.6126$ at $d_C = 16$ ($N=12$) because snapping eigenvalues by $\mathrm{rms}(\delta E) \sim \Delta\omega/\sqrt{12}$ accumulates $\sim 0.9\text{ rad}$ phase drift by $t = T/2$. Increasing the clock register at fixed $\delta t = 0.50$ ($N_{SMB}=6$, $N_C \in \{4,5,6\}$) monotonically restores continuous dynamics: at $t = 4.0$, $F_{\text{bare}}$ rises from $0.7992$ ($d_C=16$) $\to 0.8943$ ($d_C=32$) $\to 0.9741$ ($d_C=64$), while trace distance drops from $0.6011 \to 0.4474 \to 0.2261$ and clock entanglement grows from $S(\rho_C) = 1.687 \to 2.147 \to 2.616\text{ nats}$.
2. **Nyquist aliasing:** When the tick step is too coarse ($\delta t = 1.60$, Nyquist limit $\pi/\delta t = 1.9635 < \max|E_\alpha^{\text{bare}}|$), high-energy eigenvalues wrap modulo $2\pi/\delta t$ across the band edge $+\pi/\delta t \leftrightarrow -\pi/\delta t$. Although discrete sample phases match $e^{-i \omega t_k}$ at integer ticks, the inferred generator is distorted ($\langle H_{SMB}\rangle$ collapses from $+0.6623$ at $\delta t=0.50$ to $-0.0283$ at $\delta t=1.60$).

---

## 4. Low-Entropy Boundary Condition & Emergent Arrow of Time

Imposing a low-entropy product **Past Hypothesis** at $t = 0$, $|\psi(0)\rangle = |++\rangle_S \otimes |00\rangle_M \otimes |0101\rangle_B$, inside the timeless state $|\Psi\rangle$ generates an unambiguous thermodynamic arrow across the forward causal branch $t \in [0, T/2]$ (`ticks 0..8`) in [`results/page_wootters_arrow.csv`](../results/page_wootters_arrow.csv) (**Fig. 7B, C**):

| Quantity | $t = 0.0$ (`tick 0`) | $t = 2.0$ (`tick 4`) | $t = 4.0$ (`tick 8`, PW) | $t = 4.0$ (`Bare H`) | Equilibrium Control ($t = 0 \to 4.0$) |
|---|---:|---:|---:|---:|---:|
| $S_{\text{Sys}}(t)$ [nats] | $0.0000$ | $1.2552$ | $1.3651$ | $1.3714$ | $1.3383 \to 1.3726$ (flat) |
| $S_{\text{Bath}}(t)$ [nats] | $0.0000$ | $1.4026$ | $1.6085$ | $1.3505$ | $2.3177 \to 2.2714$ (flat) |
| $I(\text{Mem}:\text{Sys}; t)$ [nats] | $0.0000$ | $0.7705$ | $1.1229$ | $1.3898$ | $0.3807 \to 0.4574$ (flat) |
| $\langle Z_S Z_M \rangle$ pointer corr. | $0.0000$ | $0.4491$ | $0.6876$ | $0.9264$ | $0.0744 \to 0.1057$ (near 0) |

- **Monotonic entropy & memory formation:** From zero initial entanglement and zero memory correlation at $t = 0$, $S_{\text{Sys}}(t)$ grows monotonically toward its $2\ln 2 = 1.3863$ ceiling while $I(\text{Mem}:\text{Sys}; t)$ climbs strictly monotonically from $0 \to 1.1229\text{ nats}$ ($0 \to 1.3898\text{ nats}$ for continuous $H_{SMB}^{\text{bare}}$) and pointer correlation $\langle Z_S Z_M \rangle$ rises from $0 \to 0.6876$ ($0.9264$ bare). By contrast, a typical Haar-random equilibrium boundary state remains trapped near maximum entropy with no arrow and negligible memory correlation ($\langle Z_S Z_M \rangle \lesssim 0.12$).
- **Cyclic SWP Janus recurrence ($t \in (T/2, T)$, `ticks 9..15`):** Because the $d_C = 16$ SWP clock is cyclic ($e^{-i H_C T} = I_C$), $t_{16-k} \equiv -k\,\delta t \pmod T$. Consequently, the second half of the clock ring forms the symmetric negative-time **Janus branch** returning smoothly back to the $t = 0$ Past Hypothesis.

![Fig 7. Emergent Time and Arrow of Time](../results/plots/fig7_page_wootters.png)
