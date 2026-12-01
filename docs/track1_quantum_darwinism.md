# Track 1: Emergent Observers, Decoherence Branching, and Quantum Darwinism

This report documents the $N = 14$ ($D = 16{,}384$) unitary wavefunction simulation demonstrating how a single non-collapsing state vector $|\psi(t)\rangle$ branches into non-interfering classical pointer worlds and proliferates redundant classical records across an environment, implemented in [`src/quantum_darwinism_sim.cpp`](../src/quantum_darwinism_sim.cpp) (compiled to `build/darwinism_sim`, total runtime `8.490 s`).

---

## 1. Model & Hilbert-Space Partition

We partition $N = 14$ qubits ($D = 2^{14} = 16{,}384$) into:
- **System $S$** ($1$ qubit, $q_0$),
- **Observer $O$** ($1$ qubit, $q_1$),
- **Environment $E$** ($12$ qubits, $q_2, \dots, q_{13}$).

The universe is initialized in an unentangled, asymmetric superposition of $S$ coupled to blank $O$ and $E$ registers:
$$|\psi(0)\rangle = (\alpha|0\rangle_S + \beta|1\rangle_S) \otimes |0\rangle_O \otimes |0\dots 0\rangle_E, \qquad \alpha = \sqrt{0.35},\; \beta = \sqrt{0.65},$$
giving target pointer entropy $H_{\text{target}}(S) = -0.35\ln 0.35 - 0.65\ln 0.65 = 0.647447\text{ nats}$ and initial off-diagonal coherence $|\rho_{S,01}(0)| = \|\rho_{SO}^{(01)}(0)\|_F = \sqrt{0.35\times 0.65} = 0.476970$.

Evolution uses matrix-free $18$-step Krylov exponentials (`krylov_evolve_step` from [`src/spacetime_ether.hpp`](../src/spacetime_ether.hpp)) with $\Delta t = 0.025$ over $t \in [0, 2.50]$ ($100$ steps):
1. **Pre-measurement window ($t \in [0, t_{\text{meas}}]$, $t_{\text{meas}} = 0.10$):** $H_1 = H_{SO} + H_{OE} + H_E$, where
   $$H_{SO} = \frac{g_{SO}}{2}(I - Z_S)\otimes Y_O, \qquad g_{SO} = \frac{\pi}{2 t_{\text{meas}}} = 5\pi.$$
   Because $[H_{SO}, Z_S] = 0$, $Z_S$ is an exact pointer observable of $S$.
2. **Environment decoherence ($t > 0.10$):** $H_2 = H_{OE} + H_E$, with heterogeneous $O\text{–}E$ couplings and weak intra-environment Ising coupling ($J_E = 0.05$):
   $$H_{OE} = \sum_{j=0}^{11} g_{2+j}\, Z_O \otimes X_{2+j}, \quad g_{2+j} = 0.45 + 0.040 j + 0.06\sin(1.7 j), \qquad H_E = 0.05 \sum_{k=2}^{12} Z_k Z_{k+1}.$$

---

## 2. Numerical Invariants

All exact unitary and reduced-entropy invariants pass to machine precision across the full $N = 14$ trajectory:
- **Unitary norm conservation:** $\max_{t} |\|\psi(t)\| - 1| = 1.366 \times 10^{-14}$ ($< 10^{-10}$).
- **Exact pointer preservation on $S$:** $\max_{t} |\langle (I - Z_S)/2 \rangle_t - 0.65| = 1.743 \times 10^{-14}$.
- **Schmidt-reduced entropy validation:** `subset_entropy` (using Schmidt symmetry $S(\rho_A) = S(\rho_{A^c})$ so $\dim(\rho_{\text{small}}) \le 2^7 = 128$) agrees with direct `reduced_density_1`/`reduced_density_2` diagonalizations to $2.220 \times 10^{-16}$.

---

## 3. Two-Stage Branching & Decoherence Timescale

Data in [`results/darwinism_coherence.csv`](../results/darwinism_coherence.csv) cleanly separates local $S\text{–}O$ entanglement from global $SO\text{–}E$ branch decoherence:

1. **Stage 1 — Pre-Measurement ($t = 0 \to 0.10$):**
   - $S$ and $O$ correlate in the $Z$ pointer basis: $\langle Z_S Z_O\rangle$ rises from $-0.30000$ to $+0.97118$, while single-system coherence drops from $|\rho_{S,01}| = 0.47697$ to $0.00833$.
   - Quantum mutual information peaks at $I(S:O) = 1.17981\text{ nats}$ ($\approx 2 H(S)$ minus residual $O\text{–}E$ leakage during the gate).
   - **Crucially, the composite $SO$ system remains coherent:** the off-diagonal $S$-block Frobenius norm $\|\rho_{SO}^{(01)}(0.10)\|_F = 0.45889$ retains $96.2\%$ of its initial value.

2. **Stage 2 — Environment Branching ($t > 0.10$):**
   - Coupling to $E$ orthogonalizes the environmental branch states, driving $\|\rho_{SO}^{(01)}(t)\|_F$ from $0.45889$ ($t = 0.10$) down to $0.23406$ ($t = 0.30$), $0.04379$ ($t = 0.50$), $0.01402$ ($t = 0.60$), and a floor of $0.00833$ ($t \in [1.00, 1.50]$), with a small mesoscopic finite-$N_E$ partial revival ($0.03176$ at $t = 2.325$).
   - **Branching timescale** (measured relative to $t_{\text{meas}} = 0.10$):
     $$\tau_D(1/e) = 0.2513 \quad (t = 0.3513), \qquad t_{1/2} = 0.2035 \quad (t = 0.3035).$$
   - Simultaneously, $I(S:O)$ decays from quantum entanglement ($1.17981$) to the classical correlation plateau $0.58729\text{ nats}$.

---

## 4. Quantum Darwinism Redundancy Plateau

In [`results/darwinism_plateau.csv`](../results/darwinism_plateau.csv), mutual informations $I(S:F_f)$, $I(O:F_f)$, and $I(SO:F_f)$ are averaged over environment fragments $F_f \subset E$ of fraction $f = |F| / |E|$ ($|E| = 12$; exact enumeration for $m \in \{0, 1, 11, 12\}$ and $24$ random subsets per size for $m \in \{2, \dots, 10\}$):

| Snapshot $t$ | $f = 1/12$ ($m=1$) | $f = 0.25$ ($m=3$) | $f = 0.50$ ($m=6$) | $f = 0.75$ ($m=9$) | $f = 1.00$ ($m=12$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **$t = 0.10$** $I(S:F_f)$ | $0.0149 \pm 0.0050$ | $0.0381 \pm 0.0054$ | $0.0647 \pm 0.0063$ | $0.0921 \pm 0.0046$ | $0.1148$ |
| **$t = 0.30$** $I(S:F_f)$ | $0.1162 \pm 0.0357$ | $0.2432 \pm 0.0252$ | $0.3915 \pm 0.0244$ | $0.4893 \pm 0.0197$ | $0.5634$ |
| **$t = 0.60$** $I(S:F_f)$ | $0.3316 \pm 0.0817$ | $0.5383 \pm 0.0302$ | $0.6387 \pm 0.0102$ | $0.6718 \pm 0.0055$ | $0.7066$ |
| **$t = 1.00$** $I(S:F_f)$ | $0.5273 \pm 0.0647$ | $0.6191 \pm 0.0062$ | $0.6479 \pm 0.0051$ | $0.6751 \pm 0.0056$ | $0.7073$ |
| **$t = 1.00$** $I(O:F_f)$ | $0.5724 \pm 0.0686$ | $0.6545 \pm 0.0015$ | $0.6559 \pm 0.00001$ | $0.6563 \pm 0.0005$ | $0.7245$ |
| **$t = 1.00$** $I(SO:F_f)$ | $0.5836 \pm 0.0723$ | $0.6874 \pm 0.0065$ | $0.7166 \pm 0.0051$ | $0.7457 \pm 0.0079$ | $1.4318$ |

Key signatures at $t = 1.00$ ($H(S) = 0.64730\text{ nats}$, $H(O) = 0.65591\text{ nats}$, $S_{SO} = 0.71592\text{ nats}$):
- **Redundancy plateau:** Already by $f = 0.25$ ($3$ of $12$ environment qubits), $I(S:F_f) = 0.6191$ ($95.6\%$ of $H(S)$) and $I(O:F_f) = 0.6545$ ($99.8\%$ of $H(O)$). Across $f \in [0.25, 0.833]$, $I(O:F_f)$ holds an ultra-flat plateau $[0.6545, 0.6581]$ and $I(S:F_f)$ tracks $H(S)$ ($0.6479 \pm 0.0051$ at $f = 0.50$).
- **Global quantum discord jump:** $I(SO:F_f)$ sits on the classical plateau for $f \in [0.25, 0.833]$ and jumps sharply to $2 S_{SO} = 1.4318\text{ nats}$ only at $f = 1.00$, confirming that quantum coherence between pointer branches is hidden in global multi-qubit correlations while classical pointer outcomes are redundantly accessible to small, independent observers.

![Quantum Darwinism and Decoherence Branching](../results/plots/fig5_quantum_darwinism.png)
