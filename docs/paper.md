# Spectral Obstructions, Exact Quantum Mereology, and Emergent Locality in Hilbert-Space Fundamentalism

**Abstract.** In *Reality as a Vector in Hilbert Space* (arXiv:2103.09780v1), Sean M. Carroll proposes that fundamental physical reality consists solely of a state vector $|\psi(t)\rangle$ evolving by the Schrödinger equation in a bare Hilbert space $\mathcal{H}$, with subsystems, $k$-local interactions, and spatial geometry emerging from the energy eigenspectrum $\{E_\alpha\}$ of the Hamiltonian $H$. We establish five exact mathematical results that turn this program into a quantitative spectral theory and verify them in a compiled C++20 simulation:

1. **Exact Equivalence of Quantum Mereology and Spectral Pauli-Weight Locality (Theorem 1).** We prove that the Carroll–Singh mereological functional $\mathcal{G}(U)$—the sum over single-qubit bipartitions of the Haar-averaged initial linear-entropy acceleration over all fully factorized product states—equals an exact spectral Pauli-weight functional:
   $$\mathcal{G}(U) = \frac{4}{3} \sum_{\mu} w(\mu)\left(1 - 3^{-(w(\mu)-1)}\right) |c_\mu(U)|^2,$$
   with an exact bipartite-Haar companion $\mathcal{G}_{\mathrm{bip}}(U) = \frac{2^{N+1}}{3(2^{N-1}+1)} \sum_{w(\mu) \ge 2} w(\mu) |c_\mu(U)|^2$.
2. **Spectral Obstruction to $k$-Locality and Universal Entanglement Floor (Theorem 2).** Using quantum hypercontractivity of the depolarizing semigroup and Minkowski's inequality in normalized Schatten $p$-norms $\|H\|_p$, we derive rigorous spectral lower bounds on the non-$k$-local fraction $\Delta_k^*(H) = \inf_U \Delta_k(U)$ and prove a sharp $1$-local spectral kurtosis ceiling $\kappa_4(H_1) \le 3 - 2/N$. Consequently, any spectrum with $\kappa_4(H) > 3 - 2/N$ faces a strictly positive entanglement-generation floor $\mathcal{G}^*(H) \ge \frac{16}{9}\Delta_1^*(H) > 0$, while rank-$r$ gapped/projector spectra are provably obstructed from $k$-local factorizations.
3. **Riemannian Stationarity and Commuting-Layer Theorem (Theorem 3).** We derive the exact Riemannian gradient of any Pauli-weight functional $F_\omega(U)$ on $U(D)$, $\operatorname{grad} F_\omega(U) = -\frac{2}{D}[H(U), \Phi_\omega(H(U))]U$, proving that any Hamiltonian with mutually commuting fixed-weight Pauli layers ($[H_w, H_{w'}] = 0$, e.g., classical Ising spin glasses and stabilizer Hamiltonians) is a simultaneous critical point for all weight functions $\omega$.
4. **Exact Global Mereological Floor for Rank-1 Projectors (Theorem 4).** By evaluating a Pauli-weight generating function $F_\psi(p)$ at $p \in \{0, 1/3, 1\}$ using purity duality $\operatorname{Tr}(\rho_S^2) = \operatorname{Tr}(\rho_{\bar{S}}^2)$, we prove exact closed-form decompositions of $\Delta_1(\psi)$, $\mathcal{G}_{\mathrm{bip}}(\psi)$, and $\mathcal{G}(\psi)$ in terms of subset linear entropies $S_L(\rho_S)$, proving unconditionally that product-state projectors are the unique global minimizers of all three functionals over $U(2^N)$ for all $N \ge 1$.
5. **Exact Quantum-to-Classical Collapse for Rank-$r$ Projectors (Theorem 5).** We prove that minimizing the $1$-local obstruction $\Delta_1(U)$ over all unitary factorizations $U \in U(2^N)$ of a rank-$r$ projector collapses identically to a classical computational-basis subset problem—yielding an exact equivalence to the 1977 **Ahlswede–Katona minimum average Hamming distance problem** on $\{0,1\}^N$.

Our C++20 simulations confirm every theorem to machine precision (Theorems 4 and 5 verified to $10^{-16}\text{–}10^{-15}$), demonstrate spontaneous collapse of the non-2-local fraction $\Delta_2$ from $\approx 0.77\text{–}0.81$ down to $\sim 10^{-10}\text{–}10^{-6}$ (and to $\sim 0.003$ under pure $\mathcal{G}(U)$ minimization) for scrambled 1D Ising and Heisenberg spectra at $N=4$, and reveal two distinct mechanisms of nonlocality across the spectrum-to-locality phase diagram.

---

## 1. Introduction & Setup

In Carroll's *Hilbert-space fundamentalism* (arXiv:2103.09780v1), the fundamental ontology is a pair $(\mathcal{H}, H)$ together with $|\psi(t)\rangle = e^{-iHt}|\psi(0)\rangle$ on a finite-dimensional Hilbert space $\mathcal{H} \cong \mathbb{C}^D$ with $D = 2^N$. Because $\mathcal{H}$ carries no built-in tensor product decomposition, a Tensor Product Structure (TPS) $\mathcal{T}: \mathcal{H} \xrightarrow{\sim} (\mathbb{C}^2)^{\otimes N}$ is specified up to local $SU(2)^{\otimes N}$ and qubit permutations by a unitary change of basis $U \in U(D)$ relative to a fixed eigenbasis of $H$:
$$H(U) = U \Lambda U^\dagger = \sum_{\mu \in \{0,1,2,3\}^N} c_\mu(U)\, P_\mu, \qquad \Lambda = \operatorname{diag}(E_1, \dots, E_D),$$
where $P_\mu = \bigotimes_{j=0}^{N-1} \sigma_{\mu_j}^{(j)}$ are the $4^N$ Hermitian $N$-qubit Pauli operators ($\sigma_0 = I, \sigma_1 = X, \sigma_2 = Y, \sigma_3 = Z$), and $w(\mu) = |\{j : \mu_j \neq 0\}|$ is the Pauli weight. Without loss of generality we shift and rescale $H$ so that it is traceless ($c_0 = 0$) and normalized in the normalized Hilbert–Schmidt norm:
$$\|H\|_2^2 := \frac{1}{D} \operatorname{Tr}(H^2) = \sum_{\mu \neq 0} |c_\mu(U)|^2 = 1.$$
Note that $c_\mu(U) = \frac{1}{D}\operatorname{Tr}(P_\mu H(U)) \in \mathbb{R}$.

Two foundational pillars of Carroll's program are:
1. **Quantum Mereology** (Carroll & Singh, 2021): Selecting a preferred TPS by minimizing the short-time growth of entanglement from initially unentangled product states.
2. **Locality from the Spectrum** (Cotler, Penington & Ranard, 2019): Determining from the bare eigenvalue list $\Lambda$ alone whether a $k$-local TPS exists, i.e., whether the non-$k$-local weight fraction
   $$\Delta_k(U) := \sum_{w(\mu) > k} |c_\mu(U)|^2$$
   can be made zero (or small).

Below we prove that these two pillars are algebraically unified via Pauli-weight superoperators, and that the spectrum $\Lambda$ imposes quantitative, basis-independent obstructions on both.

---

## 2. Theorem 1: Exact Equivalence of Quantum Mereology and Spectral Pauli-Weight Locality

**Definition 1 (Mereological Entanglement-Generation Functional).** For a pure state $|\psi_0\rangle$ evolving as $|\psi(t)\rangle = e^{-itH}|\psi_0\rangle$ with reduced state $\rho_i(t) = \operatorname{Tr}_{\bar{i}}(|\psi(t)\rangle\langle\psi(t)|)$ on qubit $i \in \{1,\dots,N\}$ and linear entropy $S_L(\rho_i) = 1 - \operatorname{Tr}(\rho_i^2)$, define
$$\mathcal{G}(U) := \sum_{i=1}^N \mathbb{E}_{|\psi_j\rangle \sim \mathrm{Haar}(\mathbb{C}^2)} \left[\left.\frac{1}{2}\frac{d^2 S_L(\rho_i(t))}{dt^2}\right|_{t=0}\right],$$
where the expectation is over independent Haar-random single-qubit states $|\psi_0\rangle = \bigotimes_{j=1}^N |\psi_j\rangle$. Similarly, define $\mathcal{G}_{\mathrm{bip}}(U)$ by averaging over independent Haar-random bipartite product states $|\alpha\rangle_i \otimes |\beta\rangle_{\bar{i}} \in \mathbb{C}^2 \otimes \mathbb{C}^{2^{N-1}}$.

**Theorem 1.** *For every $N$-qubit Hermitian Hamiltonian $H(U) = \sum_\mu c_\mu(U) P_\mu$,*
$$\mathcal{G}(U) = \frac{4}{3} \sum_{\mu} w(\mu)\left(1 - 3^{-(w(\mu)-1)}\right) |c_\mu(U)|^2,$$
*and*
$$\mathcal{G}_{\mathrm{bip}}(U) = \frac{2^{N+1}}{3(2^{N-1}+1)} \sum_{w(\mu) \ge 2} w(\mu)\, |c_\mu(U)|^2.$$

*Proof.* Let $P_0 = |\psi_0\rangle\langle\psi_0| = P_i \otimes P_{\bar{i}}$ with $P_j = |\psi_j\rangle\langle\psi_j|$. Expanding $\rho(t) = e^{-itH} P_0 e^{itH}$ to second order in $t$:
$$\rho_i(t) = P_i + t A_i + t^2 B_i + O(t^3),$$
where $A_i = -i\operatorname{Tr}_{\bar{i}}([H, P_0]) = -i[H_i^{\mathrm{eff}}, P_i]$ with $H_i^{\mathrm{eff}} := \operatorname{Tr}_{\bar{i}}((I_i \otimes P_{\bar{i}}) H)$, and $B_i = \operatorname{Tr}_{\bar{i}}(H P_0 H - \frac{1}{2}\{H^2, P_0\})$. Since $P_i^2 = P_i$, $\operatorname{Tr}(P_i A_i) = 0$, so
$$\left.\frac{1}{2}\frac{d^2 S_L(\rho_i(t))}{dt^2}\right|_{t=0} = -\big(\operatorname{Tr}(A_i^2) + 2\operatorname{Tr}(P_i B_i)\big).$$
Because $P_i$ is a rank-1 projector, $\operatorname{Tr}(P_i X P_i X) = (\operatorname{Tr}(P_i X))^2$, which gives
$$\operatorname{Tr}(A_i^2) = 2\operatorname{Tr}\!\left(P_0 H (I_i \otimes P_{\bar{i}}) H\right) - 2\operatorname{Tr}(P_0 H P_0 H),$$
and directly
$$2\operatorname{Tr}(P_i B_i) = 2\operatorname{Tr}\!\left(P_0 H (P_i \otimes I_{\bar{i}}) H\right) - 2\operatorname{Tr}(P_0 H^2).$$
Combining both terms yields the exact identity for any product state $P_0 = P_i \otimes P_{\bar{i}}$:
$$\left.\frac{1}{2}\frac{d^2 S_L(\rho_i(t))}{dt^2}\right|_{t=0} = 2\Big[\operatorname{Tr}(P_0 H^2) - \operatorname{Tr}(P_0 H (P_i \otimes I_{\bar{i}}) H) - \operatorname{Tr}(P_0 H (I_i \otimes P_{\bar{i}}) H) + \operatorname{Tr}(P_0 H P_0 H)\Big].$$

Now substitute $H = \sum_\mu c_\mu P_\mu$ and take the product-state Haar expectation $\mathbb{E} = \bigotimes_{j=1}^N \mathbb{E}_{P_j}$. By single-qubit Haar 2-design identities, $\mathbb{E}[P_j] = \frac{1}{2}I_j$ and for $\sigma_a, \sigma_b \in \{I, X, Y, Z\}$:
$$\mathbb{E}[\operatorname{Tr}(P_j \sigma_a P_j \sigma_b)] = \delta_{ab}\left(\delta_{a0} + \frac{1}{3}(1 - \delta_{a0})\right), \qquad \mathbb{E}[\operatorname{Tr}(P_j \sigma_a \sigma_b)] = \delta_{ab}.$$
Every cross-term $c_\mu c_\nu$ with $\mu \neq \nu$ contains at least one qubit $j$ where $\mu_j \neq \nu_j$, so its expectation vanishes identically. For diagonal terms $\mu = \nu$:
- If $\mu_i = 0$ ($\sigma_{\mu_i} = I$), the four expectations inside $2[\cdots]$ evaluate to $1 - 1 - 3^{-w(\mu)} + 3^{-w(\mu)} = 0$.
- If $\mu_i \neq 0$, there are $w(\mu)-1$ nontrivial sites in $\bar{i}$, so the four expectations evaluate to
  $$1 - \frac{1}{3} - 3^{-(w(\mu)-1)} + 3^{-w(\mu)} = \frac{2}{3}\left(1 - 3^{-(w(\mu)-1)}\right).$$

Multiplying by $2$ and summing over the $w(\mu)$ qubits $i$ where $\mu_i \neq 0$ gives the first formula.

For $\mathcal{G}_{\mathrm{bip}}(U)$, we replace $\bigotimes_{j \neq i} \mathbb{E}_{P_j}$ by the Haar average over $P_{\bar{i}}$ on dimension $d_{\bar{i}} = 2^{N-1}$. Using $\mathbb{E}[P_{\bar{i}} \otimes P_{\bar{i}}] = \frac{I \otimes I + \mathrm{SWAP}}{d_{\bar{i}}(d_{\bar{i}}+1)}$, any traceless Pauli string $Q_{\bar{i}}$ on $\bar{i}$ satisfies
$$\mathbb{E}[\operatorname{Tr}(P_{\bar{i}} Q_{\bar{i}} P_{\bar{i}} Q_{\bar{i}})] = \frac{(\operatorname{Tr} Q_{\bar{i}})^2 + \operatorname{Tr}(Q_{\bar{i}}^2)}{d_{\bar{i}}(d_{\bar{i}}+1)} = \frac{1}{2^{N-1}+1},$$
while $Q_{\bar{i}} = I_{\bar{i}}$ gives $1$. Thus terms with $w(\mu) \le 1$ vanish, and for $w(\mu) \ge 2$ each active site $i$ contributes $2\left(1 - \frac{1}{3} - \frac{1}{2^{N-1}+1} + \frac{1}{3(2^{N-1}+1)}\right) = \frac{2^{N+1}}{3(2^{N-1}+1)}$. Summing over $i$ yields $\mathcal{G}_{\mathrm{bip}}(U)$. $\blacksquare$

**Significance.** Theorem 1 proves that Carroll–Singh mereology is *mathematically equivalent* to minimizing a spectral Pauli-weight functional $F_\omega(U) = \sum_\mu \omega(w(\mu)) |c_\mu(U)|^2$ with $\omega(w) = g(w) := \frac{4}{3} w (1 - 3^{-(w-1)})$. Note that $g(0) = g(1) = 0$, $g(2) = \frac{16}{9}$, and $g(w)$ is strictly increasing for $w \ge 1$.

---

## 3. Theorem 2: Spectral Obstructions to $k$-Locality and Universal Entanglement Floor

Let $\|X\|_p := \left(\frac{1}{D}\operatorname{Tr}(|X|^p)\right)^{1/p}$ denote the normalized Schatten $p$-norm ($p \ge 1$), which depends only on the singular values of $X$ (hence for Hermitian $H$, purely on $\{E_\alpha\}$). Define the **spectral kurtosis**
$$\kappa_4(H) := \frac{\|H\|_4^4}{\|H\|_2^4} = \frac{\frac{1}{D}\sum_{\alpha=1}^D E_\alpha^4}{\left(\frac{1}{D}\sum_{\alpha=1}^D E_\alpha^2\right)^2}.$$

**Theorem 2.** *Let $H$ be a traceless Hermitian operator on $(\mathbb{C}^2)^{\otimes N}$ ($D = 2^N$) normalized to $\|H\|_2 = 1$. Then:*
1. *(Exponential Pauli-Weight Spectral Bound.) For every $U \in U(D)$ and every $p \ge 2$,*
   $$\|H\|_p^2 \le \sum_{\mu} (p - 1)^{w(\mu)} |c_\mu(U)|^2.$$
2. *(Sharp $1$-Local Kurtosis Ceiling & Universal Entanglement Floor.) Every traceless $1$-local Hamiltonian $H_1$ satisfies $\kappa_4(H_1) \le 3 - \frac{2}{N}$, with equality iff all $N$ single-qubit field norms $\|\vec{h}_i\|$ are equal. Consequently, whenever $\kappa_4(H) > 3 - \frac{2}{N}$, every TPS obeys the strict floors*
   $$\mathcal{G}^*(H) \ge \frac{16}{9}\Delta_1^*(H) \ge \frac{16}{9}\left(\frac{\kappa_4(H)^{1/4} - (3 - 2/N)^{1/4}}{2^{N/4}}\right)^2 > 0.$$
3. *(General $k$-Locality Spectral Obstruction.) For every integer $k \ge 1$,*
   $$\Delta_k^*(H) \ge \sup_{p > 2} \left(\frac{\max\!\left(0,\, \|H\|_p - (p - 1)^{k/2}\right)}{2^{N(\frac{1}{2} - \frac{1}{p})}}\right)^2.$$

*Proof.* **(1)** Let $\mathcal{D}_\gamma$ be the single-qubit depolarizing channel satisfying $\mathcal{D}_\gamma(I) = I$ and $\mathcal{D}_\gamma(\sigma_a) = \gamma \sigma_a$ ($a \in \{1,2,3\}$). By the qubit quantum hypercontractivity theorem (Montanaro & Osborne 2010; King 2014), for any $p \ge 2$ and $\gamma = (p-1)^{-1/2}$, $\|\mathcal{D}_\gamma^{\otimes N}(A)\|_p \le \|A\|_2$ for all operators $A$. Choosing $A = \sum_\mu (p-1)^{w(\mu)/2} c_\mu(U) P_\mu$ gives $\mathcal{D}_\gamma^{\otimes N}(A) = H(U)$, so $\|H\|_p^2 \le \|A\|_2^2 = \sum_\mu (p-1)^{w(\mu)} |c_\mu(U)|^2$.

**(2)** Any traceless $1$-local Hamiltonian $H_1 = \sum_{i=1}^N \vec{h}_i \cdot \vec{\sigma}_i$ is locally unitarily equivalent to $\sum_{i=1}^N r_i Z_i$ with $r_i = \|\vec{h}_i\|_2$. Expanding $(\sum_{i=1}^N r_i Z_i)^4$ and taking $\frac{1}{D}\operatorname{Tr}(\cdot)$, all terms with an odd power of any $Z_i$ are traceless, leaving
$$\|H_1\|_4^4 = \sum_{i=1}^N r_i^4 + 6\sum_{i < j} r_i^2 r_j^2 = 3\left(\sum_{i=1}^N r_i^2\right)^2 - 2\sum_{i=1}^N r_i^4.$$
Since $\|H_1\|_2^2 = \sum_{i=1}^N r_i^2$, Cauchy–Schwarz gives $\sum_{i=1}^N r_i^4 \ge \frac{1}{N}(\sum_{i=1}^N r_i^2)^2$, proving $\kappa_4(H_1) \le 3 - \frac{2}{N}$.

Now split any TPS presentation $H(U) = H_{\le 1} + H_{>1}$, where $\|H_{\le 1}\|_2^2 = 1 - \Delta_1(U)$ and $\|H_{>1}\|_2^2 = \Delta_1(U)$. By Minkowski's inequality in $\|\cdot\|_4$,
$$\|H\|_4 \le \|H_{\le 1}\|_4 + \|H_{>1}\|_4 \le \left(3 - \frac{2}{N}\right)^{1/4}\sqrt{1 - \Delta_1(U)} + 2^{N/4}\sqrt{\Delta_1(U)},$$
where we used $\|X\|_4 = D^{-1/4}(\sum_\alpha x_\alpha^4)^{1/4} \le D^{-1/4}(\sum_\alpha x_\alpha^2)^{1/2} = 2^{N/4}\|X\|_2$. Bounding $\sqrt{1 - \Delta_1(U)} \le 1$ and rearranging gives the lower bound on $\Delta_1^*(H)$. Finally, since $g(w) \ge g(2) = \frac{16}{9}$ for all $w \ge 2$, $\mathcal{G}(U) \ge \frac{16}{9}\Delta_1(U)$ for every $U \in U(D)$.

**(3)** Analogously, split $H(U) = H_{\le k} + H_{>k}$ with $\|H_{>k}\|_2 = \sqrt{\Delta_k(U)}$. By Minkowski's inequality in $\|\cdot\|_p$ ($p > 2$), Part (1) applied to $H_{\le k}$ yields $\|H_{\le k}\|_p \le (p-1)^{k/2}\|H_{\le k}\|_2 \le (p-1)^{k/2}$, and $\ell_p \le \ell_2$ on the $D = 2^N$ eigenvalues of $H_{>k}$ gives $\|H_{>k}\|_p \le D^{\frac{1}{2} - \frac{1}{p}}\|H_{>k}\|_2 = 2^{N(\frac{1}{2} - \frac{1}{p})}\sqrt{\Delta_k(U)}$. Rearranging and taking the supremum over $p > 2$ completes the proof. $\blacksquare$

**Corollary (Projector & Gapped Spectra).** *For a normalized traceless rank-$r$ projector $H_0 \propto \Pi_r - \frac{r}{D}I$, $\|H_0\|_4^4 = \frac{D}{r} - 2 + \frac{r}{D-r}$. Hence $k$-locality fails whenever $\frac{D}{r} - 2 + \frac{r}{D-r} > 9^k$ (from $p=4$), and already for $D = 64, r = 1, k = 2$ via $p \to 2^+$ since $\left.\frac{d}{dp}\right|_{p=2}\|H_0\|_p = \frac{D-2}{4D}\ln(D-1) \approx 1.0034 > 1 = \left.\frac{d}{dp}\right|_{p=2}(p-1)$.*

---

## 4. Theorem 3: Riemannian Stationarity and Commuting-Layer Theorem

Let $\Phi_\omega$ be the self-adjoint superoperator $\Phi_\omega(P_\mu) = \omega(w(\mu)) P_\mu$, so that $F_\omega(U) := \sum_\mu \omega(w(\mu)) |c_\mu(U)|^2 = \frac{1}{D}\operatorname{Tr}(H(U)\Phi_\omega(H(U)))$. Equip $U(D)$ with the bi-invariant Riemannian metric $\langle X U, Y U \rangle_U := \operatorname{Re}\operatorname{Tr}(X^\dagger Y) = -\operatorname{Tr}(XY)$ for $X, Y \in \mathfrak{u}(D)$.

**Theorem 3.** *The Riemannian gradient of $F_\omega$ on $U(D)$ is*
$$\operatorname{grad} F_\omega(U) = -\frac{2}{D}\big[H(U),\, \Phi_\omega(H(U))\big]\, U.$$
*Consequently, $U$ is a stationary point of $F_\omega$ if and only if $[H(U), \Phi_\omega(H(U))] = 0$. In particular, if $H(U) = \sum_{w=0}^N H_w$ has mutually commuting Pauli-weight layers ($[H_w, H_{w'}] = 0$ for all $w, w'$), then $U$ is a simultaneous stationary point of $F_\omega$ for all weight functions $\omega$ (including $\mathcal{G}$ and $\Delta_k$).*

*Proof.* Along a geodesic $U(s) = e^{sX} U$ ($X \in \mathfrak{u}(D)$), $\dot{H}(0) = [X, H(U)]$. Since $\Phi_\omega$ is self-adjoint under the Hilbert–Schmidt inner product,
$$\left.\frac{d}{ds}\right|_{s=0} F_\omega(e^{sX} U) = \frac{2}{D}\operatorname{Tr}\!\left(\Phi_\omega(H)[X, H]\right) = \frac{2}{D}\operatorname{Tr}\!\left(X [H, \Phi_\omega(H)]\right).$$
Because $H$ and $\Phi_\omega(H)$ are Hermitian, $[H, \Phi_\omega(H)] \in \mathfrak{u}(D)$. Matching against $\langle X U, G_{\mathrm{lie}} U \rangle_U = -\operatorname{Tr}(X G_{\mathrm{lie}})$ yields $G_{\mathrm{lie}} = -\frac{2}{D}[H(U), \Phi_\omega(H(U))]$. Expanding $H = \sum_w H_w$ and $\Phi_\omega(H) = \sum_{w'} \omega(w') H_{w'}$ gives
$$[H, \Phi_\omega(H)] = \sum_{0 \le w < w' \le N} \big(\omega(w') - \omega(w)\big)\, [H_w, H_{w'}],$$
which vanishes identically for every $\omega$ whenever $[H_w, H_{w'}] = 0$. $\blacksquare$

---

## 5. Theorem 4: Exact Global Mereological Floor for Rank-1 Projectors

While Theorem 2 establishes positive lower bounds on $\Delta_1^*$ and $\mathcal{G}^*$ for projector spectra via Schatten norms, those bounds carry dimensional slack ($2^{N/4}$). For rank-1 projectors ($H_\psi = \frac{D}{\sqrt{D-1}}(|\psi\rangle\langle\psi| - \frac{1}{D}I)$, $D = 2^N$), the exact global minima over $U(D)$ can be solved analytically for all $N \ge 1$.

**Theorem 4.** *For any pure state $|\psi\rangle \in (\mathbb{C}^2)^{\otimes N}$ with reduced density matrices $\rho_S = \operatorname{Tr}_{\bar{S}}(|\psi\rangle\langle\psi|)$ and linear entropies $S_L(\rho_S) = 1 - \operatorname{Tr}(\rho_S^2)$ on $S \subseteq [N]$, the normalized rank-1 projector $H_\psi$ satisfies the exact identities:*
1. $\displaystyle \Delta_1(\psi) = \frac{2^N - 1 - N}{2^N - 1} + \frac{2}{2^N - 1}\sum_{i=1}^N S_L(\rho_i).$
2. $\displaystyle \mathcal{G}_{\mathrm{bip}}(\psi) = \frac{2^{N+1}}{3(2^{N-1}+1)(2^N - 1)}\left[N(2^{N-1}-1) + (2^{N-1}+2)\sum_{i=1}^N S_L(\rho_i)\right].$
3. $\displaystyle \mathcal{G}(\psi) = \frac{4}{3(2^N - 1)}\left[N\!\left(2^{N-1} - \left(\frac{4}{3}\right)^{N-1}\right) + 2^{N-1}\sum_{i=1}^N S_L(\rho_i) + \frac{3N}{4}\left(\frac{2}{3}\right)^N \sum_{S \subseteq [N]} S_L(\rho_S)\right].$

*Consequently, product states ($S_L(\rho_S) = 0$ for all $S$) are the **unique** global minimizers (up to $SU(2)^{\otimes N}$) of $\Delta_1$, $\mathcal{G}_{\mathrm{bip}}$, and $\mathcal{G}$ over $U(2^N)$, with exact floor $\mathcal{G}_{\min}(N) = \frac{4N}{3(2^N-1)}(2^{N-1} - (4/3)^{N-1}) = \frac{2}{3}N - O(N(2/3)^N)$.*

*Proof.* The Pauli coefficients of $H_\psi$ ($\mu \neq 0$) satisfy $|c_\mu|^2 = \frac{1}{D-1}\langle\psi|P_\mu|\psi\rangle^2$. Define the generating polynomial
$$F_\psi(p) := \sum_{\mu \in \{0,1,2,3\}^N} p^{w(\mu)} \langle\psi|P_\mu|\psi\rangle^2 = \operatorname{Tr}\!\left[(|\psi\rangle\langle\psi|)^{\otimes 2} \bigotimes_{j=1}^N \left(I\otimes I + p\sum_{a=1}^3 \sigma_a \otimes \sigma_a\right)\right].$$
Using $\sum_{a=1}^3 \sigma_a \otimes \sigma_a = 2\,\mathrm{SWAP} - I\otimes I$, each local factor equals $(1-p)I\otimes I + (2p)\,\mathrm{SWAP}$, yielding
$$F_\psi(p) = \sum_{S \subseteq [N]} (2p)^{|S|}(1-p)^{N-|S|} \operatorname{Tr}(\rho_S^2).$$
Differentiating at $p = 0$ (only $|S| \in \{0,1\}$ survive) and $p = 1$ (only $|S| \in \{N-1, N\}$ survive, using purity duality $\operatorname{Tr}(\rho_{\bar{i}}^2) = \operatorname{Tr}(\rho_i^2)$) gives
$$F'_\psi(0) = N - 2\sum_{i=1}^N S_L(\rho_i), \qquad F'_\psi(1) = N 2^{N-1} + 2^{N-1}\sum_{i=1}^N S_L(\rho_i).$$
Since $\Delta_1(\psi) = 1 - \frac{1}{D-1}F'_\psi(0)$ and $\mathcal{G}_{\mathrm{bip}}(\psi) = \frac{2^{N+1}}{3(2^{N-1}+1)(D-1)}\big(F'_\psi(1) - F'_\psi(0)\big)$ by Theorem 1, Parts (1) and (2) follow immediately.

For Part (3), Theorem 1 gives $\mathcal{G}(\psi) = \frac{4}{3(D-1)}\big(F'_\psi(1) - F'_\psi(1/3)\big)$. Differentiating $F_\psi(p)$ at $p = 1/3$, where $2p = 1 - p = \frac{2}{3}$, yields the remarkable simplification
$$F'_\psi(1/3) = \left(\frac{2}{3}\right)^{N-1} \sum_{S \subseteq [N]} (3|S| - N)\operatorname{Tr}(\rho_S^2).$$
Pairing each subset $S$ with its complement $\bar{S}$ via $\operatorname{Tr}(\rho_S^2) = \operatorname{Tr}(\rho_{\bar{S}}^2)$ cancels the $|S|$-dependence identically: $(3|S|-N) + (3(N-|S|)-N) = N$. Hence
$$F'_\psi(1/3) = \frac{N}{2}\left(\frac{2}{3}\right)^{N-1}\sum_{S \subseteq [N]} \big(1 - S_L(\rho_S)\big) = N\left(\frac{4}{3}\right)^{N-1} - \frac{3N}{4}\left(\frac{2}{3}\right)^N \sum_{S \subseteq [N]} S_L(\rho_S).$$
Subtracting from $F'_\psi(1)$ proves (3). Since $S_L(\rho_S) \ge 0$ with simultaneous equality for all $S$ iff $|\psi\rangle$ is fully factorized, product states uniquely minimize all three functionals. $\blacksquare$

---

## 6. Theorem 5: Quantum-to-Classical Collapse for Rank-$r$ Projectors

**Theorem 5.** *Let $H_{\Pi_r} = \frac{D}{\sqrt{r(D-r)}}(\Pi_r - \frac{r}{D}I)$ be any normalized traceless rank-$r$ projector ($1 \le r \le D-1$, $D = 2^N$). Then:*
$$\Delta_1^*(\Pi_r) := \inf_{U \in U(D)} \Delta_1(U \Pi_r U^\dagger) = 1 - \frac{N r^2 - 2 \min_{|A|=r}\sum_{x, y \in A} d_H(x, y)}{r(2^N - r)},$$
*where $d_H(x, y)$ is the Hamming distance on $\{0,1\}^N$ and the minimum runs over all $r$-element classical subsets $A \subseteq \{0,1\}^N$. Thus, $1$-local quantum mereology for rank-$r$ projectors is exactly equivalent to the Ahlswede–Katona (1977) minimum average Hamming distance problem.*

*Proof.* For any rank-$r$ projector $\Pi_r$, the Pauli coefficients satisfy $c_\mu = \frac{1}{\sqrt{r(D-r)}}\operatorname{Tr}(P_\mu \Pi_r)$, so maximizing $W_1(\Pi_r) = 1 - \Delta_1(\Pi_r)$ is equivalent to maximizing $\sum_{i=1}^N \|\vec{v}_i\|_2^2$, where $v_{i,a} = \operatorname{Tr}(\sigma_a^{(i)} \Pi_r)$ ($a \in \{1,2,3\}$). Because $SU(2)^{\otimes N}$ leaves $W_1$ invariant, we may rotate each single-qubit vector $\vec{v}_i$ along $+Z_i$, giving
$$r(D-r)\, W_1(\Pi_r) = \sum_{i=1}^N \big(\operatorname{Tr}(Z_i \Pi_r)\big)^2 = \sum_{i=1}^N \left(\sum_{x \in \{0,1\}^N} (-1)^{x_i} p(x)\right)^2,$$
where $p(x) := \langle x | \Pi_r | x \rangle \in [0, 1]$ satisfies $\sum_{x} p(x) = \operatorname{Tr}(\Pi_r) = r$. Crucially, the right-hand side is a convex quadratic form in $p$ over the bounded polytope $\mathcal{P}_r := \{p \in [0,1]^{2^N} : \sum_x p(x) = r\}$, whose extreme points are precisely the indicator vectors $p = \mathbf{1}_A$ of $r$-element subsets $A \subseteq \{0,1\}^N$ (realized quantumly by the computational-basis projector $\Pi_A = \sum_{x \in A}|x\rangle\langle x|$). Expanding at an extreme point $p = \mathbf{1}_A$:
$$\sum_{i=1}^N \left(\sum_{x \in A} (-1)^{x_i}\right)^2 = \sum_{x, y \in A} \sum_{i=1}^N (-1)^{x_i \oplus y_i} = \sum_{x, y \in A} \big(N - 2d_H(x, y)\big) = N r^2 - 2 \sum_{x, y \in A} d_H(x, y).$$
Taking the maximum over $A$ yields the exact expression for $\Delta_1^*(\Pi_r)$. $\blacksquare$

**Exact Consequences.** Whenever $r = 2^m$ ($0 \le m \le N-1$), an $m$-dimensional subcube minimizes average Hamming distance ($\min \sum d_H = m \cdot 2^{2m-1}$), giving $\Delta_1^*(\Pi_{2^m}) = \frac{2^N - 2^m - (N-m)2^m}{2^N - 2^m}$ (in particular $\Delta_1^* = 0$ at $r = 2^{N-1}$). For non-power-of-2 ranks, Theorem 5 yields exact rational minima such as $\Delta_1^*(\Pi_3) = \frac{4}{15}$ ($N=3$) and $\Delta_1^*(\Pi_3) = \frac{19}{39}$ ($N=4$).

---

## 7. Computational Methodology & Physical Findings

We implemented an exact $O(N \cdot 4^N)$ Fast Walsh–Hadamard Pauli Transform (`src/pauli_transform.hpp`) and a Cayley-retracted Barzilai–Borwein Riemannian optimizer on $U(D)$ (`src/mereology_engine.hpp`), linked against LAPACK/BLAS in C++20. Full numerical data and tables are documented in [experimental_results.md](experimental_results.md).

Key physical discoveries from the simulations:
1. **Spontaneous Emergence of 2-Locality from Scrambled Spectra (Exp. 1).** Starting from Haar-scrambled $N=4$ ($D=16$) spectra of a non-integrable 1D Transverse-Field Ising chain (TFIM-L) and a 1D Heisenberg chain, multi-start homotopy Riemannian optimization reduces $\Delta_2$ from $0.770574 \to 1.46 \times 10^{-10}$ (TFIM-L) and $0.806252 \to 1.19 \times 10^{-6}$ (Heisenberg). Remarkably, pure Carroll–Singh mereology $\mathcal{G}(U)$ (which encodes no $k=2$ cutoff) *also* spontaneously collapses $\Delta_2$ to $0.002665$ (TFIM-L) and $0.003577$ (Heisenberg), compressing $98.7\%$ and $91.6\%$ of the spectral weight into $w=1$ terms because $g(1) = 0 < g(2) = \frac{16}{9}$.
2. **Gauge Degeneracy Below the CPR Dimension Threshold (Exp. 4).** On $N=4$, $M(4,2) = 66$ two-local parameters exceed $D - 1 = 15$ spectral invariants, creating an extended isospectral $2$-local manifold. Consequently, minimizing $\Delta_2$ alone locates *a* $2$-local TPS ($\Delta_2 \approx 0$) with denser couplings $J_{ij}$ (RMSE $\approx 0.23\text{–}0.25$) and altered mutual-information distances $d(i,j)$ (RMSE $\approx 1.35\text{–}2.10$) rather than uniquely isolating the 1D chain—empirically demonstrating why Cotler–Penington–Ranard's $M(N,k) < 2^N - 1$ regime ($N \ge 9$ for $k=2$) or additional spatial priors are essential for unique geometry recovery.
3. **Verification of Spectral Obstruction Floors (Exp. 2).** Across rank-1 projectors, rank-2 projectors, and $E_k \propto (k+1)^{-1.5}$ power-law spectra for $N \in \{3,4,5,6\}$ ($D \in \{8,16,32,64\}$), all numerical minima satisfy Theorem 2's analytical bounds ($\mathcal{G}^* \ge \mathcal{G}_{\mathrm{floor}}$, $\Delta_1^* \ge \Delta_{1,\mathrm{floor}}$, $\Delta_2^* \ge \Delta_{2,\mathrm{floor}}$), including the $N=6$ rank-1 projector $k=2$ obstruction ($\Delta_2^* = 0.666667 \ge 1.21 \times 10^{-5}$).
4. **Two Mechanisms of Nonlocality (Exp. 3).** Across 64 ensemble Hamiltonians ($N=3,4$), spiked/gapped spectra ($\kappa_4 \approx 6.08$ at $N=3$, $13.61$ at $N=4$) are *moment-obstructed* ($\Delta_2^* \approx 0.106, 0.252$; $\mathcal{G}^* \approx 1.13, 1.72$) despite $M(N,2) > D-1$. Conversely, GUE chaotic spectra ($\kappa_4 \approx 1.95\text{–}2.06 < 3 - 2/N$) evade the kurtosis ceiling and embed into $2$-local TPSs at $N=3,4$ ($\Delta_2^* \sim 10^{-10}$), yet remain obstructed from $1$-local TPSs ($\mathcal{G}^* \approx 0.025\text{–}0.027 > 0$) due to parameter-counting / level repulsion.
5. **Exact Projector Minima & Ahlswede–Katona Collapse (Exp. 5).** Across all tested ranks $r \in \{1,\dots,4\}$ ($N=3$) and $r \in \{1,\dots,8\}$ ($N=4$), multi-start Riemannian optimization on $U(D)$ hits Theorem 5's exact combinatorial minimum $\Delta_1^*$ and Theorem 4's exact $\mathcal{G}_{\min}(N)$ down to machine precision.

---

## References
- S. M. Carroll, *Reality as a Vector in Hilbert Space*, arXiv:2103.09780v1 (2021).
- S. M. Carroll and A. Singh, *Quantum Mereology: Factorizing Hilbert Space into Subsystems with Quasiclassical Dynamics*, Phys. Rev. A **103**, 022213 (2021).
- J. S. Cotler, G. R. Penington, and D. H. Ranard, *Locality from the Spectrum*, Commun. Math. Phys. **368**, 1267–1296 (2019).
- C. Cao, S. M. Carroll, and S. Michalakis, *Space from Hilbert Space: Recovering Geometry from Bulk Entanglement*, Phys. Rev. D **95**, 024031 (2017).
- A. Montanaro and T. J. Osborne, *Quantum Boolean Functions*, Chicago J. Theor. Comput. Sci. **2010**, 1 (2010); C. King, *Hypercontractivity for semigroups of unital qubit channels*, Commun. Math. Phys. **328**, 285–301 (2014).
- R. Ahlswede and G. O. H. Katona, *Contributions to the geometry of Hamming spaces*, Discrete Math. **17**, 109–124 (1977); I. Althöfer and T. Sillke, *An "average distance" inequality for large subsets of the cube*, J. Combin. Theory Ser. B **56**, 296–301 (1992).
