# Pure-Mathematics Extensions: Theorems 6–9 on $k$-Local Projector Minima and Spectral Obstructions to Quantum Chaos

This technical note extends Theorems 2, 4, and 5 of [`docs/paper.md`](paper.md) across two research targets:
1. **Target A ($k \ge 2$ Projector Global Minima):** Proving when product-state projectors uniquely minimize $\Delta_k(U)$ for $k \ge 2$ (Theorem 6), establishing the exact regimes proven unconditionally ($k \in \{1, 2, 3, N-1\}$ for all $N$, plus all $N \le 5$), and **disproving** the $k \ge 2$ generalization of Theorem 5's quantum-to-classical collapse for rank-$r$ projectors via explicit non-commuting 2-local counterexamples (Theorem 7).
2. **Target B (Spectral Obstructions for GUE Chaos where $\kappa_4 \approx 2$ Fails):** Proving an exact $1$-local quantum-to-classical Wasserstein collapse and a deterministic, basis-independent Spectral Form Factor (SFF) obstruction for $k=1$ (Theorem 8), together with a sharp boundary analysis at the Cotler–Penington–Ranard (CPR) threshold $M(N,k) < 2^N - 1$ and an explicit finite-$D$ Mehler-kernel metric-entropy obstruction for GUE chaos at $M(N,k) < 2^N - 1$ (Theorem 9).

All analytical theorems, counterexamples, and bounds are verified in C++20 via [`tests/test_extensions.cpp`](../tests/test_extensions.cpp) (compiled cleanly with `-Wall -Wextra -Wpedantic` to `build/test_extensions`) with summary verification data saved in [`results/math_extensions_verification.csv`](../results/math_extensions_verification.csv).

---

## 1. Preliminaries & Weight-Enumerator Framework

For an $N$-qubit Hermitian operator $H(U) = U \Lambda U^\dagger = \sum_{\mu \in \{0,1,2,3\}^N} c_\mu(U) P_\mu$ on $\mathcal{H} \cong (\mathbb{C}^2)^{\otimes N}$ ($D = 2^N$), normalized so $c_0 = 0$ and $\|H\|_2^2 = \frac{1}{D}\operatorname{Tr}(H^2) = \sum_{\mu \neq 0} |c_\mu(U)|^2 = 1$, recall
$$\Delta_k(U) := \sum_{w(\mu) > k} |c_\mu(U)|^2, \qquad \Delta_k^*(\Lambda) := \inf_{U \in U(D)} \Delta_k(U).$$
For a normalized rank-1 projector $H_\psi = \frac{D}{\sqrt{D-1}}(|\psi\rangle\langle\psi| - \frac{1}{D}I)$, the quantum weight enumerator is
$$A_m(\psi) := \sum_{w(\mu) = m} \langle\psi|P_\mu|\psi\rangle^2 \qquad (0 \le m \le N),$$
satisfying $A_0(\psi) = 1$, $\sum_{m=0}^N A_m(\psi) = D$, and
$$\Delta_k(\psi) = 1 - \frac{M_k(\psi) - 1}{D - 1}, \qquad M_k(\psi) := \sum_{m=0}^k A_m(\psi).$$
Thus minimizing $\Delta_k(\psi)$ over $U(D)$ is equivalent to maximizing $M_k(\psi)$ over pure states $|\psi\rangle \in \mathbb{C}^D$. For any full product state $|\psi_{\mathrm{prod}}\rangle = \bigotimes_{j=1}^N |\phi_j\rangle$, $A_m(\psi_{\mathrm{prod}}) = \binom{N}{m}$, giving $M_k(\psi_{\mathrm{prod}}) = \sum_{m=0}^k \binom{N}{m}$ and $\Delta_{k,\min}(N) := 1 - \frac{1}{2^N-1}\sum_{m=1}^k \binom{N}{m}$.

Recall from Theorem 4 the generating polynomial $F_\psi(p) := \sum_{m=0}^N A_m(\psi) p^m$, which admits the subset-purity form
$$F_\psi(p) = \sum_{s=0}^N (2p)^s (1-p)^{N-s} \Sigma_s(\psi), \qquad \Sigma_s(\psi) := \sum_{|S|=s} \operatorname{Tr}(\rho_S^2),$$
where $\Sigma_{N-s}(\psi) = \Sigma_s(\psi)$ by purity duality.

### Lemma 1 (Rains Singlet-Triplet Decomposition)
*For every $N$-qubit pure state $|\psi\rangle$, let $T_j = \Pi_{\mathrm{sym}}^{(j)}$ (rank 3) and $S_j = \Pi_{\mathrm{asym}}^{(j)}$ (rank 1, singlet) denote the symmetric and antisymmetric projectors on the $j$-th qubit pair of $(\mathbb{C}^2)^{\otimes 2N}$, and let $q_s(\psi) := \sum_{|x|=s} \langle\psi,\psi| \bigotimes_{j=1}^N \Pi_{x_j}^{(j)} |\psi,\psi\rangle$ (with $\Pi_0 = T_j$, $\Pi_1 = S_j$). Then:*
1. $q_s(\psi) \ge 0$ *for all $0 \le s \le N$, $q_s(\psi) = 0$ for every odd $s$, and $\sum_{s\text{ even}} q_s(\psi) = 1$.*
2. $q_0(\psi) = 1$ *if and only if $|\psi\rangle$ is a full product state.*
3. *The weight-enumerator polynomial equals*
   $$F_\psi(p) = \sum_{\substack{0 \le s \le N \\ s\text{ even}}} q_s(\psi)\, (1 + p)^{N-s} (1 - 3p)^s.$$

*Proof.* By Theorem 4, $F_\psi(p) = \operatorname{Tr}\!\left[(|\psi\rangle\langle\psi|)^{\otimes 2} \bigotimes_{j=1}^N \big((1-p)I_j\otimes I_j + 2p\,\mathrm{SWAP}_j\big)\right]$. Since $\mathrm{SWAP}_j = T_j - S_j$ and $I_j \otimes I_j = T_j + S_j$, each factor equals $(1+p)T_j + (1-3p)S_j$. Expanding the tensor product over $x \in \{0,1\}^N$ gives (3). Moreover, $(\bigotimes_{j=1}^N \mathrm{SWAP}_j)|\psi,\psi\rangle = +|\psi,\psi\rangle$ whereas $(\bigotimes_{j=1}^N \mathrm{SWAP}_j)\Pi_x = (-1)^{|x|}\Pi_x$, forcing $q_s(\psi) = 0$ whenever $s$ is odd. Finally, $\sum_{j=1}^N \langle\psi,\psi| S_j |\psi,\psi\rangle = \frac{1}{2}\sum_{j=1}^N S_L(\rho_j) = \sum_{s\text{ even}} s\, q_s(\psi)$, so $q_0(\psi) = 1 \iff S_L(\rho_j) = 0\ \forall j \iff |\psi\rangle$ is a product state. $\blacksquare$

---

## 2. Target A: $k \ge 2$ Projector Global Minima (Theorems 6 & 7)

### Theorem 6 (Global Optimality of Product States for Rank-1 Projectors at $k \ge 2$)
*For any normalized rank-1 projector $H_\psi$, product states are the **unique** global minimizers (up to $SU(2)^{\otimes N}$) of $\Delta_k(\psi)$ over $U(2^N)$, achieving $\Delta_k^*(\psi) = 1 - \frac{1}{2^N-1}\sum_{m=1}^k \binom{N}{m}$, in all of the following exact regimes:*
1. ***$k = 2$ for all $N \ge 3$:*** *In fact, $A_2(\rho) \le \binom{N}{2}$ for **every** $N$-qubit quantum state $\rho$ (pure or mixed), and $\Delta_2(\psi) \ge \Delta_{2,\min}(N)$ with equality iff $|\psi\rangle$ is a product state.*
2. ***$k = 3$ for all $N \ge 4$:*** *Every pure state satisfies $M_3(\psi) \le 1 + N + \binom{N}{2} + \binom{N}{3}$, with equality iff $|\psi\rangle$ is a product state.*
3. ***$k = N - 1$ for all $N \ge 2$:*** *Every pure state satisfies the exact stability floor*
   $$\Delta_{N-1}(\psi) = \frac{A_N(\psi)}{2^N - 1} = \frac{1}{2^N - 1}\sum_{\substack{s=0 \\ s\text{ even}}}^N 3^s q_s(\psi) \ge \frac{1 + 8\big(1 - q_0(\psi)\big)}{2^N - 1} \ge \frac{1}{2^N - 1},$$
   *with equality iff $|\psi\rangle$ is a product state.*

*Proof.*
**(1) $k = 2$, all $N \ge 3$.** Extracting $[p^2]F_\phi(p)$ for any $3$-qubit pure state $|\phi\rangle$ ($N=3$) gives
$$A_2(\phi) = \binom{3}{2} - 2(3-1)\Sigma_1(\phi) + 4\Sigma_2(\phi) = 3,$$
because $\Sigma_2(\phi) = \Sigma_1(\phi)$ by purity duality. For any $3$-qubit mixed state $\rho = \sum_\alpha p_\alpha |\phi_\alpha\rangle\langle\phi_\alpha|$, convexity of $x \mapsto x^2$ yields
$$A_2(\rho) = \sum_{w(\mu)=2} \left(\sum_\alpha p_\alpha \langle\phi_\alpha|P_\mu|\phi_\alpha\rangle\right)^2 \le \sum_\alpha p_\alpha A_2(\phi_\alpha) = 3.$$
Now let $\rho$ be any $N$-qubit state ($N \ge 3$). Every weight-2 Pauli is supported in $N - 2$ triples $\{i, j, \ell\} \subseteq [N]$, so summing over all $\binom{N}{3}$ three-qubit marginals $\rho_{ij\ell}$ gives
$$(N - 2) A_2(\rho) = \sum_{1 \le i < j < \ell \le N} A_2(\rho_{ij\ell}) \le 3\binom{N}{3} = (N - 2)\binom{N}{2} \implies A_2(\rho) \le \binom{N}{2}.$$
For pure $|\psi\rangle$, combining this with Theorem 4's $A_1(\psi) = N - 2\sum_{i=1}^N S_L(\rho_i) \le N$ yields $M_2(\psi) = 1 + A_1(\psi) + A_2(\psi) \le 1 + N + \binom{N}{2}$, with equality iff $S_L(\rho_i) = 0$ for all $i$ (product state).

**(2) $k = 3$, all $N \ge 4$.** By Lemma 1, $M_3(\psi) = \sum_{s\text{ even}} q_s(\psi) c_{N,3}(s)$, where $c_{N,3}(s) := \sum_{m=0}^3 [p^m](1+p)^{N-s}(1-3p)^s$. Writing $1 - 3p = (1+p) - 4p$ gives
$$(1+p)^{N-s}(1-3p)^s = \sum_{j=0}^s \binom{s}{j} (-4p)^j (1+p)^{N-j}.$$
Since $\sum_{m=0}^3 [p^m] p^j (1+p)^{N-j} = \sum_{r=0}^{3-j} \binom{N-j}{r}$ for $j \le 3$ (and $0$ for $j \ge 4$), we obtain for all $1 \le s \le N$:
$$c_{N,3}(s) - c_{N,3}(0) = s\left[-2(N^2 - N + 2) + 8(s-1)(N-1) - \frac{32}{3}(s-1)(s-2)\right].$$
Let $u = s - 1 \in [0, N-1]$ and $f(u) := -\frac{32}{3}u^2 + (8N + \frac{8}{3})u - (2N^2 - 2N + 4)$. For $N \ge 9$, the global quadratic maximum is $\max_{u \in \mathbb{R}} f(u) = \frac{-5N^2 + 50N - 61}{16} < 0$. For $4 \le N \le 8$:
- $u=0$ ($s=1$): $f(0) = -2(N^2-N+2) < 0$;
- $u=1$ ($s=2$): $f(1) = -2N^2 + 10N - 12 = -2(N-2)(N-3) < 0$;
- $u=2$ ($s=3$): $f(2) = -2N^2 + 18N - \frac{124}{3} < 0$ (discriminant $324 - 330.67 < 0$);
- $u=3$ ($s=4$): $f(3) = -2N^2 + 26N - 92 < 0$ (discriminant $676 - 736 < 0$);
- $u \ge 4$ ($s \ge 5$): direct evaluation gives $f(4) = -2N^2 + 34N - 164 < 0$ (discriminant $1156 - 1312 < 0$), $f(5) = -2N^2 + 42N - \frac{772}{3} < 0$, and $f(u) < 0$ for all integer $s \in [1, N]$.
Hence $c_{N,3}(s) < c_{N,3}(0)$ strictly for all $1 \le s \le N$, so $M_3(\psi) \le c_{N,3}(0) = \sum_{m=0}^3 \binom{N}{m}$ with equality iff $q_0(\psi) = 1$.

**(3) $k = N - 1$, all $N \ge 2$.** From Lemma 1, $A_N(\psi) = [p^N] F_\psi(p) = \sum_{s\text{ even}} q_s(\psi) (-3)^s = \sum_{s\text{ even}} 3^s q_s(\psi)$. Since $3^s \ge 9$ for every even $s \ge 2$,
$$A_N(\psi) \ge q_0(\psi) + 9\big(1 - q_0(\psi)\big) = 1 + 8\big(1 - q_0(\psi)\big) \ge 1,$$
with equality iff $q_0(\psi) = 1$. Dividing by $2^N - 1$ gives $\Delta_{N-1}(\psi)$. $\blacksquare$

**Scope & Open Regime ($4 \le k \le N-2$):** Together with Theorem 4 ($k=1$), Theorem 6 proves product-state global optimality **unconditionally for all $N \le 5$ and every $1 \le k < N$**. Moreover, dual linear-programming certificates over Lemma 1 augmented by $A_m \ge 0$, $A_2 \le \binom{N}{2}$, $\Sigma_m \ge 2^{-m}\binom{N}{m}$, and Tsallis-2 subadditivity ($1 - \operatorname{Tr}(\rho_{AB}^2) \le 2 - \operatorname{Tr}(\rho_A^2) - \operatorname{Tr}(\rho_B^2)$) additionally close $(N=7,k=5)$, $(N=9,k=5)$, $(N=10,k=5)$, $(N=11,k=5)$, and $(N=12,k=5,7)$ analytically. The remaining interior regime $4 \le k \le N - 2$ (beginning at $N=6, k=4$) is verified numerically to $\le 10^{-14}$ in [`tests/test_extensions.cpp`](../tests/test_extensions.cpp) (multi-start $\mathbb{CP}^{D-1}$ Riemannian optimization from Haar, GHZ, W, and AME graph states for $N=4,5,6$, and Python verification for $N=7, k=4,5$) and stands as a conjecture.

---

### Theorem 7 (Disproof of Quantum-to-Classical Collapse for Rank-$r$ Projectors at $k \ge 2$)
*Theorem 5 ($\Delta_1^*(\Pi_r) = \Delta_{1,\mathrm{classical}}(\Pi_r)$) **fails** for $k = 2$. Explicitly:*
1. *For $N = 3, r = 3$ (and by tensoring with $I^{\otimes(N-3)}$, for all $N \ge 3$ and $r = 3 \cdot 2^{N-3}$), the non-commuting rank-$3$ projector*
   $$\Pi_3 := |0\rangle\langle 0|_1 \otimes |00\rangle\langle 00|_{23} + |u_+\rangle\langle u_+|_1 \otimes |01\rangle\langle 01|_{23} + |u_-\rangle\langle u_-|_1 \otimes |10\rangle\langle 10|_{23}, \qquad |u_\pm\rangle := \frac{\sqrt{3}}{2}|0\rangle \pm \frac{1}{2}|1\rangle,$$
   *has normalized traceless presentation*
   $$H_{\Pi_3} = \frac{1}{\sqrt{15}}\Big(2 Z_1 + Z_2 + Z_3 - Z_2 Z_3 + Z_1 Z_2 + Z_1 Z_3 + \sqrt{3}\, X_1 (Z_2 - Z_3)\Big),$$
   *which is **strictly $2$-local** ($\Delta_2^*(\Pi_{3\cdot 2^{N-3}}) = 0$ identically).*
2. *In contrast, every classical computational-basis subset projector $\Pi_A = \sum_{x \in A}|x\rangle\langle x|$ with $|A|=3$ ($N=3$) or $|A|=6$ ($N=4$) obeys $\Delta_2(\Pi_A) \ge \frac{1}{15} > 0$.*

*Proof.* Expanding $|0\rangle\langle 0|_1 = \frac{1}{2}(I+Z_1)$ and $|u_\pm\rangle\langle u_\pm|_1 = \frac{1}{2}(I + \frac{1}{2}Z_1 \pm \frac{\sqrt{3}}{2}X_1)$ against the $2$-qubit computational projectors $|00\rangle\langle 00|_{23}, |01\rangle\langle 01|_{23}, |10\rangle\langle 10|_{23}$ yields
$$\Pi_3 = \frac{3}{8}I + \frac{1}{8}\Big(2 Z_1 + Z_2 + Z_3 - Z_2 Z_3 + Z_1 Z_2 + Z_1 Z_3 + \sqrt{3}\, X_1(Z_2 - Z_3)\Big),$$
where the weight-$3$ terms $Z_1 Z_2 Z_3$ ($\frac{1}{8} - \frac{1}{16} - \frac{1}{16} = 0$) and $X_1 Z_2 Z_3$ ($-\frac{\sqrt{3}}{16} + \frac{\sqrt{3}}{16} = 0$) cancel identically. Rescaling $\Pi_3 - \frac{3}{8}I$ by $\frac{8}{\sqrt{15}}$ gives $\|H_{\Pi_3}\|_2 = 1$ with $\Delta_2(H_{\Pi_3}) = 0$. Exhaustive enumeration over all $\binom{8}{3} = 56$ subsets at $N=3$ and $\binom{16}{6} = 8008$ subsets at $N=4$ confirms $\min_A \Delta_2(\Pi_A) = \frac{1}{15}$. $\blacksquare$

Numerically, multi-start $U(16)$ optimization in [`tests/test_extensions.cpp`](../tests/test_extensions.cpp) also reveals strict quantum advantage over classical subsets at $N=4, r=5$ ($\Delta_2^* = 0.056572 < \frac{1}{11} = 0.090909$) and $N=4, r=7$ ($\Delta_2^* = 0.020432 < \frac{5}{63} = 0.079365$), whereas $r \in \{1,2,3,4,8\}$ match the classical subset minima.

---

## 3. Target B: Spectral Obstructions for GUE Chaos (Theorems 8 & 9)

For GUE chaotic spectra, the normalized kurtosis satisfies $\kappa_4 \approx 2 < 3 - 2/N$, so Theorem 2 yields $\Delta_{1,\mathrm{floor}} = \Delta_{2,\mathrm{floor}} = 0$. Theorems 8 and 9 establish the exact mathematical structure of $k=1$ and $k \ge 2$ obstructions in this regime.

### Theorem 8 (Exact $1$-Local Collapse & Spectral Form Factor Obstruction for $k=1$)
*Let $\Lambda = (E_1 \le E_2 \le \dots \le E_D)$ be any normalized traceless spectrum ($\frac{1}{D}\sum E_\alpha = 0$, $\frac{1}{D}\sum E_\alpha^2 = 1$). Let $\mu_\Lambda = \frac{1}{D}\sum_{\alpha=1}^D \delta_{E_\alpha}$ and let $H_1(r) = \sum_{i=1}^N r_i Z_i$ ($r \in \mathbb{R}^N$). Then:*
1. ***(Exact Quantum-to-Classical Collapse for All Spectra at $k=1$.)***
   $$\Delta_1^*(\Lambda) = \inf_{r \in \mathbb{R}^N} W_2\!\big(\mu_\Lambda, \mu_{H_1(r)}\big)^2 = \min_{\pi \in S_D}\left[1 - \frac{1}{D^2}\sum_{i=1}^N\left(\sum_{x \in \{0,1\}^N} (-1)^{x_i} E_{\pi(x)}\right)^2\right].$$
2. ***(Inversion-Asymmetry Floor.)*** *$\Delta_1^*(\Lambda) \ge \mathcal{A}_{\mathrm{inv}}(\Lambda) := \frac{1}{4D}\sum_{\alpha=1}^D (E_\alpha + E_{D+1-\alpha})^2$.*
3. ***(Basis-Independent Spectral Form Factor Obstruction.)*** *Let $\Phi_\Lambda(t) := \frac{1}{D}\sum_{\alpha=1}^D e^{it E_\alpha}$ so that $K_\Lambda(t) = |\Phi_\Lambda(t)|^2$ is the spectral form factor. For every $t_0 \ge \frac{\pi}{2}$,*
   $$\Delta_1^*(\Lambda) \ge \Delta_{1,\mathrm{SFF}}(\Lambda; t_0) := \min\!\left\{\left(\frac{\max\big(0, -\operatorname{Re}\Phi_\Lambda(t_0)\big)}{t_0}\right)^2,\; \inf_{t \in [\frac{\pi}{2}, t_0]} \max\!\left(\frac{K_\Lambda(t)}{t^2},\; \frac{K_\Lambda(3t)}{9 t^2}\right)\right\}.$$

*Proof.*
**(1)** For any $U \in U(D)$, let $H_{\le 1}$ be the $1$-local projection of $H(U)$, and rotate locally by $V \in SU(2)^{\otimes N}$ so $V H_{\le 1} V^\dagger = H_1(r) = \sum_{i=1}^N r_i Z_i$. By the Hoffman–Wielandt inequality,
$$\Delta_1(U) = \|V H(U) V^\dagger - H_1(r)\|_2^2 \ge \frac{1}{D}\sum_{\alpha=1}^D \big(E_\alpha - \mu_\alpha(r)\big)^2 = W_2\!\big(\mu_\Lambda, \mu_{H_1(r)}\big)^2.$$
Conversely, for any $r \in \mathbb{R}^N$, choosing $U_\pi$ to be the permutation unitary placing $E_\alpha$ at the computational basis index $x = \pi(\alpha)$ sorted identically to $\mu_x(r) = \sum_i (-1)^{x_i} r_i$ makes $H(U_\pi)$ diagonal in the $Z$-basis, achieving $\Delta_1(U_\pi) \le \|H(U_\pi) - H_1(r)\|_2^2 = W_2(\mu_\Lambda, \mu_{H_1(r)})^2$.

**(2)** Every $1$-local spectrum is inversion-symmetric ($\mu_\alpha + \mu_{D+1-\alpha} = 0$). Minimizing $(E_\alpha - \mu_\alpha)^2 + (E_{D+1-\alpha} + \mu_\alpha)^2 \ge \frac{1}{2}(E_\alpha + E_{D+1-\alpha})^2$ over $\mu_\alpha$ and summing over $\alpha \in \{1,\dots,D/2\}$ gives (2).

**(3)** For any $r \in \mathbb{R}^N$ with $\|r\|_2 \le 1$, $\Phi_{H_1(r)}(t) = \prod_{j=1}^N \cos(r_j t)$. By Hoffman–Wielandt and $1$-Lipschitzness of $x \mapsto e^{itx}$ ($|e^{itx} - e^{ity}| \le |t||x-y|$) plus Cauchy–Schwarz,
$$\big|\Phi_\Lambda(t) - \Phi_{H_1(r)}(t)\big| \le |t|\, W_2\!\big(\mu_\Lambda, \mu_{H_1(r)}\big) \qquad \forall\, t \in \mathbb{R}.$$
Now consider two exhaustive cases for $r_{\max} := \max_j |r_j| \le \|r\|_2 \le 1$:
- *Case A ($r_{\max} \le \frac{\pi}{2 t_0}$):* Every factor satisfies $|r_j t_0| \le \frac{\pi}{2}$, so $\Phi_{H_1(r)}(t_0) \ge 0$. Hence $|\Phi_\Lambda(t_0) - \Phi_{H_1(r)}(t_0)| \ge \max(0, -\operatorname{Re}\Phi_\Lambda(t_0))$, giving $W_2 \ge \frac{\max(0, -\operatorname{Re}\Phi_\Lambda(t_0))}{t_0}$.
- *Case B ($r_{\max} > \frac{\pi}{2 t_0}$):* Let $t_* := \frac{\pi}{2 r_{\max}} \in [\frac{\pi}{2}, t_0)$. Then $\cos(r_{j_*} t_*) = \cos(\frac{\pi}{2}) = 0$ and $\cos(3 r_{j_*} t_*) = \cos(\frac{3\pi}{2}) = 0$, so $\Phi_{H_1(r)}(t_*) = \Phi_{H_1(r)}(3t_*) = 0$. Therefore $W_2 \ge \max\!\left(\frac{|\Phi_\Lambda(t_*)|}{t_*}, \frac{|\Phi_\Lambda(3t_*)|}{3t_*}\right)$. Taking the infimum over $t_* \in [\frac{\pi}{2}, t_0]$ and combining with (1) proves (3). $\blacksquare$

**Asymptotic Behavior on GUE:** On the Wigner semicircle ($\Phi_{\mathrm{sc}}(t) = J_1(2t)/t$), $\Phi_{\mathrm{sc}}(2.568) \approx -0.1323$, while the first Bessel zero $t_1 \approx 1.916$ has $3 t_1 \approx 5.748$ where $\Phi_{\mathrm{sc}}(3 t_1) \approx -0.040 \neq 0$. Thus $\Delta_{1,\mathrm{SFF}}(\Lambda_{\mathrm{GUE}})$ remains $\Omega(1)$ ($\approx 4.8 \times 10^{-5}$ as $N \to \infty$, within a factor of $\sim 3$ of the asymptotic semicircle Wasserstein floor $\inf_r W_2(\rho_{\mathrm{sc}}, \mu_{H_1(r)})^2 \approx 1.53 \times 10^{-4}$ attained by geometrically decaying $r_j$). Meanwhile, $\Delta_{1,\mathrm{SFF}}$ vanishes identically on every $1$-local spectrum.

---

### Theorem 9 (CPR Threshold Boundary & Mehler-Kernel Metric-Entropy Obstruction for $k \ge 2$)
Let $M(N, k) := \sum_{w=1}^k 3^w \binom{N}{w}$ and $M_+ := M(N, k) + 1$ be the real dimensions of traceless and general $k$-local Hamiltonians, respectively.
1. ***(No-Go Below CPR Threshold & Coarse-Moment Indistinguishability.)***
   - *Whenever $M(N, k) \ge 2^N - 1$ (e.g., $k = 2$ for $N \le 8$), generic GUE spectra embed into $k$-local TPSs ($\Delta_2^* \sim 10^{-14}\text{–}10^{-10}$ verified at $N=3,4$). Thus no valid $k=2$ spectral obstruction can exclude GUE spectra at $N \le 8$.*
   - *For any $N > 8$ and any $\delta \in (0, 1)$, if $H_0^{(8)}$ is a $2$-local $8$-qubit Hamiltonian matching the $256$-point Wigner semicircle quantiles ($M(8,2) = 276 > 255$), the strictly $2$-local Hamiltonian $H_N = \sqrt{1-\delta^2}(H_0^{(8)} \otimes I_{N-8}) + \delta (I_8 \otimes H_{\mathrm{2-loc}}^{(N-8)})$ has $\Delta_2(H_N) = 0$ while its empirical spectral measure satisfies $W_2(\mu_{H_N}, \rho_{\mathrm{sc}}) = O(\delta)$ (and can display GUE-like level-spacing ratios $\langle r \rangle \approx 0.52\text{–}0.60$). Thus **no $W_2$-continuous global moment or DOS functional** can separate all $2$-local spectra from GUE.*
2. ***(Rigorous Finite-$D$ GUE Metric-Entropy Obstruction for $M(N, k) < 2^N - 1$.)***
   *Let $H_{\mathrm{GUE}} = \frac{1}{\sqrt{D}} G$ with $G$ standard $D \times D$ GUE ($D = 2^N$) and let $\tilde{H}_{\mathrm{GUE}} = H_{\mathrm{GUE}} - \frac{\operatorname{Tr} H_{\mathrm{GUE}}}{D} I$. Whenever $M_+ < D$ (in particular, $k = 2$ and all $N \ge 9$),*
   $$\mathbb{P}\!\left(\Delta_k^*(\tilde{H}_{\mathrm{GUE}}) \le \frac{\varepsilon^2}{4}\right) \le \left(\frac{5}{\varepsilon}\right)^{M_+} \left(\frac{4e}{\sqrt{3}}\, D\, \varepsilon\right)^D + \mathbb{P}\!\left(\|H_{\mathrm{GUE}}\|_2 > 2\right).$$
   *In particular, choosing $\varepsilon = \big(5^{M_+/D}\frac{4e^2}{\sqrt{3}}\, D\big)^{-D/(D - M_+)}$ yields with probability $\ge 1 - e^{-D} - e^{-c D^2}$:*
   $$\Delta_k^*(\tilde{H}_{\mathrm{GUE}}) \ge \frac{1}{4}\left(5^{M_+/D}\frac{4e^2}{\sqrt{3}}\, D\right)^{-2D/(D - M_+)} > 0.$$

*Proof of (2).* Let $y = \sqrt{D}\lambda$ be the unscaled GUE eigenvalues with sorted joint density $p_{\mathrm{sorted}}(y_1,\dots,y_D) = \frac{D!}{\tilde{Z}_D}\Delta(y)^2 e^{-\frac{1}{2}\sum y_i^2} = |\det[\phi_{j-1}(y_i)]_{i,j=1}^D|^2$, where $\phi_j(y) = \frac{He_j(y)}{\sqrt{j!(2\pi)^{1/2}}} e^{-y^2/4}$ are the $L^2(\mathbb{R})$-orthonormal Hermite functions. By Hadamard's inequality,
$$p_{\mathrm{sorted}}(y) \le \prod_{i=1}^D K_D(y_i, y_i), \qquad K_D(y, y) := \sum_{j=0}^{D-1} \phi_j(y)^2.$$
Using Mehler's generating kernel for any $z \in (0, 1)$,
$$K_D(y,y) \le z^{-(D-1)}\sum_{j=0}^\infty \phi_j(y)^2 z^j = \frac{z^{-(D-1)}}{\sqrt{2\pi(1-z^2)}} \exp\!\left(-\frac{y^2}{2}\frac{1-z}{1+z}\right) \le \frac{z^{-(D-1)}}{\sqrt{2\pi(1-z^2)}}.$$
Setting $z = 1 - \frac{1}{2D}$ ($D \ge 2$) gives $z^{-(D-1)} \le \sqrt{e}$ and $1 - z^2 \ge \frac{3}{4D}$, hence $K_D(y,y) \le \sqrt{\frac{2e}{3\pi}}\sqrt{D}$ uniformly for all $y \in \mathbb{R}$. Changing variables $\lambda = y/\sqrt{D}$ ($dy_1\cdots dy_D = D^{D/2} d\lambda_1\cdots d\lambda_D$) yields $p_{\mathrm{sorted}}(\lambda) \le \big(\sqrt{\frac{2e}{3\pi}}\, D\big)^D$.

Now, on the high-probability event $\|H_{\mathrm{GUE}}\|_2 \le 2$ (concentrating around $1$ with failure $\le e^{-c D^2}$), if $\Delta_k^*(\tilde{H}_{\mathrm{GUE}}) \le \varepsilon^2 / 4$, there exists $H_{\le k}^{\mathrm{all}} \in \mathcal{H}_{\le k}^{\mathrm{all}}$ with $\|H_{\le k}^{\mathrm{all}}\|_2 \le \|H_{\mathrm{GUE}}\|_2 \le 2$ and $\|H_{\mathrm{GUE}} - H_{\le k}^{\mathrm{all}}\|_2 \le \varepsilon$. Covering the $M_+$-dimensional ball $B_{M_+}(2)$ by an $\varepsilon$-net of size at most $(1 + \frac{4}{\varepsilon})^{M_+} \le (\frac{5}{\varepsilon})^{M_+}$, Hoffman–Wielandt and the triangle inequality place $\vec{\lambda}_{\mathrm{GUE}}$ within Euclidean radius $2\varepsilon\sqrt{D}$ of at least one net point's sorted spectrum. Since the Euclidean ball of radius $2\varepsilon\sqrt{D}$ in $\mathbb{R}^D$ has volume $V_D (2\varepsilon\sqrt{D})^D \le \big(\frac{2\pi e}{D}\big)^{D/2} (2\varepsilon\sqrt{D})^D = \big(2\sqrt{2\pi e}\,\varepsilon\big)^D$, multiplying by $p_{\mathrm{sorted}}(\lambda) \le \big(\sqrt{\frac{2e}{3\pi}}\, D\big)^D$ and taking a union bound over the net gives
$$\mathbb{P}\!\left(\Delta_k^*(\tilde{H}_{\mathrm{GUE}}) \le \frac{\varepsilon^2}{4},\ \|H_{\mathrm{GUE}}\|_2 \le 2\right) \le \left(\frac{5}{\varepsilon}\right)^{M_+} \left(2\sqrt{2\pi e}\sqrt{\frac{2e}{3\pi}}\, D\,\varepsilon\right)^D = \left(\frac{5}{\varepsilon}\right)^{M_+} \left(\frac{4e}{\sqrt{3}}\, D\,\varepsilon\right)^D.$$
Substituting $\varepsilon = \big(5^{M_+/D}\frac{4e^2}{\sqrt{3}}\, D\big)^{-D/(D - M_+)}$ makes the first term equal $e^{-D}$. $\blacksquare$

---

## 4. Numerical Verification Summary

Compiled and run via:
```bash
g++ -O3 -std=c++20 -Wall -Wextra -Wpedantic -march=native -Isrc tests/test_extensions.cpp -o build/test_extensions -llapack -lblas -lm
./build/test_extensions
```
Zero compiler warnings; all assertions pass (`35` rows exported to [`results/math_extensions_verification.csv`](../results/math_extensions_verification.csv)):

- **Theorem 6 (Rank-1 $k \ge 2$):** Exact identities $A_2(\phi) \equiv 3$ ($N=3$) and Rains's singlet-triplet distribution $q_s \ge 0$ verified to `< 1e-11`. Multi-start $\mathbb{CP}^{D-1}$ optimization across $N \in \{4,5,6\}$ and $k \in \{2,\dots,N-1\}$ matches $\Delta_{k,\min}(N)$ to `5.1e-15` with no violations.
- **Theorem 7 (Rank-$r$ $k=2$ Counterexamples):** Exact $N=3, r=3$ and $N=4, r=6$ 2-local projectors achieve $\Delta_2 = 0$ (`< 1e-14`), beating exhaustive classical subset minima $\frac{1}{15} = 0.066667$. Strict quantum advantage also verified at $N=4, r=5$ (`0.056572 < 0.090909`) and $N=4, r=7$ (`0.020432 < 0.079365`).
- **Theorem 8 (1-Local Collapse & SFF Obstruction):** Exact Wasserstein collapse verified against $U(D)$ optimization (`W2_exact = 0.00748727 <= U(D)_opt = 0.00748727` at $N=3$; `0.00777081 <= 0.00777081` at $N=4$). Across ensembles ($N=3..6$), 1-local spectra have `0` SFF/inversion floors, while GUE spectra ($\kappa_4 \approx 1.94\text{–}1.99 < 3 - 2/N$) have strictly positive interval-certified SFF floors on $8/8$ ($N=4,5$) and $5/5$ ($N=6$) samples (and $7/8$ at $N=3$).
- **Theorem 9 (Mehler Bound & Coarse No-Go):** $\sup_y K_D(y,y)/\sqrt{D}$ evaluates to `0.3270` ($D=8$) down to `0.3185` ($D=512$), strictly below the elementary Mehler bound $\sqrt{2e/(3\pi)} \approx 0.7595$. At $N=9$, the strictly 2-local construction $H_4 \otimes I_5 + \delta I_4 \otimes H_5$ ($\delta=0.08$) achieves $\Delta_2 = 0$ with $\kappa_4 = 1.855$ and $\langle r \rangle = 0.5201$.
