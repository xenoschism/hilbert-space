#include "emergent_geometry.hpp"
#include "mereology_engine.hpp"
#include "pauli_transform.hpp"

#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace hilbert;

static std::vector<cplx> random_hermitian(std::size_t D, std::mt19937_64& rng, bool traceless = true) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<cplx> A(D * D);
    for (std::size_t i = 0; i < D; ++i) {
        A[i * D + i] = cplx(gauss(rng), 0.0);
        for (std::size_t j = i + 1; j < D; ++j) {
            cplx z(gauss(rng) / std::sqrt(2.0), gauss(rng) / std::sqrt(2.0));
            A[i * D + j] = z;
            A[j * D + i] = std::conj(z);
        }
    }
    if (traceless) {
        cplx tr(0.0, 0.0);
        for (std::size_t i = 0; i < D; ++i) tr += A[i * D + i];
        tr /= static_cast<double>(D);
        for (std::size_t i = 0; i < D; ++i) A[i * D + i] -= tr;
    }
    // Normalize so (1/D) Tr(H^2) = 1
    double norm2 = 0.0;
    for (const auto& z : A) norm2 += std::norm(z);
    const double scale = std::sqrt(static_cast<double>(D) / norm2);
    for (auto& z : A) z *= scale;
    return A;
}

static std::vector<cplx> mat_vec(const std::vector<cplx>& M, const std::vector<cplx>& v, std::size_t D) {
    std::vector<cplx> out(D, cplx(0.0, 0.0));
    for (std::size_t r = 0; r < D; ++r) {
        cplx s(0.0, 0.0);
        for (std::size_t c = 0; c < D; ++c) {
            s += M[r * D + c] * v[c];
        }
        out[r] = s;
    }
    return out;
}

static void test_pauli_transform(std::mt19937_64& rng) {
    std::cout << "[Test 1] Fast Walsh-Hadamard Pauli Transform & Brute-Force Comparison...\n";
    for (int N : {2, 3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        auto H = random_hermitian(D, rng);
        auto coeffs = pauli_decompose(H, N);
        auto H_rec = pauli_reconstruct(coeffs, N);

        double max_err = 0.0;
        for (std::size_t i = 0; i < D * D; ++i) {
            max_err = std::max(max_err, std::abs(H[i] - H_rec[i]));
        }
        assert(max_err < 1e-12);

        if (N <= 3) {
            // Compare against brute-force (1/D) Tr(P_{a,b} H)
            double bf_err = 0.0;
            for (std::size_t a = 0; a < D; ++a) {
                for (std::size_t b = 0; b < D; ++b) {
                    auto P = build_pauli_matrix(a, b, N);
                    // Verify P is Hermitian
                    for (std::size_t r = 0; r < D; ++r) {
                        for (std::size_t c = 0; c < D; ++c) {
                            assert(std::abs(P[r * D + c] - std::conj(P[c * D + r])) < 1e-13);
                        }
                    }
                    auto PH = mat_mul(P, H, D);
                    cplx tr(0.0, 0.0);
                    for (std::size_t i = 0; i < D; ++i) tr += PH[i * D + i];
                    double c_bf = tr.real() / static_cast<double>(D);
                    bf_err = std::max(bf_err, std::abs(c_bf - coeffs[a * D + b]));
                    assert(std::abs(tr.imag()) < 1e-12);
                }
            }
            assert(bf_err < 1e-12);
        }
    }
    std::cout << "  PASS: Pauli decompose/reconstruct & brute-force trace match (< 1e-12)\n";
}

// Compute sum_i (1/2) d^2 S_L(rho_i)/dt^2|_{t=0} for a fixed pure state |psi>
// using exact unitary evolution U(dt) = V diag(exp(-i E dt)) V^dagger.
static double linear_entropy_accel(const std::vector<cplx>& U_plus,
                                   const std::vector<cplx>& U_minus,
                                   const std::vector<cplx>& psi,
                                   int N,
                                   double dt) {
    const std::size_t D = std::size_t(1) << N;
    auto psi_p = mat_vec(U_plus, psi, D);
    auto psi_m = mat_vec(U_minus, psi, D);

    double sum_accel = 0.0;
    for (int i = 0; i < N; ++i) {
        auto rho_p = reduced_density_1(psi_p, N, i);
        auto rho_m = reduced_density_1(psi_m, N, i);
        auto tr2 = [](const std::vector<cplx>& r) {
            // Tr(rho^2) = sum_{a,b} |rho_{ab}|^2 for Hermitian 2x2 rho
            double s = 0.0;
            for (const auto& z : r) s += std::norm(z);
            return s;
        };
        const double sl_p = 1.0 - tr2(rho_p);
        const double sl_m = 1.0 - tr2(rho_m);
        // Since S_L(0) = 0 and dS_L/dt(0) = 0 for a product state across i | rest,
        // S_L(dt) = (1/2) S_L''(0) dt^2 + O(dt^3), so (S_L(dt) + S_L(-dt)) / (2 dt^2) = (1/2) S_L''(0) + O(dt^2).
        sum_accel += (sl_p + sl_m) / (2.0 * dt * dt);
    }
    return sum_accel;
}

static void test_theorem1_exact_mereology(std::mt19937_64& rng) {
    std::cout << "[Test 2] Theorem 1: Exact Equivalence of Quantum Mereology & Pauli-Weight Locality...\n";
    const int N = 3;
    const std::size_t D = std::size_t(1) << N;
    auto H = random_hermitian(D, rng);
    auto metrics = compute_pauli_metrics(H, N);

    // Exact time-evolution operators at small dt
    auto eig = diagonalize_hermitian(H, D);
    const double dt = 1e-4;
    auto make_U_t = [&](double t) {
        std::vector<cplx> B(D * D);
        for (std::size_t k = 0; k < D; ++k) {
            const cplx phase = std::exp(cplx(0.0, -eig.eigenvalues[k] * t));
            for (std::size_t j = 0; j < D; ++j) {
                B[k * D + j] = phase * std::conj(eig.eigenvectors[j * D + k]);
            }
        }
        return mat_mul(eig.eigenvectors, B, D);
    };
    auto U_plus = make_U_t(dt);
    auto U_minus = make_U_t(-dt);

    // 1) Deterministic exact single-qubit 2-design: 6 Pauli eigenstates per qubit
    const double inv_s2 = 1.0 / std::sqrt(2.0);
    const std::vector<std::array<cplx, 2>> design_states = {
        {cplx(1, 0), cplx(0, 0)},
        {cplx(0, 0), cplx(1, 0)},
        {cplx(inv_s2, 0), cplx(inv_s2, 0)},
        {cplx(inv_s2, 0), cplx(-inv_s2, 0)},
        {cplx(inv_s2, 0), cplx(0, inv_s2)},
        {cplx(inv_s2, 0), cplx(0, -inv_s2)}
    };

    double design_sum = 0.0;
    const int total_design = 6 * 6 * 6;
    for (int s0 = 0; s0 < 6; ++s0) {
        for (int s1 = 0; s1 < 6; ++s1) {
            for (int s2 = 0; s2 < 6; ++s2) {
                std::vector<cplx> psi(D);
                for (std::size_t idx = 0; idx < D; ++idx) {
                    const int b0 = (idx >> 0) & 1;
                    const int b1 = (idx >> 1) & 1;
                    const int b2 = (idx >> 2) & 1;
                    psi[idx] = design_states[s0][b0] * design_states[s1][b1] * design_states[s2][b2];
                }
                design_sum += linear_entropy_accel(U_plus, U_minus, psi, N, dt);
            }
        }
    }
    const double G_design = design_sum / static_cast<double>(total_design);
    const double err_design = std::abs(G_design - metrics.mereology_G);
    std::cout << "  G(Theorem 1) = " << std::setprecision(10) << metrics.mereology_G
              << ", G(Exact 2-design dt=1e-4) = " << G_design
              << ", diff = " << err_design << "\n";
    assert(err_design < 1e-6);

    // 2) Monte Carlo Haar check for G_bip(U) across bipartitions i | bar{i}
    std::normal_distribution<double> gauss(0.0, 1.0);
    auto sample_haar_vec = [&](std::size_t dim) {
        std::vector<cplx> v(dim);
        double n2 = 0.0;
        for (std::size_t k = 0; k < dim; ++k) {
            v[k] = cplx(gauss(rng), gauss(rng));
            n2 += std::norm(v[k]);
        }
        double inv = 1.0 / std::sqrt(n2);
        for (auto& z : v) z *= inv;
        return v;
    };

    const int n_mc = 4000;
    double mc_bip_sum = 0.0;
    for (int m = 0; m < n_mc; ++m) {
        for (int i = 0; i < N; ++i) {
            auto a_vec = sample_haar_vec(2);
            auto b_vec = sample_haar_vec(D / 2);
            std::vector<cplx> psi(D);
            const std::size_t mask = std::size_t(1) << i;
            std::size_t b_idx = 0;
            for (std::size_t rest = 0; rest < D; ++rest) {
                if (rest & mask) continue;
                psi[rest] = a_vec[0] * b_vec[b_idx];
                psi[rest | mask] = a_vec[1] * b_vec[b_idx];
                ++b_idx;
            }
            auto psi_p = mat_vec(U_plus, psi, D);
            auto psi_m = mat_vec(U_minus, psi, D);
            auto rho_p = reduced_density_1(psi_p, N, i);
            auto rho_m = reduced_density_1(psi_m, N, i);
            auto tr2 = [](const std::vector<cplx>& r) {
                double s = 0.0;
                for (const auto& z : r) s += std::norm(z);
                return s;
            };
            mc_bip_sum += ((1.0 - tr2(rho_p)) + (1.0 - tr2(rho_m))) / (2.0 * dt * dt);
        }
    }
    const double G_bip_mc = mc_bip_sum / static_cast<double>(n_mc);
    const double err_bip = std::abs(G_bip_mc - metrics.mereology_G_bip);
    std::cout << "  G_bip(Theorem 1) = " << metrics.mereology_G_bip
              << ", G_bip(Haar MC 4k) = " << G_bip_mc
              << ", diff = " << err_bip << "\n";
    assert(err_bip < 0.05);
    std::cout << "  PASS: Theorem 1 identities verified numerically!\n";
}

static void test_theorem2_spectral_obstructions(std::mt19937_64& rng) {
    std::cout << "[Test 3] Theorem 2: Hypercontractivity, 1-Local Kurtosis Ceiling, & Projector Obstruction...\n";
    // 1) Hypercontractivity bound check for p = 2.5, 3, 4, 6 on random Hamiltonians
    for (int N : {3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        for (int trial = 0; trial < 5; ++trial) {
            auto H = random_hermitian(D, rng);
            auto eig = diagonalize_hermitian(H, D);
            auto coeffs = pauli_decompose(H, N);
            const double l2 = normalized_schatten_p(eig.eigenvalues, 2.0);
            for (double p : {2.5, 3.0, 4.0, 6.0}) {
                const double lp = normalized_schatten_p(eig.eigenvalues, p);
                const double lhs = (lp * lp) / (l2 * l2);
                double rhs = 0.0;
                for (std::size_t a = 0; a < D; ++a) {
                    for (std::size_t b = 0; b < D; ++b) {
                        const int w = std::popcount(a | b);
                        rhs += std::pow(p - 1.0, w) * coeffs[a * D + b] * coeffs[a * D + b];
                    }
                }
                assert(lhs <= rhs + 1e-11);
            }
        }
    }

    // 2) Sharp 1-local kurtosis identity: kappa_4(H_1) = 3 - 2 * sum_i ||h_i||^4 <= 3 - 2/N
    std::normal_distribution<double> gauss(0.0, 1.0);
    for (int N : {2, 3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        std::vector<double> coeffs(D * D, 0.0);
        double norm2 = 0.0;
        std::vector<double> h_norm2(N, 0.0);
        for (int i = 0; i < N; ++i) {
            const std::size_t bit = std::size_t(1) << i;
            double x = gauss(rng), y = gauss(rng), z = gauss(rng);
            coeffs[bit * D + 0] = x;
            coeffs[bit * D + bit] = y;
            coeffs[0 * D + bit] = z;
            h_norm2[i] = x * x + y * y + z * z;
            norm2 += h_norm2[i];
        }
        const double inv_s = 1.0 / std::sqrt(norm2);
        for (double& c : coeffs) c *= inv_s;
        double sum_h4 = 0.0;
        for (int i = 0; i < N; ++i) {
            const double hi2 = h_norm2[i] / norm2;
            sum_h4 += hi2 * hi2;
        }
        auto H1 = pauli_reconstruct(coeffs, N);
        auto eig = diagonalize_hermitian(H1, D);
        auto spec = compute_spectral_obstruction(eig.eigenvalues, N);
        const double expected_k4 = 3.0 - 2.0 * sum_h4;
        assert(std::abs(spec.kurtosis - expected_k4) < 1e-11);
        assert(spec.kurtosis <= 3.0 - 2.0 / N + 1e-11);
        assert(spec.delta1_lower == 0.0);
    }

    // 3) Rank-1 projector obstruction check for N=3, 4 (k=1) and N=6, 7 (k=2)
    for (int N : {3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        std::vector<double> raw(D, -1.0);
        raw[0] = static_cast<double>(D - 1);
        auto lam = normalize_spectrum(raw);
        auto spec = compute_spectral_obstruction(lam, N);
        assert(spec.kurtosis > 3.0 - 2.0 / N);
        assert(spec.delta1_lower > 0.0);
        assert(spec.G_lower > 0.0);

        auto U0 = random_haar_unitary(D, rng);
        OptimizationConfig cfg;
        cfg.max_iters = 200;
        auto resG = optimize_tps(lam, N, U0, [](int w) { return mereology_weight(w); }, cfg);
        assert(resG.metrics.mereology_G + 1e-10 >= spec.G_lower);
        assert(resG.metrics.delta_1 + 1e-10 >= spec.delta1_lower);

        std::cout << "  N=" << N << " Rank-1 projector (k=1): G* = " << resG.metrics.mereology_G
                  << " >= floor " << spec.G_lower
                  << "; Delta_1* = " << resG.metrics.delta_1
                  << " >= floor " << spec.delta1_lower << "\n";
    }
    {
        // N=6 (D=64): D = 64 triggers k=2 obstruction via p -> 2+ and p > 2
        const int N = 6;
        const std::size_t D = std::size_t(1) << N;
        std::vector<double> raw(D, -1.0);
        raw[0] = static_cast<double>(D - 1);
        auto lam = normalize_spectrum(raw);
        auto spec = compute_spectral_obstruction(lam, N);
        assert(spec.delta2_lower > 0.0);

        auto U0 = random_haar_unitary(D, rng);
        OptimizationConfig cfg;
        cfg.max_iters = 80;
        auto resD2 = optimize_tps(lam, N, U0, [](int w) { return (w > 2) ? 1.0 : 0.0; }, cfg);
        assert(resD2.metrics.delta_2 + 1e-10 >= spec.delta2_lower);
        std::cout << "  N=6 Rank-1 projector (k=2): Delta_2* = " << resD2.metrics.delta_2
                  << " >= floor " << spec.delta2_lower << " (at p=" << spec.best_p_k2 << ")\n";
    }
    std::cout << "  PASS: Theorem 2 inequalities verified!\n";
}

static void test_theorem3_riemannian_gradient(std::mt19937_64& rng) {
    std::cout << "[Test 4] Theorem 3: Riemannian Gradient & Commuting-Layer Stationarity...\n";
    const int N = 3;
    const std::size_t D = 8;

    auto H0 = random_hermitian(D, rng);
    auto eig = diagonalize_hermitian(H0, D);
    auto lam = normalize_spectrum(eig.eigenvalues);
    auto U = random_haar_unitary(D, rng);

    auto omega = [](int w) { return mereology_weight(w); };
    auto H = conjugate_diag(U, lam, D);
    std::vector<cplx> phi_H;
    apply_phi_omega(H, N, omega, phi_H);

    // grad_lie = -(2/D) [H, phi_H]
    auto grad_lie = commutator(H, phi_H, D);
    for (auto& z : grad_lie) z *= (-2.0 / static_cast<double>(D));

    // Random skew-Hermitian direction Z (Z^dagger = -Z)
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<cplx> Z(D * D, cplx(0.0, 0.0));
    for (std::size_t i = 0; i < D; ++i) {
        Z[i * D + i] = cplx(0.0, gauss(rng));
        for (std::size_t j = i + 1; j < D; ++j) {
            cplx z(gauss(rng), gauss(rng));
            Z[i * D + j] = z;
            Z[j * D + i] = -std::conj(z);
        }
    }

    // Directional derivative <Z, grad_lie> = Re Tr(Z^dagger grad_lie) = -Tr(Z grad_lie)
    double dir_deriv = 0.0;
    for (std::size_t i = 0; i < D * D; ++i) {
        dir_deriv += (std::conj(Z[i]) * grad_lie[i]).real();
    }

    // Central finite difference via Cayley step exp(eps Z) U = Cayley(eps Z) U + O(eps^3)
    const double eps = 1e-6;
    auto U_p = cayley_retract(Z, eps, U, D);
    auto U_m = cayley_retract(Z, -eps, U, D);
    std::vector<cplx> tmp;
    double fp = apply_phi_omega(conjugate_diag(U_p, lam, D), N, omega, tmp);
    double fm = apply_phi_omega(conjugate_diag(U_m, lam, D), N, omega, tmp);
    double fd_deriv = (fp - fm) / (2.0 * eps);

    double err = std::abs(dir_deriv - fd_deriv);
    std::cout << "  Analytic <Z, grad F> = " << std::setprecision(10) << dir_deriv
              << ", Central FD = " << fd_deriv << ", err = " << err << "\n";
    assert(err < 1e-8);

    // Commuting-layer Hamiltonian check (classical Z spin glass with 1-, 2-, 3-body Z terms)
    std::vector<double> c_ising(D * D, 0.0);
    c_ising[0 * D + 1] = 0.5;   // Z_0
    c_ising[0 * D + 2] = -0.3;  // Z_1
    c_ising[0 * D + 3] = 0.8;   // Z_0 Z_1
    c_ising[0 * D + 6] = -0.4;  // Z_1 Z_2
    c_ising[0 * D + 7] = 0.6;   // Z_0 Z_1 Z_2
    auto H_ising = pauli_reconstruct(c_ising, N);
    std::vector<cplx> phi_ising;
    apply_phi_omega(H_ising, N, omega, phi_ising);
    auto comm = commutator(H_ising, phi_ising, D);
    double comm_norm = frobenius_norm(comm);
    assert(comm_norm < 1e-12);
    std::cout << "  Commuting-layer Ising ||[H, Phi(H)]||_F = " << comm_norm << "\n";
    std::cout << "  PASS: Theorem 3 gradient & commuting-layer stationarity verified!\n";
}

// Compute exact subset linear entropy S_L(rho_S) = 1 - Tr(rho_S^2) for pure |psi> and bitmask S.
static double subset_linear_entropy(const std::vector<cplx>& psi, int N, std::size_t mask) {
    const std::size_t D = std::size_t(1) << N;
    const int k = std::popcount(mask);
    if (k == 0 || k == N) return 0.0;
    const std::size_t dS = std::size_t(1) << k;
    const std::size_t dC = D / dS;

    std::vector<int> s_bits, c_bits;
    for (int j = 0; j < N; ++j) {
        if ((mask >> j) & 1u) s_bits.push_back(j);
        else c_bits.push_back(j);
    }

    std::vector<cplx> Psi(dS * dC, cplx(0.0, 0.0));
    for (std::size_t idx = 0; idx < D; ++idx) {
        std::size_t a = 0, b = 0;
        for (int p = 0; p < k; ++p) {
            if ((idx >> s_bits[p]) & 1u) a |= (std::size_t(1) << p);
        }
        for (int p = 0; p < N - k; ++p) {
            if ((idx >> c_bits[p]) & 1u) b |= (std::size_t(1) << p);
        }
        Psi[a * dC + b] = psi[idx];
    }

    double tr_rho2 = 0.0;
    for (std::size_t a1 = 0; a1 < dS; ++a1) {
        for (std::size_t a2 = 0; a2 < dS; ++a2) {
            cplx entry(0.0, 0.0);
            for (std::size_t c = 0; c < dC; ++c) {
                entry += Psi[a1 * dC + c] * std::conj(Psi[a2 * dC + c]);
            }
            tr_rho2 += std::norm(entry);
        }
    }
    return 1.0 - tr_rho2;
}

static std::vector<cplx> normalized_rank1_projector(const std::vector<cplx>& psi, int N) {
    const std::size_t D = std::size_t(1) << N;
    const double scale = static_cast<double>(D) / std::sqrt(static_cast<double>(D - 1));
    std::vector<cplx> H(D * D);
    for (std::size_t r = 0; r < D; ++r) {
        for (std::size_t c = 0; c < D; ++c) {
            cplx val = psi[r] * std::conj(psi[c]);
            if (r == c) val -= 1.0 / static_cast<double>(D);
            H[r * D + c] = scale * val;
        }
    }
    return H;
}

static void test_theorem4_rank1_exact(std::mt19937_64& rng) {
    std::cout << "[Test 5] Theorem 4: Exact Rank-1 Projector Entanglement Decomposition...\n";
    std::normal_distribution<double> gauss(0.0, 1.0);

    for (int N : {3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        std::vector<std::vector<cplx>> test_states;

        // 1) Product state |0...0>
        {
            std::vector<cplx> p(D, cplx(0.0, 0.0));
            p[0] = cplx(1.0, 0.0);
            test_states.push_back(std::move(p));
        }
        // 2) GHZ state (|0...0> + |1...1>)/sqrt(2)
        {
            std::vector<cplx> g(D, cplx(0.0, 0.0));
            g[0] = cplx(1.0 / std::sqrt(2.0), 0.0);
            g[D - 1] = cplx(1.0 / std::sqrt(2.0), 0.0);
            test_states.push_back(std::move(g));
        }
        // 3) W state
        {
            std::vector<cplx> w(D, cplx(0.0, 0.0));
            const double amp = 1.0 / std::sqrt(static_cast<double>(N));
            for (int j = 0; j < N; ++j) w[std::size_t(1) << j] = cplx(amp, 0.0);
            test_states.push_back(std::move(w));
        }
        // 4) Bell pair (x) product
        {
            std::vector<cplx> bp(D, cplx(0.0, 0.0));
            bp[0] = cplx(1.0 / std::sqrt(2.0), 0.0);
            bp[3] = cplx(1.0 / std::sqrt(2.0), 0.0);
            test_states.push_back(std::move(bp));
        }
        // 5) 2 Haar-random pure states
        for (int s = 0; s < 2; ++s) {
            std::vector<cplx> r(D);
            double n2 = 0.0;
            for (std::size_t i = 0; i < D; ++i) {
                r[i] = cplx(gauss(rng), gauss(rng));
                n2 += std::norm(r[i]);
            }
            double inv = 1.0 / std::sqrt(n2);
            for (auto& z : r) z *= inv;
            test_states.push_back(std::move(r));
        }

        double max_err_d1 = 0.0, max_err_gbip = 0.0, max_err_G = 0.0;
        for (const auto& psi : test_states) {
            auto H = normalized_rank1_projector(psi, N);
            auto m = compute_pauli_metrics(H, N);

            double sum_single_SL = 0.0;
            for (int i = 0; i < N; ++i) {
                sum_single_SL += subset_linear_entropy(psi, N, std::size_t(1) << i);
            }
            double sum_all_SL = 0.0;
            for (std::size_t mask = 0; mask < D; ++mask) {
                sum_all_SL += subset_linear_entropy(psi, N, mask);
            }

            const double Dm1 = static_cast<double>(D - 1);
            const double halfD = static_cast<double>(D / 2);
            const double N_d = static_cast<double>(N);

            const double d1_exact = (Dm1 - N_d) / Dm1 + (2.0 / Dm1) * sum_single_SL;
            const double gbip_exact = (2.0 * static_cast<double>(D)) / (3.0 * (halfD + 1.0) * Dm1) *
                                      (N_d * (halfD - 1.0) + (halfD + 2.0) * sum_single_SL);
            const double G_exact = (4.0 / (3.0 * Dm1)) *
                                   (N_d * (halfD - std::pow(4.0 / 3.0, N - 1)) +
                                    halfD * sum_single_SL +
                                    0.75 * N_d * std::pow(2.0 / 3.0, N) * sum_all_SL);

            max_err_d1 = std::max(max_err_d1, std::abs(m.delta_1 - d1_exact));
            max_err_gbip = std::max(max_err_gbip, std::abs(m.mereology_G_bip - gbip_exact));
            max_err_G = std::max(max_err_G, std::abs(m.mereology_G - G_exact));

            assert(m.delta_1 >= (Dm1 - N_d) / Dm1 - 1e-12);
            const double G_min = (4.0 / (3.0 * Dm1)) * N_d * (halfD - std::pow(4.0 / 3.0, N - 1));
            assert(m.mereology_G >= G_min - 1e-12);
        }
        std::cout << "  N=" << N << " max errors: d1=" << max_err_d1
                  << ", G_bip=" << max_err_gbip << ", G=" << max_err_G << "\n";
        assert(max_err_d1 < 1e-11);
        assert(max_err_gbip < 1e-11);
        assert(max_err_G < 1e-11);
    }
    std::cout << "  PASS: Theorem 4 exact identities verified (< 1e-11)!\n";
}

static int min_ordered_hamming_sum(int N, int r) {
    const int D = 1 << N;
    std::vector<int> sel(D, 0);
    std::fill(sel.begin(), sel.begin() + r, 1);
    std::sort(sel.begin(), sel.end(), std::greater<int>());

    int best = std::numeric_limits<int>::max();
    do {
        std::vector<int> pts;
        pts.reserve(r);
        for (int x = 0; x < D; ++x) {
            if (sel[x]) pts.push_back(x);
        }
        int s = 0;
        for (int i = 0; i < r; ++i) {
            for (int j = i + 1; j < r; ++j) {
                s += 2 * std::popcount(static_cast<unsigned>(pts[i] ^ pts[j]));
            }
        }
        best = std::min(best, s);
    } while (std::prev_permutation(sel.begin(), sel.end()));
    return best;
}

static void test_theorem5_rank_r_exact(std::mt19937_64& rng) {
    std::cout << "[Test 6] Theorem 5: Rank-r Projector Collapse & Ahlswede-Katona Exactness...\n";
    auto test_case = [&](int N, int r, double expected_num, double expected_den) {
        const std::size_t D = std::size_t(1) << N;
        const int hsum = min_ordered_hamming_sum(N, r);
        const double d1_formula =
            1.0 - static_cast<double>(N * r * r - 2 * hsum) / static_cast<double>(r * (static_cast<int>(D) - r));
        const double d1_closed = expected_num / expected_den;
        assert(std::abs(d1_formula - d1_closed) < 1e-13);

        std::vector<double> raw(D, -static_cast<double>(r));
        for (int i = 0; i < r; ++i) raw[i] = static_cast<double>(D) - r;
        auto lam = normalize_spectrum(raw);

        double best_d1 = 1e9;
        OptimizationConfig cfg{260, 1e-9, 1e-12, 0.5};
        for (int s = 0; s < 6; ++s) {
            auto U0 = random_haar_unitary(D, rng);
            auto res = optimize_tps(lam, N, U0, [](int w) { return (w > 1) ? 1.0 : 0.0; }, cfg);
            best_d1 = std::min(best_d1, res.metrics.delta_1);
        }
        std::cout << "  N=" << N << ", r=" << r << ": exact=" << d1_formula
                  << ", num_opt=" << best_d1 << ", diff=" << std::abs(best_d1 - d1_formula) << "\n";
        assert(best_d1 >= d1_formula - 1e-9);
        assert(std::abs(best_d1 - d1_formula) < 1e-5);
    };

    test_case(3, 1, 4.0, 7.0);
    test_case(3, 2, 1.0, 3.0);
    test_case(3, 3, 4.0, 15.0);
    test_case(3, 4, 0.0, 1.0);
    test_case(4, 1, 11.0, 15.0);
    test_case(4, 2, 4.0, 7.0);
    test_case(4, 3, 19.0, 39.0);
    std::cout << "  PASS: Theorem 5 rank-r exact minima verified!\n";
}

int main() {
    std::mt19937_64 rng(20261130ULL);
    test_pauli_transform(rng);
    test_theorem1_exact_mereology(rng);
    test_theorem2_spectral_obstructions(rng);
    test_theorem3_riemannian_gradient(rng);
    test_theorem4_rank1_exact(rng);
    test_theorem5_rank_r_exact(rng);
    std::cout << "\nALL THEOREM VERIFICATION TESTS PASSED!\n";
    return 0;
}
