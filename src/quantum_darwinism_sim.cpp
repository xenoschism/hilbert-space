#include "spacetime_ether.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

using namespace hilbert;

namespace {

// Fast exact von Neumann entropy S(rho_A) for an arbitrary subset A of qubits in an N-qubit pure state |psi>.
// Uses Schmidt symmetry S(rho_A) = S(rho_{A^c}) so the reduced density matrix never exceeds 2^(N/2) x 2^(N/2) = 128 x 128.
double subset_entropy(const std::vector<cplx>& psi,
                      int n_qubits,
                      const std::vector<int>& subset_a) {
    const int k_raw = static_cast<int>(subset_a.size());
    if (k_raw == 0 || k_raw == n_qubits) {
        return 0.0;
    }

    std::vector<bool> in_a(n_qubits, false);
    for (int q : subset_a) in_a[q] = true;

    std::vector<int> a_bits;
    std::vector<int> b_bits;
    a_bits.reserve(k_raw);
    b_bits.reserve(n_qubits - k_raw);
    for (int q = 0; q < n_qubits; ++q) {
        if (in_a[q]) a_bits.push_back(q);
        else b_bits.push_back(q);
    }

    // Choose the smaller side of the bipartition so D_A <= 2^(N/2).
    if (a_bits.size() > b_bits.size()) {
        std::swap(a_bits, b_bits);
    }

    const int k = static_cast<int>(a_bits.size());
    const int m = static_cast<int>(b_bits.size());
    const std::size_t D = std::size_t(1) << n_qubits;
    const std::size_t D_A = std::size_t(1) << k;
    const std::size_t D_B = std::size_t(1) << m;

    std::vector<std::size_t> idxA(D, 0);
    std::vector<std::size_t> idxB(D, 0);
    for (int p = 0; p < k; ++p) {
        const std::size_t mask = std::size_t(1) << a_bits[p];
        const std::size_t val = std::size_t(1) << p;
        for (std::size_t y = 0; y < D; ++y) {
            if (y & mask) idxA[y] |= val;
        }
    }
    for (int p = 0; p < m; ++p) {
        const std::size_t mask = std::size_t(1) << b_bits[p];
        const std::size_t val = std::size_t(1) << p;
        for (std::size_t y = 0; y < D; ++y) {
            if (y & mask) idxB[y] |= val;
        }
    }

    // Reshape psi into row-major D_A x D_B matrix Psi.
    std::vector<cplx> Psi(D_A * D_B);
    for (std::size_t y = 0; y < D; ++y) {
        Psi[idxA[y] * D_B + idxB[y]] = psi[y];
    }

    // Compute rho_A = Psi * Psi^dagger (D_A x D_A row-major) via zgemm_.
    // Row-major Psi (D_A x D_B) is column-major Psi^T (D_B x D_A, lda = D_B).
    // Row-major rho_A^T = Psi^* * Psi^T, so zgemm_("C", "N", D_A, D_A, D_B, 1, Psi, D_B, Psi, D_B, 0, rho, D_A)
    // yields row-major rho_A directly.
    std::vector<cplx> rho(D_A * D_A, cplx(0.0, 0.0));
    const int da = static_cast<int>(D_A);
    const int db = static_cast<int>(D_B);
    const cplx one(1.0, 0.0), zero(0.0, 0.0);
    zgemm_("C", "N", &da, &da, &db, &one, Psi.data(), &db, Psi.data(), &db, &zero, rho.data(), &da);

    return von_neumann_entropy(rho, D_A);
}

struct CoherenceMetrics {
    double coh_S = 0.0;         // |rho_{S, 01}|
    double coh_O = 0.0;         // |rho_{O, 01}|
    double coh_SO_block = 0.0;  // ||rho_{SO}^{(01)}||_F = sqrt(sum_{o,o'} |<0,o|rho_SO|1,o'>|^2)
    double coh_SO_01 = 0.0;     // |<0,0|rho_SO|1,1>| (direct pointer coherence)
    double S_S = 0.0;
    double S_O = 0.0;
    double S_SO = 0.0;
    double I_SO = 0.0;
    double pop_S1 = 0.0;        // Tr(|1><1|_S rho)
    double corr_ZZ = 0.0;       // <Z_S Z_O>
};

CoherenceMetrics measure_so_coherence(const std::vector<cplx>& psi, int n_qubits, int qS, int qO) {
    auto rho_S = reduced_density_1(psi, n_qubits, qS);
    auto rho_O = reduced_density_1(psi, n_qubits, qO);
    auto rho_SO = reduced_density_2(psi, n_qubits, qS, qO);

    CoherenceMetrics m;
    m.coh_S = std::abs(rho_S[1]); // <0|rho_S|1>
    m.coh_O = std::abs(rho_O[1]); // <0|rho_O|1>
    m.pop_S1 = rho_S[3].real();

    // In reduced_density_2(psi, N, qS, qO):
    // idx[0] = (0,0), idx[1] = (0,1), idx[2] = (1,0), idx[3] = (1,1).
    double block_norm2 = 0.0;
    for (int o1 = 0; o1 < 2; ++o1) {
        for (int o2 = 0; o2 < 2; ++o2) {
            const cplx val = rho_SO[(0 * 2 + o1) * 4 + (1 * 2 + o2)];
            block_norm2 += std::norm(val);
        }
    }
    m.coh_SO_block = std::sqrt(block_norm2);
    m.coh_SO_01 = std::abs(rho_SO[0 * 4 + 3]); // <0,0|rho_SO|1,1>

    m.S_S = von_neumann_entropy(rho_S, 2);
    m.S_O = von_neumann_entropy(rho_O, 2);
    m.S_SO = von_neumann_entropy(rho_SO, 4);
    m.I_SO = std::max(0.0, m.S_S + m.S_O - m.S_SO);
    m.corr_ZZ = (rho_SO[0 * 4 + 0] - rho_SO[1 * 4 + 1] - rho_SO[2 * 4 + 2] + rho_SO[3 * 4 + 3]).real();
    return m;
}

} // namespace

int main() {
    const auto t_wall_start = std::chrono::steady_clock::now();

    const int N = 14;
    const std::size_t D = std::size_t(1) << N; // 16384
    const int qS = 0;
    const int qO = 1;
    const int n_env = 12; // qubits 2..13

    // Initial state: (alpha |0>_S + beta |1>_S) \otimes |0>_O \otimes |0...0>_E
    const double p0 = 0.35;
    const double p1 = 0.65;
    const double alpha = std::sqrt(p0);
    const double beta = std::sqrt(p1);

    std::vector<cplx> psi(D, cplx(0.0, 0.0));
    // Basis index convention: bit q corresponds to qubit q.
    // |0>_S |0>_O |0...0>_E -> index 0
    // |1>_S |0>_O |0...0>_E -> index (1 << qS) = 1
    psi[0] = cplx(alpha, 0.0);
    psi[std::size_t(1) << qS] = cplx(beta, 0.0);

    // Build pointer-preserving S-O measurement Hamiltonian + O-E decohering Hamiltonian.
    // H_SO = (g_SO / 2) (I - Z_S) Y_O  [exact pointer preservation: [H_SO, Z_S] = 0]
    // Under P_{a,b} = i^{popcount(a&b)} X^a Z^b:
    //   Y_O = P_{2^qO, 2^qO},   Z_S Y_O = P_{2^qO, 2^qS | 2^qO}.
    const double t_meas = 0.10;
    const double g_SO = (0.5 * M_PI) / t_meas; // rotates |0>_O -> |1>_O when S=|1> over [0, t_meas]

    SparseHamiltonian H_OE(N);
    // Heterogeneous O-E couplings: g_k * Z_O * X_k
    std::vector<double> g_env(n_env);
    for (int idx = 0; idx < n_env; ++idx) {
        const int qE = 2 + idx;
        g_env[idx] = 0.45 + 0.040 * idx + 0.06 * std::sin(1.7 * idx);
        H_OE.add_term(std::uint32_t(1) << qE, std::uint32_t(1) << qO, g_env[idx]);
    }
    // Weak intra-environment Ising coupling to suppress single-spin Poincare recurrences
    const double J_E = 0.05;
    for (int idx = 0; idx + 1 < n_env; ++idx) {
        const int q1 = 2 + idx;
        const int q2 = 2 + idx + 1;
        H_OE.add_term(0, (std::uint32_t(1) << q1) | (std::uint32_t(1) << q2), J_E);
    }

    SparseHamiltonian H_meas_and_OE = H_OE;
    H_meas_and_OE.add_term(std::uint32_t(1) << qO, std::uint32_t(1) << qO, 0.5 * g_SO);
    H_meas_and_OE.add_term(std::uint32_t(1) << qO, (std::uint32_t(1) << qS) | (std::uint32_t(1) << qO), -0.5 * g_SO);

    // Self-check subset_entropy against reduced_density_1 / reduced_density_2 at a non-trivial intermediate check later,
    // plus initial verification at t=0.
    const double H_S_expected = -p0 * std::log(p0) - p1 * std::log(p1);

    std::ofstream coh_csv("results/darwinism_coherence.csv");
    coh_csv << std::fixed << std::setprecision(10);
    coh_csv << "t,norm_drift,coherence_S,coherence_O,coherence_SO_block,coherence_SO_01,"
               "S_S,S_O,S_SO,I_SO,pop_S1,corr_ZZ\n";

    std::ofstream plat_csv("results/darwinism_plateau.csv");
    plat_csv << std::fixed << std::setprecision(10);
    plat_csv << "t,m,f,I_SF_mean,I_SF_std,I_OF_mean,I_OF_std,I_SOF_mean,I_SOF_std,H_S,H_O\n";

    const double dt = 0.025;
    const int n_steps = 100; // t from 0.000 to 2.500
    const int meas_steps = 4; // t_meas = 4 * 0.025 = 0.100
    const int krylov_dim = 18;
    const std::vector<int> plateau_steps = {0, 4, 12, 24, 40, 60}; // t = 0.0, 0.1, 0.3, 0.6, 1.0, 1.5

    std::mt19937_64 rng(42);
    std::vector<int> env_qubits(n_env);
    std::iota(env_qubits.begin(), env_qubits.end(), 2);

    double max_norm_drift = 0.0;
    double max_pop_drift = 0.0;
    double max_entropy_check_err = 0.0;

    std::cout << "=== Quantum Darwinism & Decoherence Branching Simulation (N=" << N
              << ", D=" << D << ") ===\n";
    std::cout << "Partition: S(1 qubit: q0) x O(1 qubit: q1) x E(12 qubits: q2..q13)\n";
    std::cout << "Initial S state: sqrt(" << p0 << ")|0> + sqrt(" << p1 << ")|1>, H(S) = "
              << H_S_expected << " nats\n";

    for (int step = 0; step <= n_steps; ++step) {
        const double t = step * dt;
        const double nrm = vec_norm(psi);
        const double drift = std::abs(nrm - 1.0);
        max_norm_drift = std::max(max_norm_drift, drift);

        const CoherenceMetrics cm = measure_so_coherence(psi, N, qS, qO);
        max_pop_drift = std::max(max_pop_drift, std::abs(cm.pop_S1 - p1));

        // Cross-check subset_entropy against direct reduced_density_1 / 2 on first few steps
        if (step == 0 || step == 10 || step == 40) {
            const double s_s_sub = subset_entropy(psi, N, {qS});
            const double s_so_sub = subset_entropy(psi, N, {qS, qO});
            max_entropy_check_err = std::max(max_entropy_check_err, std::abs(s_s_sub - cm.S_S));
            max_entropy_check_err = std::max(max_entropy_check_err, std::abs(s_so_sub - cm.S_SO));
        }

        coh_csv << t << ","
                << std::scientific << drift << std::fixed << ","
                << cm.coh_S << ","
                << cm.coh_O << ","
                << cm.coh_SO_block << ","
                << cm.coh_SO_01 << ","
                << cm.S_S << ","
                << cm.S_O << ","
                << cm.S_SO << ","
                << cm.I_SO << ","
                << cm.pop_S1 << ","
                << cm.corr_ZZ << "\n";

        if (std::find(plateau_steps.begin(), plateau_steps.end(), step) != plateau_steps.end()) {
            std::cout << "  [Snapshot t=" << std::fixed << std::setprecision(2) << t << "] "
                      << std::setprecision(5)
                      << "|rho_S,01|=" << cm.coh_S
                      << ", ||rho_SO^(01)||_F=" << cm.coh_SO_block
                      << ", I(S:O)=" << cm.I_SO
                      << ", <Z_S Z_O>=" << cm.corr_ZZ << "\n";

            for (int m = 0; m <= n_env; ++m) {
                std::vector<std::vector<int>> samples;
                if (m == 0) {
                    samples.push_back({});
                } else if (m == n_env) {
                    samples.push_back(env_qubits);
                } else if (m == 1) {
                    for (int q : env_qubits) samples.push_back({q});
                } else if (m == n_env - 1) {
                    for (int skip = 0; skip < n_env; ++skip) {
                        std::vector<int> sub;
                        sub.reserve(m);
                        for (int j = 0; j < n_env; ++j) {
                            if (j != skip) sub.push_back(env_qubits[j]);
                        }
                        samples.push_back(std::move(sub));
                    }
                } else {
                    const int n_rand = 24;
                    for (int s = 0; s < n_rand; ++s) {
                        std::vector<int> perm = env_qubits;
                        std::shuffle(perm.begin(), perm.end(), rng);
                        perm.resize(m);
                        std::sort(perm.begin(), perm.end());
                        samples.push_back(std::move(perm));
                    }
                }

                std::vector<double> vals_SF, vals_OF, vals_SOF;
                vals_SF.reserve(samples.size());
                vals_OF.reserve(samples.size());
                vals_SOF.reserve(samples.size());

                for (const auto& F : samples) {
                    const double S_F = subset_entropy(psi, N, F);

                    std::vector<int> SF = F;
                    SF.push_back(qS);
                    const double S_SF = subset_entropy(psi, N, SF);

                    std::vector<int> OF = F;
                    OF.push_back(qO);
                    const double S_OF = subset_entropy(psi, N, OF);

                    std::vector<int> SOF = F;
                    SOF.push_back(qS);
                    SOF.push_back(qO);
                    const double S_SOF = subset_entropy(psi, N, SOF);

                    vals_SF.push_back(std::max(0.0, cm.S_S + S_F - S_SF));
                    vals_OF.push_back(std::max(0.0, cm.S_O + S_F - S_OF));
                    vals_SOF.push_back(std::max(0.0, cm.S_SO + S_F - S_SOF));
                }

                auto stats = [](const std::vector<double>& v) {
                    double mean = 0.0;
                    for (double x : v) mean += x;
                    mean /= static_cast<double>(v.size());
                    double var = 0.0;
                    for (double x : v) var += (x - mean) * (x - mean);
                    var /= static_cast<double>(v.size());
                    return std::pair<double, double>{mean, std::sqrt(var)};
                };

                const auto [mSF, sSF] = stats(vals_SF);
                const auto [mOF, sOF] = stats(vals_OF);
                const auto [mSOF, sSOF] = stats(vals_SOF);

                plat_csv << t << "," << m << "," << (static_cast<double>(m) / n_env) << ","
                         << mSF << "," << sSF << ","
                         << mOF << "," << sOF << ","
                         << mSOF << "," << sSOF << ","
                         << cm.S_S << "," << cm.S_O << "\n";
            }
        }

        if (step < n_steps) {
            const SparseHamiltonian& H_active = (step < meas_steps) ? H_meas_and_OE : H_OE;
            psi = krylov_evolve_step(H_active, psi, dt, krylov_dim);
        }
    }

    const auto t_wall_end = std::chrono::steady_clock::now();
    const double elapsed_s = std::chrono::duration<double>(t_wall_end - t_wall_start).count();

    std::cout << "\n=== Verification Summary ===\n";
    std::cout << std::scientific << std::setprecision(3)
              << "Max norm drift | ||psi|| - 1 | : " << max_norm_drift << "\n"
              << "Max S-pointer pop drift        : " << max_pop_drift << "\n"
              << "Max subset_entropy cross-err   : " << max_entropy_check_err << "\n"
              << std::fixed << std::setprecision(3)
              << "Total runtime                  : " << elapsed_s << " s\n";

    if (max_norm_drift >= 1e-10) {
        std::cerr << "ERROR: norm drift exceeded 1e-10!\n";
        return 1;
    }
    if (max_entropy_check_err >= 1e-12) {
        std::cerr << "ERROR: subset_entropy cross-check failed!\n";
        return 1;
    }
    return 0;
}
