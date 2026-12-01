#include "spacetime_ether.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

namespace {

using hilbert::cplx;

constexpr double kPi = 3.14159265358979323846;

// Partial trace of a pure state |psi> on n_qubits keeping only qubits in keep_qubits (ordered LSB->MSB).
std::vector<cplx> partial_trace_pure(const std::vector<cplx>& psi,
                                     int n_qubits,
                                     const std::vector<int>& keep_qubits) {
    const int k = static_cast<int>(keep_qubits.size());
    const std::size_t d_keep = std::size_t(1) << k;

    std::uint32_t keep_mask = 0;
    for (int q : keep_qubits) keep_mask |= (std::uint32_t(1) << q);

    std::vector<int> trace_qubits;
    for (int q = 0; q < n_qubits; ++q) {
        if (!((keep_mask >> q) & 1u)) trace_qubits.push_back(q);
    }
    const int r = static_cast<int>(trace_qubits.size());
    const std::size_t d_trace = std::size_t(1) << r;

    std::vector<std::size_t> keep_basis(d_keep, 0);
    for (std::size_t idx = 0; idx < d_keep; ++idx) {
        std::size_t b = 0;
        for (int j = 0; j < k; ++j) {
            if ((idx >> j) & 1u) b |= (std::size_t(1) << keep_qubits[j]);
        }
        keep_basis[idx] = b;
    }

    std::vector<std::size_t> trace_basis(d_trace, 0);
    for (std::size_t idx = 0; idx < d_trace; ++idx) {
        std::size_t b = 0;
        for (int j = 0; j < r; ++j) {
            if ((idx >> j) & 1u) b |= (std::size_t(1) << trace_qubits[j]);
        }
        trace_basis[idx] = b;
    }

    std::vector<cplx> rho(d_keep * d_keep, cplx(0.0, 0.0));
    for (std::size_t tr = 0; tr < d_trace; ++tr) {
        const std::size_t tb = trace_basis[tr];
        for (std::size_t a = 0; a < d_keep; ++a) {
            const cplx pa = psi[keep_basis[a] | tb];
            for (std::size_t b = 0; b < d_keep; ++b) {
                rho[a * d_keep + b] += pa * std::conj(psi[keep_basis[b] | tb]);
            }
        }
    }
    return rho;
}

double subsystem_entropy(const std::vector<cplx>& psi,
                         int n_qubits,
                         const std::vector<int>& keep_qubits) {
    const std::size_t d_keep = std::size_t(1) << keep_qubits.size();
    auto rho = partial_trace_pure(psi, n_qubits, keep_qubits);
    return hilbert::von_neumann_entropy(rho, d_keep);
}

// Build dense matrix of a SparseHamiltonian.
std::vector<cplx> build_dense_hamiltonian(const hilbert::SparseHamiltonian& H) {
    const std::size_t D = H.dim;
    std::vector<cplx> mat(D * D, cplx(0.0, 0.0));
    for (const auto& t : H.terms) {
        const std::uint32_t a = t.x_mask;
        const std::uint32_t b = t.z_mask;
        const double c = t.coeff;
        const unsigned k = static_cast<unsigned>(std::popcount(a & b));
        const cplx pref = c * hilbert::pow_i(k);
        for (std::size_t y = 0; y < D; ++y) {
            const double sgn = (std::popcount(b & static_cast<std::uint32_t>(y)) & 1) ? -1.0 : 1.0;
            mat[(y ^ a) * D + y] += pref * sgn;
        }
    }
    return mat;
}

// Discrete Salecker-Wigner-Peres (SWP) clock on d_C = 2^{n_C} states.
// Frequencies: m in [-d_C/2 + 1, ..., d_C/2], omega_m = 2*pi*m / (d_C * dt).
// Eigenstates: |omega_m> = (1/sqrt(d_C)) sum_k exp(i * omega_m * t_k) |t_k>.
struct SWPClock {
    int n_c = 0;
    std::size_t d_c = 0;
    double dt = 0.0;
    double period = 0.0;
    double d_omega = 0.0;
    std::vector<int> m_values;
    std::vector<double> omegas;
    // basis_U[k * d_c + idx] = <t_k | omega_{idx}>
    std::vector<cplx> basis_U;
    // Dense H_C in |t_k> basis (d_c x d_c)
    std::vector<cplx> H_C;

    SWPClock(int n_clock_qubits, double step_dt)
        : n_c(n_clock_qubits),
          d_c(std::size_t(1) << n_clock_qubits),
          dt(step_dt),
          period(static_cast<double>(std::size_t(1) << n_clock_qubits) * step_dt),
          d_omega(2.0 * kPi / period) {
        const int half = static_cast<int>(d_c / 2);
        m_values.resize(d_c);
        omegas.resize(d_c);
        basis_U.resize(d_c * d_c);
        const double inv_sqrt = 1.0 / std::sqrt(static_cast<double>(d_c));

        for (std::size_t idx = 0; idx < d_c; ++idx) {
            const int m = -half + 1 + static_cast<int>(idx);
            m_values[idx] = m;
            omegas[idx] = static_cast<double>(m) * d_omega;
            for (std::size_t k = 0; k < d_c; ++k) {
                const double phase = omegas[idx] * (static_cast<double>(k) * dt);
                basis_U[k * d_c + idx] = inv_sqrt * std::exp(cplx(0.0, phase));
            }
        }
        H_C = hilbert::conjugate_diag(basis_U, omegas, d_c);
    }

    // Nearest clock frequency index in active band m in [-(d_c/2 - 1), +(d_c/2 - 1)],
    // avoiding the +/- Nyquist edge m = d_c/2 unless clamped.
    std::size_t nearest_active_freq_index(double target_omega, bool allow_nyquist = false) const {
        const int half = static_cast<int>(d_c / 2);
        const int m_min = -(half - 1);
        const int m_max = allow_nyquist ? half : +(half - 1);
        int m_round = static_cast<int>(std::llround(target_omega / d_omega));
        if (!allow_nyquist) {
            m_round = std::clamp(m_round, m_min, m_max);
        } else {
            // Wrap modulo d_c into [-(half-1), ..., +half] to model Nyquist aliasing when dt is too coarse.
            int rem = ((m_round + half - 1) % static_cast<int>(d_c));
            if (rem < 0) rem += static_cast<int>(d_c);
            m_round = rem - (half - 1);
        }
        return static_cast<std::size_t>(m_round - (-half + 1));
    }
};

struct SystemModel {
    int n_smb = 0;
    std::size_t d_smb = 0;
    hilbert::SparseHamiltonian H_sparse;
    std::vector<cplx> H_bare_mat;
    hilbert::EigenResult eig_bare;
    double mean_energy_shift = 0.0;
    std::vector<double> evals_bare_centered;
    std::vector<double> evals_comm;
    std::vector<std::size_t> matched_clock_idx;
    std::vector<cplx> H_comm_mat;
    double max_abs_bare = 0.0;
    double max_snap_err = 0.0;
    double rms_snap_err = 0.0;
};

// Build System (0,1) + Memory (2,3) + Bath (4..n_smb-1) interacting local Hamiltonian.
hilbert::SparseHamiltonian make_smb_hamiltonian(int n_smb) {
    hilbert::SparseHamiltonian H(n_smb);
    auto bit = [](int q) { return std::uint32_t(1) << q; };

    // System internal terms (qubits 0, 1)
    H.add_term(0, bit(0), 0.22);
    H.add_term(0, bit(1), 0.22);
    H.add_term(bit(0) | bit(1), 0, 0.10); // X_0 X_1

    // Memory internal splitting (qubits 2, 3) - small, no direct coupling to bath
    H.add_term(0, bit(2), 0.02);
    H.add_term(0, bit(3), 0.02);

    // Pointer-recording interaction H_SM = g_SM * ((I - Z_0)/2 X_2 + (I - Z_1)/2 X_3)
    // Tuned so pi/(2 * g_SM) ~ 4.0 (completes recording at t = T/2)
    const double g_sm = 0.38;
    H.add_term(bit(2), 0, 0.5 * g_sm);
    H.add_term(bit(2), bit(0), -0.5 * g_sm);
    H.add_term(bit(3), 0, 0.5 * g_sm);
    H.add_term(bit(3), bit(1), -0.5 * g_sm);

    // System-Bath decohering interaction (dominated by Z_S Z_B pointer coupling)
    const double g_sb = 0.55;
    H.add_term(0, bit(0) | bit(4), g_sb);
    H.add_term(0, bit(1) | bit(5), g_sb);
    if (n_smb >= 8) {
        H.add_term(0, bit(0) | bit(6), 0.35 * g_sb);
        H.add_term(0, bit(1) | bit(7), 0.35 * g_sb);
    }
    // Weak transverse coupling to make S+B genuinely non-integrable
    H.add_term(bit(0) | bit(4), 0, 0.08);
    H.add_term(bit(1) | bit(5), 0, 0.08);

    // Non-integrable mixed-field Ising Bath (qubits 4 .. n_smb-1)
    for (int b = 4; b < n_smb; ++b) {
        H.add_term(bit(b), 0, -0.50); // X_b
        H.add_term(0, bit(b), 0.22);  // Z_b
        if (b + 1 < n_smb) {
            H.add_term(0, bit(b) | bit(b + 1), -0.45); // Z_b Z_{b+1}
        }
    }
    return H;
}

SystemModel build_aligned_model(int n_smb, const SWPClock& clock, bool allow_nyquist_wrap = false) {
    auto H_sp = make_smb_hamiltonian(n_smb);
    auto H_mat = build_dense_hamiltonian(H_sp);
    const std::size_t d = H_sp.dim;
    auto eig = hilbert::diagonalize_hermitian(H_mat, d);

    double mean_e = 0.0;
    for (double e : eig.eigenvalues) mean_e += e;
    mean_e /= static_cast<double>(d);

    std::vector<double> e_cent(d);
    double max_abs = 0.0;
    for (std::size_t i = 0; i < d; ++i) {
        e_cent[i] = eig.eigenvalues[i] - mean_e;
        max_abs = std::max(max_abs, std::abs(e_cent[i]));
        H_mat[i * d + i] -= cplx(mean_e, 0.0);
    }

    std::vector<double> e_comm(d);
    std::vector<std::size_t> matched_idx(d);
    double max_err = 0.0;
    double sq_err = 0.0;
    for (std::size_t alpha = 0; alpha < d; ++alpha) {
        const std::size_t idx = clock.nearest_active_freq_index(-e_cent[alpha], allow_nyquist_wrap);
        matched_idx[alpha] = idx;
        e_comm[alpha] = -clock.omegas[idx];
        const double err = std::abs(e_comm[alpha] - e_cent[alpha]);
        max_err = std::max(max_err, err);
        sq_err += err * err;
    }

    auto H_comm = hilbert::conjugate_diag(eig.eigenvectors, e_comm, d);
    return SystemModel{
        n_smb, d, std::move(H_sp), std::move(H_mat), std::move(eig),
        mean_e, std::move(e_cent), std::move(e_comm), std::move(matched_idx),
        std::move(H_comm), max_abs, max_err, std::sqrt(sq_err / static_cast<double>(d))
    };
}

// Apply timeless Wheeler-DeWitt constraint C = H_C \otimes I_S + I_C \otimes H_S
// to full state Psi of dimension d_C * d_S (stored as Psi[k * d_S + s]).
std::vector<cplx> apply_constraint(const SWPClock& clock,
                                   const std::vector<cplx>& H_S_mat,
                                   std::size_t d_S,
                                   const std::vector<cplx>& Psi) {
    const std::size_t d_C = clock.d_c;
    std::vector<cplx> out(d_C * d_S, cplx(0.0, 0.0));

    for (std::size_t k = 0; k < d_C; ++k) {
        for (std::size_t kp = 0; kp < d_C; ++kp) {
            const cplx h = clock.H_C[k * d_C + kp];
            if (std::norm(h) == 0.0) continue;
            for (std::size_t s = 0; s < d_S; ++s) {
                out[k * d_S + s] += h * Psi[kp * d_S + s];
            }
        }
    }

    for (std::size_t k = 0; k < d_C; ++k) {
        for (std::size_t s = 0; s < d_S; ++s) {
            cplx acc(0.0, 0.0);
            for (std::size_t sp = 0; sp < d_S; ++sp) {
                acc += H_S_mat[s * d_S + sp] * Psi[k * d_S + sp];
            }
            out[k * d_S + s] += acc;
        }
    }
    return out;
}

// Exact unitary evolution exp(-i H t) |psi0> via eigendecomposition V * diag(evals) * V^dagger.
std::vector<cplx> evolve_spectral(const std::vector<cplx>& V,
                                  const std::vector<double>& evals,
                                  const std::vector<cplx>& psi0,
                                  double t) {
    const std::size_t d = evals.size();
    std::vector<cplx> coeffs(d, cplx(0.0, 0.0));
    for (std::size_t alpha = 0; alpha < d; ++alpha) {
        cplx dot(0.0, 0.0);
        for (std::size_t s = 0; s < d; ++s) {
            dot += std::conj(V[s * d + alpha]) * psi0[s];
        }
        coeffs[alpha] = dot * std::exp(cplx(0.0, -evals[alpha] * t));
    }
    std::vector<cplx> out(d, cplx(0.0, 0.0));
    for (std::size_t s = 0; s < d; ++s) {
        cplx acc(0.0, 0.0);
        for (std::size_t alpha = 0; alpha < d; ++alpha) {
            acc += V[s * d + alpha] * coeffs[alpha];
        }
        out[s] = acc;
    }
    return out;
}

// Construct the timeless Page-Wootters physical state |Psi> by projecting |t_0>_C \otimes |psi0>_SMB
// onto ker(C) = span{ |omega_m>_C \otimes |E_alpha>_SMB : omega_m + E_alpha = 0 }, normalized by sqrt(d_C).
std::vector<cplx> project_history_state(const SWPClock& clock,
                                        const SystemModel& model,
                                        const std::vector<cplx>& psi0) {
    const std::size_t d_C = clock.d_c;
    const std::size_t d_S = model.d_smb;
    const auto& V = model.eig_bare.eigenvectors;

    // Overlap b_alpha = <E_alpha | psi0>
    std::vector<cplx> b(d_S, cplx(0.0, 0.0));
    for (std::size_t alpha = 0; alpha < d_S; ++alpha) {
        cplx dot(0.0, 0.0);
        for (std::size_t s = 0; s < d_S; ++s) {
            dot += std::conj(V[s * d_S + alpha]) * psi0[s];
        }
        b[alpha] = dot;
    }

    // |Psi> = sqrt(d_C) * sum_alpha b_alpha <omega_{m(alpha)} | t_0>_C |omega_{m(alpha)}>_C \otimes |E_alpha>
    // Note <t_0 | omega_m> = 1/sqrt(d_C), so sqrt(d_C) * <omega_m | t_0> = 1.
    std::vector<cplx> Psi(d_C * d_S, cplx(0.0, 0.0));
    for (std::size_t k = 0; k < d_C; ++k) {
        for (std::size_t alpha = 0; alpha < d_S; ++alpha) {
            const cplx c_amp = clock.basis_U[k * d_C + model.matched_clock_idx[alpha]] * b[alpha];
            for (std::size_t s = 0; s < d_S; ++s) {
                Psi[k * d_S + s] += c_amp * V[s * d_S + alpha];
            }
        }
    }
    hilbert::normalize_vec(Psi);
    return Psi;
}

// Condition |psi(t_k)> \propto (<t_k|_C \otimes I_S) |Psi>.
std::pair<std::vector<cplx>, double> condition_at_tick(const std::vector<cplx>& Psi,
                                                       std::size_t d_S,
                                                       std::size_t tick) {
    std::vector<cplx> slice(d_S);
    for (std::size_t s = 0; s < d_S; ++s) {
        slice[s] = Psi[tick * d_S + s];
    }
    const double nrm = hilbert::vec_norm(slice);
    if (nrm > 1e-15) {
        const double inv = 1.0 / nrm;
        for (auto& z : slice) z *= inv;
    }
    return {std::move(slice), nrm};
}

// Compute reduced clock density matrix rho_C (d_C x d_C) by tracing out SMB from |Psi>.
double clock_entanglement_entropy(const std::vector<cplx>& Psi,
                                  std::size_t d_C,
                                  std::size_t d_S) {
    std::vector<cplx> rho_C(d_C * d_C, cplx(0.0, 0.0));
    for (std::size_t k1 = 0; k1 < d_C; ++k1) {
        for (std::size_t k2 = 0; k2 < d_C; ++k2) {
            cplx acc(0.0, 0.0);
            for (std::size_t s = 0; s < d_S; ++s) {
                acc += Psi[k1 * d_S + s] * std::conj(Psi[k2 * d_S + s]);
            }
            rho_C[k1 * d_C + k2] = acc;
        }
    }
    return hilbert::von_neumann_entropy(rho_C, d_C);
}

double expectation_dense(const std::vector<cplx>& H_mat,
                         const std::vector<cplx>& psi,
                         std::size_t d) {
    cplx acc(0.0, 0.0);
    for (std::size_t r = 0; r < d; ++r) {
        cplx row_dot(0.0, 0.0);
        for (std::size_t c = 0; c < d; ++c) {
            row_dot += H_mat[r * d + c] * psi[c];
        }
        acc += std::conj(psi[r]) * row_dot;
    }
    return acc.real();
}

// Build product initial state |++>_S \otimes |00>_M \otimes |0101>_B (low-entropy Past Hypothesis).
std::vector<cplx> make_low_entropy_initial(int n_smb) {
    const std::size_t d = std::size_t(1) << n_smb;
    std::vector<cplx> psi(d, cplx(0.0, 0.0));
    // Bath fixed in alternating state |0101...> starting at bit 4
    std::size_t bath_bits = 0;
    for (int b = 4; b < n_smb; ++b) {
        if ((b - 4) % 2 == 1) bath_bits |= (std::size_t(1) << b);
    }
    // System (bits 0, 1) in |++> = 0.5 * (|00> + |01> + |10> + |11>), Memory (bits 2,3) in |00>
    for (std::size_t s = 0; s < 4; ++s) {
        psi[bath_bits | s] = cplx(0.5, 0.0);
    }
    return psi;
}

// Build typical high-entropy Haar-random initial state on SMB (Equilibrium control).
std::vector<cplx> make_equilibrium_initial(int n_smb, std::uint64_t seed) {
    const std::size_t d = std::size_t(1) << n_smb;
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<cplx> psi(d);
    for (std::size_t i = 0; i < d; ++i) {
        psi[i] = cplx(gauss(rng), gauss(rng));
    }
    hilbert::normalize_vec(psi);
    return psi;
}

} // namespace

int main() {
    const auto t_start = std::chrono::steady_clock::now();
    fs::create_directories("results/plots");

    // 1. Primary N = 12 Qubit Page-Wootters Simulation:
    //    4 clock qubits (d_C = 16) + 8 SMB qubits (2 Sys + 2 Mem + 4 Bath, d_SMB = 256) => D = 4096.
    const int n_C = 4;
    const int n_SMB = 8;
    const double dt = 0.50; // T = 8.0, d_omega = pi/4 = 0.785398, active band [-5.498, +5.498]
    const SWPClock clock(n_C, dt);
    const SystemModel model = build_aligned_model(n_SMB, clock, false);

    const auto psi0_low = make_low_entropy_initial(n_SMB);
    const auto Psi_low = project_history_state(clock, model, psi0_low);

    // Independent verification of Wheeler-DeWitt constraint C|Psi> = 0
    const auto C_Psi = apply_constraint(clock, model.H_comm_mat, model.d_smb, Psi_low);
    const double constraint_res = hilbert::vec_norm(C_Psi);
    const auto C2_Psi = apply_constraint(clock, model.H_comm_mat, model.d_smb, C_Psi);
    const double folded_res = hilbert::vec_norm(C2_Psi);

    // Compare against unaligned bare constraint C_bare |Psi> and spectral mismatch floor
    const auto C_bare_Psi = apply_constraint(clock, model.H_bare_mat, model.d_smb, Psi_low);
    const double bare_mismatch_norm = hilbert::vec_norm(C_bare_Psi);
    double min_bare_gap = 1e18;
    for (double e : model.evals_bare_centered) {
        for (double w : clock.omegas) {
            min_bare_gap = std::min(min_bare_gap, std::abs(w + e));
        }
    }

    const double S_clock = clock_entanglement_entropy(Psi_low, clock.d_c, model.d_smb);

    // 2. Write results/page_wootters_evolution.csv
    std::ofstream evo_out("results/page_wootters_evolution.csv");
    evo_out << "regime,d_C,dt,tick,t,norm_cond,fidelity_comm,fidelity_bare,trace_dist_bare,S_clock,H_S_expectation\n";
    evo_out << std::setprecision(12);

    double max_fid_err_comm = 0.0;
    double max_norm_drift = 0.0;
    double min_fid_bare_half = 1.0;
    double fid_bare_at_4 = 0.0;

    for (std::size_t k = 0; k < clock.d_c; ++k) {
        const double t = static_cast<double>(k) * dt;
        auto [psi_cond, nrm] = condition_at_tick(Psi_low, model.d_smb, k);
        const auto psi_comm = evolve_spectral(model.eig_bare.eigenvectors, model.evals_comm, psi0_low, t);
        const auto psi_bare = evolve_spectral(model.eig_bare.eigenvectors, model.evals_bare_centered, psi0_low, t);

        const double fid_comm = std::abs(hilbert::inner_product(psi_cond, psi_comm));
        const double fid_bare = std::abs(hilbert::inner_product(psi_cond, psi_bare));
        const double td_bare = std::sqrt(std::max(0.0, 1.0 - fid_bare * fid_bare));
        const double e_exp = expectation_dense(model.H_comm_mat, psi_cond, model.d_smb);

        max_fid_err_comm = std::max(max_fid_err_comm, std::abs(1.0 - fid_comm));
        max_norm_drift = std::max(max_norm_drift, std::abs(nrm - 1.0 / std::sqrt(static_cast<double>(clock.d_c))));
        if (k <= clock.d_c / 2) {
            min_fid_bare_half = std::min(min_fid_bare_half, fid_bare);
        }
        if (k == 8) fid_bare_at_4 = fid_bare;

        evo_out << "main_dC16," << clock.d_c << "," << dt << "," << k << "," << t << ","
                << nrm << "," << fid_comm << "," << fid_bare << "," << td_bare << ","
                << S_clock << "," << e_exp << "\n";
    }

    // 2b. Clock-resolution convergence study (N_S = 6, N_C in {4, 5, 6} => N in {10, 11, 12}, fixed dt=0.50)
    //     plus coarse-tick Nyquist aliasing test (N_C=4, dt=1.60 => pi/dt = 1.963 < E_max).
    const int n_smb_conv = 6;
    const auto psi0_conv = make_low_entropy_initial(n_smb_conv);
    for (int nc_test : {4, 5, 6}) {
        const SWPClock clk_test(nc_test, dt);
        const SystemModel mod_test = build_aligned_model(n_smb_conv, clk_test, false);
        const auto Psi_test = project_history_state(clk_test, mod_test, psi0_conv);
        const double S_clk_test = clock_entanglement_entropy(Psi_test, clk_test.d_c, mod_test.d_smb);
        const std::string reg = "conv_dC" + std::to_string(clk_test.d_c);
        // Sample t in [0, 4.0] (k = 0..8)
        for (std::size_t k = 0; k <= 8; ++k) {
            const double t = static_cast<double>(k) * dt;
            auto [psi_cond, nrm] = condition_at_tick(Psi_test, mod_test.d_smb, k);
            const auto psi_comm = evolve_spectral(mod_test.eig_bare.eigenvectors, mod_test.evals_comm, psi0_conv, t);
            const auto psi_bare = evolve_spectral(mod_test.eig_bare.eigenvectors, mod_test.evals_bare_centered, psi0_conv, t);
            const double fid_comm = std::abs(hilbert::inner_product(psi_cond, psi_comm));
            const double fid_bare = std::abs(hilbert::inner_product(psi_cond, psi_bare));
            const double td_bare = std::sqrt(std::max(0.0, 1.0 - fid_bare * fid_bare));
            const double e_exp = expectation_dense(mod_test.H_comm_mat, psi_cond, mod_test.d_smb);
            evo_out << reg << "," << clk_test.d_c << "," << dt << "," << k << "," << t << ","
                    << nrm << "," << fid_comm << "," << fid_bare << "," << td_bare << ","
                    << S_clk_test << "," << e_exp << "\n";
        }
    }

    // Coarse-tick Nyquist aliasing test: dt = 1.60 => Nyquist bound = pi/1.60 = 1.9635 < max |E_bare|
    const double dt_alias = 1.60;
    const SWPClock clk_alias(4, dt_alias);
    const SystemModel mod_alias = build_aligned_model(n_smb_conv, clk_alias, true);
    const auto Psi_alias = project_history_state(clk_alias, mod_alias, psi0_conv);
    const double S_clk_alias = clock_entanglement_entropy(Psi_alias, clk_alias.d_c, mod_alias.d_smb);
    for (std::size_t k = 0; k < clk_alias.d_c; ++k) {
        const double t = static_cast<double>(k) * dt_alias;
        auto [psi_cond, nrm] = condition_at_tick(Psi_alias, mod_alias.d_smb, k);
        const auto psi_comm = evolve_spectral(mod_alias.eig_bare.eigenvectors, mod_alias.evals_comm, psi0_conv, t);
        const auto psi_bare = evolve_spectral(mod_alias.eig_bare.eigenvectors, mod_alias.evals_bare_centered, psi0_conv, t);
        const double fid_comm = std::abs(hilbert::inner_product(psi_cond, psi_comm));
        const double fid_bare = std::abs(hilbert::inner_product(psi_cond, psi_bare));
        const double td_bare = std::sqrt(std::max(0.0, 1.0 - fid_bare * fid_bare));
        const double e_exp = expectation_dense(mod_alias.H_comm_mat, psi_cond, mod_alias.d_smb);
        evo_out << "aliased_dC16," << clk_alias.d_c << "," << dt_alias << "," << k << "," << t << ","
                << nrm << "," << fid_comm << "," << fid_bare << "," << td_bare << ","
                << S_clk_alias << "," << e_exp << "\n";
    }
    evo_out.close();

    // 3. Arrow of Time & Unidirectional Memory Record Analysis (N = 12)
    const auto psi0_eq = make_equilibrium_initial(n_SMB, 20261201ULL);
    const auto Psi_eq = project_history_state(clock, model, psi0_eq);

    const std::vector<int> q_sys = {0, 1};
    const std::vector<int> q_mem = {2, 3};
    const std::vector<int> q_bath = {4, 5, 6, 7};
    const std::vector<int> q_sm = {0, 1, 2, 3};
    const std::vector<int> q_mb = {2, 3, 4, 5, 6, 7};
    const std::vector<int> q_sb = {0, 1, 4, 5, 6, 7};

    std::ofstream arr_out("results/page_wootters_arrow.csv");
    arr_out << "boundary,tick,t,S_sys,S_mem,S_bath,I_mem_sys,I_mem_bath,I_sys_bath,mem_z_corr,branch_label\n";
    arr_out << std::setprecision(10);

    auto record_arrow_series = [&](const std::string& label,
                                   bool is_bare_continuous,
                                   const std::vector<cplx>& Psi_full,
                                   const std::vector<cplx>& psi0_ref) {
        for (std::size_t k = 0; k < clock.d_c; ++k) {
            const double t = static_cast<double>(k) * dt;
            std::vector<cplx> psi_t;
            if (is_bare_continuous) {
                psi_t = evolve_spectral(model.eig_bare.eigenvectors, model.evals_bare_centered, psi0_ref, t);
            } else {
                psi_t = condition_at_tick(Psi_full, model.d_smb, k).first;
            }

            const double s_sys = subsystem_entropy(psi_t, n_SMB, q_sys);
            const double s_mem = subsystem_entropy(psi_t, n_SMB, q_mem);
            const double s_bath = subsystem_entropy(psi_t, n_SMB, q_bath);
            const double s_sm = subsystem_entropy(psi_t, n_SMB, q_sm);
            const double s_mb = subsystem_entropy(psi_t, n_SMB, q_mb);
            const double s_sb = subsystem_entropy(psi_t, n_SMB, q_sb);

            const double i_ms = std::max(0.0, s_mem + s_sys - s_sm);
            const double i_mb = std::max(0.0, s_mem + s_bath - s_mb);
            const double i_sb = std::max(0.0, s_sys + s_bath - s_sb);

            const double zz02 = hilbert::pauli_expectation(psi_t, 0, (1u << 0) | (1u << 2));
            const double zz13 = hilbert::pauli_expectation(psi_t, 0, (1u << 1) | (1u << 3));
            const double mem_z = 0.5 * (zz02 + zz13);

            const std::string branch = (k <= clock.d_c / 2) ? "forward" : "janus_return";
            arr_out << label << "," << k << "," << t << ","
                    << s_sys << "," << s_mem << "," << s_bath << ","
                    << i_ms << "," << i_mb << "," << i_sb << ","
                    << mem_z << "," << branch << "\n";
        }
    };

    record_arrow_series("low_entropy", false, Psi_low, psi0_low);
    record_arrow_series("equilibrium", false, Psi_eq, psi0_eq);
    record_arrow_series("low_entropy_bare", true, Psi_low, psi0_low);
    arr_out.close();

    const auto t_end = std::chrono::steady_clock::now();
    const double elapsed = std::chrono::duration<double>(t_end - t_start).count();

    std::cout << std::setprecision(10);
    std::cout << "=== PAGE-WOOTTERS EMERGENT TIME SIMULATION (N=12, D=4096) ===\n";
    std::cout << "Clock: n_C=" << n_C << " (d_C=" << clock.d_c << "), dt=" << dt
              << ", T=" << clock.period << ", d_omega=" << clock.d_omega << "\n";
    std::cout << "Bare H_SMB spectral radius (centered): max|E| = " << model.max_abs_bare
              << " (active Nyquist limit = " << (7.0 * clock.d_omega) << ")\n";
    std::cout << "Clock-snapping error: max|dE| = " << model.max_snap_err
              << ", rms(dE) = " << model.rms_snap_err << "\n";
    std::cout << "Wheeler-DeWitt constraint residual ||C|Psi>|| = " << std::scientific << constraint_res << "\n";
    std::cout << "Folded-spectrum residual ||C^2|Psi>|| = " << folded_res << "\n";
    std::cout << "Unaligned bare constraint ||C_bare|Psi>|| = " << std::fixed << bare_mismatch_norm
              << " (min spectral gap = " << min_bare_gap << ")\n";
    std::cout << "Clock-Rest entanglement S(rho_C) = " << S_clock << " nats (max ln(16)=" << std::log(16.0) << ")\n";
    std::cout << "Max conditioning norm drift = " << std::scientific << max_norm_drift << "\n";
    std::cout << "Max exact Schrodinger fidelity error |1 - F_comm| = " << max_fid_err_comm << "\n";
    std::cout << std::fixed << "Bare local fidelity at t=4.0 (tick 8): F_bare = " << fid_bare_at_4
              << " (min over forward branch = " << min_fid_bare_half << ")\n";
    std::cout << "Runtime: " << elapsed << " s\n";

    return 0;
}
