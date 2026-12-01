#include "emergent_geometry.hpp"
#include "mereology_engine.hpp"
#include "pauli_transform.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <string>
#include <vector>

using namespace hilbert;

static std::vector<cplx> build_1d_tfim(int N, double J_zz, double h_x, double h_z) {
    const std::size_t D = std::size_t(1) << N;
    std::vector<double> coeffs(D * D, 0.0);
    for (int i = 0; i < N - 1; ++i) {
        std::size_t b = (std::size_t(1) << i) | (std::size_t(1) << (i + 1));
        coeffs[0 * D + b] += J_zz;
    }
    for (int i = 0; i < N; ++i) {
        std::size_t bit = std::size_t(1) << i;
        coeffs[bit * D + 0] += h_x; // X_i
        coeffs[0 * D + bit] += h_z; // Z_i
    }
    double norm2 = 0.0;
    for (double c : coeffs) norm2 += c * c;
    double inv = 1.0 / std::sqrt(norm2);
    for (double& c : coeffs) c *= inv;
    return pauli_reconstruct(coeffs, N);
}

static std::vector<cplx> build_1d_heisenberg(int N, const std::vector<double>& h_z) {
    const std::size_t D = std::size_t(1) << N;
    std::vector<double> coeffs(D * D, 0.0);
    for (int i = 0; i < N - 1; ++i) {
        std::size_t pair = (std::size_t(1) << i) | (std::size_t(1) << (i + 1));
        coeffs[pair * D + 0] += 1.0;    // X_i X_{i+1}
        coeffs[pair * D + pair] += 1.0; // Y_i Y_{i+1}
        coeffs[0 * D + pair] += 1.0;    // Z_i Z_{i+1}
    }
    for (int i = 0; i < N; ++i) {
        std::size_t bit = std::size_t(1) << i;
        coeffs[0 * D + bit] += h_z[i];
    }
    double norm2 = 0.0;
    for (double c : coeffs) norm2 += c * c;
    double inv = 1.0 / std::sqrt(norm2);
    for (double& c : coeffs) c *= inv;
    return pauli_reconstruct(coeffs, N);
}

// Two-stage homotopy minimization for k=2 locality recovery:
// Stage 1: minimize smooth penalty omega_smooth(w) = max(0, w - 2)^2 (pushes high-weight terms down smoothly)
// Stage 2: polish with pure Delta_2(w) = I[w > 2]
static OptimizationResult recover_2local_tps(const std::vector<double>& lam,
                                             int N,
                                             int n_starts,
                                             std::mt19937_64& rng,
                                             const OptimizationConfig& cfg1,
                                             const OptimizationConfig& cfg2) {
    const std::size_t D = std::size_t(1) << N;
    OptimizationResult best;
    best.metrics.delta_2 = 1e9;

    auto smooth_w = [](int w) {
        if (w <= 2) return 0.0;
        double d = static_cast<double>(w - 2);
        return d * d;
    };
    auto hard_w = [](int w) { return (w > 2) ? 1.0 : 0.0; };

    for (int s = 0; s < n_starts; ++s) {
        auto U0 = random_haar_unitary(D, rng);
        auto r1 = optimize_tps(lam, N, U0, smooth_w, cfg1);
        auto r2 = optimize_tps(lam, N, r1.U, hard_w, cfg2);
        if (r2.metrics.delta_2 < best.metrics.delta_2) {
            best = std::move(r2);
        }
    }
    return best;
}

template <typename WeightFn>
static OptimizationResult multistart_optimize(const std::vector<double>& lam,
                                              int N,
                                              int n_starts,
                                              std::mt19937_64& rng,
                                              const WeightFn& omega,
                                              const OptimizationConfig& cfg) {
    const std::size_t D = std::size_t(1) << N;
    OptimizationResult best;
    best.final_objective = 1e18;
    for (int s = 0; s < n_starts; ++s) {
        auto U0 = random_haar_unitary(D, rng);
        auto res = optimize_tps(lam, N, U0, omega, cfg);
        if (res.final_objective < best.final_objective) {
            best = std::move(res);
        }
    }
    return best;
}

static std::vector<cplx> random_gue_normalized(std::size_t D, std::mt19937_64& rng) {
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
    cplx tr(0.0, 0.0);
    for (std::size_t i = 0; i < D; ++i) tr += A[i * D + i];
    tr /= static_cast<double>(D);
    for (std::size_t i = 0; i < D; ++i) A[i * D + i] -= tr;
    double n2 = 0.0;
    for (const auto& z : A) n2 += std::norm(z);
    double s = std::sqrt(static_cast<double>(D) / n2);
    for (auto& z : A) z *= s;
    return A;
}

// Find qubit permutation pi minimizing sum_{i<j} (J_rec[pi[i], pi[j]] - J_orig[i, j])^2
static std::vector<int> best_qubit_permutation(const std::vector<double>& J_orig,
                                               const std::vector<double>& J_rec,
                                               int N) {
    std::vector<int> perm(N);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<int> best_perm = perm;
    double best_err = 1e18;
    do {
        double err = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                double d = J_rec[perm[i] * N + perm[j]] - J_orig[i * N + j];
                err += d * d;
            }
        }
        if (err < best_err) {
            best_err = err;
            best_perm = perm;
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
    return best_perm;
}

int main() {
    auto t_start = std::chrono::steady_clock::now();
    std::mt19937_64 rng(424242ULL);

    std::ofstream summary("results/summary.txt");
    summary << std::fixed << std::setprecision(6);

    std::cout << "=== Hilbert-Space Fundamentalism Research Simulation ===\n";

    // =========================================================================
    // EXPERIMENT 1 & 4: Spontaneous Emergence of Locality & Geometry (N = 4)
    // =========================================================================
    std::cout << "\n[Experiment 1 & 4] Spontaneous Emergence of 1D Locality from Bare Spectrum (N=4, D=16)...\n";
    const int N4 = 4;
    const std::size_t D4 = 16;

    auto H_tfim_orig = build_1d_tfim(N4, -1.0, -0.7, -0.3);
    auto H_heis_orig = build_1d_heisenberg(N4, {0.4, -0.3, 0.25, -0.35});

    struct ModelCase {
        std::string name;
        std::vector<cplx> H_orig;
    };
    std::vector<ModelCase> models = {
        {"TFIM_1D_N4", H_tfim_orig},
        {"Heisenberg_1D_N4", H_heis_orig}
    };

    std::ofstream f_exp1("results/exp1_emergence.csv");
    f_exp1 << "model,method,init_delta2,final_delta2,init_delta1,final_delta1,init_G,final_G,iters,grad_norm\n";
    std::ofstream f_weights("results/exp1_weights.csv");
    f_weights << "model,stage,w0,w1,w2,w3,w4\n";
    std::ofstream f_exp4("results/exp4_emergent_geometry.csv");
    f_exp4 << "model,i,j,J_orig,J_rec_aligned,I_orig,I_rec_aligned,d_orig,d_rec_aligned\n";

    OptimizationConfig cfg_stage1{350, 1e-8, 1e-12, 0.5};
    OptimizationConfig cfg_stage2{350, 1e-8, 1e-12, 0.5};
    OptimizationConfig cfg_g{350, 1e-8, 1e-12, 0.5};

    summary << "=== EXPERIMENT 1: SPONTANEOUS EMERGENCE OF LOCALITY (N=4, D=16) ===\n";
    summary << "=== EXPERIMENT 4: EMERGENT GEOMETRY FROM BARE SPECTRUM (N=4, D=16) ===\n\n";

    for (const auto& mc : models) {
        auto eig = diagonalize_hermitian(mc.H_orig, D4);
        auto lam = normalize_spectrum(eig.eigenvalues);
        auto m_orig = compute_pauli_metrics(mc.H_orig, N4);

        // Typical scrambled TPS baseline
        auto U_rand = random_haar_unitary(D4, rng);
        auto H_rand = conjugate_diag(U_rand, lam, D4);
        auto m_rand = compute_pauli_metrics(H_rand, N4);

        // Method A: Homotopy 2-local recovery (smooth (w-2)_+^2 -> Delta_2 polish)
        auto res_d2 = recover_2local_tps(lam, N4, 8, rng, cfg_stage1, cfg_stage2);
        // Method B: Pure Carroll-Singh mereology minimization G(U)
        auto res_G = multistart_optimize(lam, N4, 8, rng,
                                         [](int w) { return mereology_weight(w); }, cfg_g);

        f_exp1 << mc.name << ",Homotopy_Delta2,"
               << m_rand.delta_2 << "," << res_d2.metrics.delta_2 << ","
               << m_rand.delta_1 << "," << res_d2.metrics.delta_1 << ","
               << m_rand.mereology_G << "," << res_d2.metrics.mereology_G << ","
               << res_d2.iters << "," << res_d2.grad_norm << "\n";

        f_exp1 << mc.name << ",CarrollSingh_G,"
               << m_rand.delta_2 << "," << res_G.metrics.delta_2 << ","
               << m_rand.delta_1 << "," << res_G.metrics.delta_1 << ","
               << m_rand.mereology_G << "," << res_G.metrics.mereology_G << ","
               << res_G.iters << "," << res_G.grad_norm << "\n";

        auto write_w = [&](const std::string& stage, const PauliMetrics& pm) {
            f_weights << mc.name << "," << stage;
            for (int w = 0; w <= N4; ++w) f_weights << "," << pm.weight_power[w];
            f_weights << "\n";
        };
        write_w("original", m_orig);
        write_w("scrambled", m_rand);
        write_w("recovered_Delta2", res_d2.metrics);
        write_w("recovered_G", res_G.metrics);

        // Experiment 4: Emergent geometry comparison (original vs recovered_Delta2)
        auto geom_orig = analyze_emergent_geometry(mc.H_orig, N4);
        auto geom_rec  = analyze_emergent_geometry(res_d2.H, N4);
        auto perm = best_qubit_permutation(geom_orig.two_body_couplings,
                                           geom_rec.two_body_couplings, N4);

        double j_l2_err = 0.0, d_l2_err = 0.0;
        int pairs = 0;
        for (int i = 0; i < N4; ++i) {
            for (int j = i + 1; j < N4; ++j) {
                const int pi = perm[i], pj = perm[j];
                double Jo = geom_orig.two_body_couplings[i * N4 + j];
                double Jr = geom_rec.two_body_couplings[pi * N4 + pj];
                double Io = geom_orig.mutual_info[i * N4 + j];
                double Ir = geom_rec.mutual_info[pi * N4 + pj];
                double d_o = geom_orig.emergent_distance[i * N4 + j];
                double d_r = geom_rec.emergent_distance[pi * N4 + pj];
                f_exp4 << mc.name << "," << i << "," << j << ","
                       << Jo << "," << Jr << ","
                       << Io << "," << Ir << ","
                       << d_o << "," << d_r << "\n";
                j_l2_err += (Jo - Jr) * (Jo - Jr);
                d_l2_err += (d_o - d_r) * (d_o - d_r);
                ++pairs;
            }
        }
        j_l2_err = std::sqrt(j_l2_err / pairs);
        d_l2_err = std::sqrt(d_l2_err / pairs);

        std::cout << "  " << mc.name
                  << ": scrambled Delta_2=" << m_rand.delta_2
                  << " -> recovered Delta_2=" << res_d2.metrics.delta_2
                  << " (via G: Delta_2=" << res_G.metrics.delta_2 << ", G=" << res_G.metrics.mereology_G << ")"
                  << " | J_ij RMSE=" << j_l2_err << ", d_ij RMSE=" << d_l2_err << "\n";

        summary << "Model: " << mc.name << "\n"
                << "  Scrambled : Delta_2 = " << m_rand.delta_2 << ", Delta_1 = " << m_rand.delta_1
                << ", G = " << m_rand.mereology_G << "\n"
                << "  Rec(D2)   : Delta_2 = " << res_d2.metrics.delta_2 << ", Delta_1 = " << res_d2.metrics.delta_1
                << ", G = " << res_d2.metrics.mereology_G << "\n"
                << "  Rec(G)    : Delta_2 = " << res_G.metrics.delta_2 << ", Delta_1 = " << res_G.metrics.delta_1
                << ", G = " << res_G.metrics.mereology_G << "\n"
                << "  Geometry  : Coupling J_ij RMSE = " << j_l2_err
                << ", Emergent distance d(i,j) RMSE = " << d_l2_err << "\n\n";
    }

    // =========================================================================
    // EXPERIMENT 2: Spectral Obstruction Floor Verification (N = 3, 4, 5, 6)
    // =========================================================================
    std::cout << "\n[Experiment 2] Spectral Obstruction Floor Verification (Projector & Spiked Spectra)...\n";
    std::ofstream f_exp2("results/exp2_obstruction_floors.csv");
    f_exp2 << "spectrum_type,N,D,kurtosis,k1_ceiling,G_floor,G_num,delta1_floor,delta1_num,delta2_floor,delta2_num\n";

    summary << "=== EXPERIMENT 2: SPECTRAL OBSTRUCTION FLOORS ===\n";

    struct SpecCase {
        std::string label;
        int N;
        std::vector<double> raw_evals;
        int n_starts;
        int max_iters;
    };
    std::vector<SpecCase> spec_cases;
    for (int N : {3, 4, 5}) {
        const std::size_t D = std::size_t(1) << N;
        std::vector<double> r1(D, -1.0);
        r1[0] = static_cast<double>(D - 1);
        spec_cases.push_back({"Rank1_Projector", N, r1, (N <= 4 ? 6 : 4), (N <= 4 ? 250 : 180)});

        std::vector<double> r2(D, -2.0);
        r2[0] = static_cast<double>(D - 2);
        r2[1] = static_cast<double>(D - 2);
        spec_cases.push_back({"Rank2_Projector", N, r2, (N <= 4 ? 6 : 4), (N <= 4 ? 250 : 180)});

        std::vector<double> pwr(D);
        for (std::size_t k = 0; k < D; ++k) {
            pwr[k] = std::pow(static_cast<double>(k + 1), -1.5);
        }
        spec_cases.push_back({"PowerLaw_1.5", N, pwr, (N <= 4 ? 6 : 4), (N <= 4 ? 250 : 180)});
    }
    // Also N=6 Rank-1 projector for k=2 obstruction verification
    {
        const int N = 6;
        const std::size_t D = 64;
        std::vector<double> r1(D, -1.0);
        r1[0] = static_cast<double>(D - 1);
        spec_cases.push_back({"Rank1_Projector", N, r1, 2, 100});
    }

    for (const auto& sc : spec_cases) {
        const std::size_t D = std::size_t(1) << sc.N;
        auto lam = normalize_spectrum(sc.raw_evals);
        auto ob = compute_spectral_obstruction(lam, sc.N);
        OptimizationConfig cfg{sc.max_iters, 1e-8, 1e-11, 0.5};

        auto resG = multistart_optimize(lam, sc.N, sc.n_starts, rng,
                                        [](int w) { return mereology_weight(w); }, cfg);
        auto resD1 = multistart_optimize(lam, sc.N, sc.n_starts, rng,
                                         [](int w) { return (w > 1) ? 1.0 : 0.0; }, cfg);
        auto resD2 = multistart_optimize(lam, sc.N, sc.n_starts, rng,
                                         [](int w) { return (w > 2) ? 1.0 : 0.0; }, cfg);

        const double k1_ceil = 3.0 - 2.0 / static_cast<double>(sc.N);
        f_exp2 << sc.label << "," << sc.N << "," << D << ","
               << ob.kurtosis << "," << k1_ceil << ","
               << ob.G_lower << "," << resG.metrics.mereology_G << ","
               << ob.delta1_lower << "," << resD1.metrics.delta_1 << ","
               << ob.delta2_lower << "," << resD2.metrics.delta_2 << "\n";

        std::cout << "  " << sc.label << " (N=" << sc.N << "): k4=" << ob.kurtosis
                  << ", G*=" << resG.metrics.mereology_G << " (>= " << ob.G_lower << ")"
                  << ", D1*=" << resD1.metrics.delta_1 << " (>= " << ob.delta1_lower << ")"
                  << ", D2*=" << resD2.metrics.delta_2 << " (>= " << ob.delta2_lower << ")\n";

        summary << sc.label << " (N=" << sc.N << ", D=" << D << "): "
                << "k4=" << ob.kurtosis << " (1-local ceil=" << k1_ceil << "), "
                << "G*=" << resG.metrics.mereology_G << " >= " << ob.G_lower << ", "
                << "D1*=" << resD1.metrics.delta_1 << " >= " << ob.delta1_lower << ", "
                << "D2*=" << resD2.metrics.delta_2 << " >= " << ob.delta2_lower << "\n";
    }

    // =========================================================================
    // EXPERIMENT 3: Spectrum-to-Locality Phase Diagram (N = 3 and N = 4)
    // =========================================================================
    std::cout << "\n[Experiment 3] Spectrum-to-Locality Phase Diagram (N=3, N=4)...\n";
    std::ofstream f_exp3("results/exp3_phase_diagram.csv");
    f_exp3 << "N,class,sample_id,kurtosis,G_init,G_opt,delta2_init,delta2_opt,G_floor\n";

    std::normal_distribution<double> gauss(0.0, 1.0);
    for (int N : {3, 4}) {
        const std::size_t D = std::size_t(1) << N;
        const int n_samples = (N == 3) ? 10 : 6;
        const int n_starts = (N == 3) ? 5 : 4;
        OptimizationConfig cfg_p{220, 1e-8, 1e-11, 0.5};

        for (int sid = 0; sid < n_samples; ++sid) {
            // 1) 1-local random
            {
                std::vector<double> c(D * D, 0.0);
                for (int i = 0; i < N; ++i) {
                    std::size_t b = std::size_t(1) << i;
                    c[b * D + 0] = gauss(rng);
                    c[b * D + b] = gauss(rng);
                    c[0 * D + b] = gauss(rng);
                }
                auto H = pauli_reconstruct(c, N);
                auto eig = diagonalize_hermitian(H, D);
                auto lam = normalize_spectrum(eig.eigenvalues);
                auto ob = compute_spectral_obstruction(lam, N);
                auto H_scr = conjugate_diag(random_haar_unitary(D, rng), lam, D);
                auto m_scr = compute_pauli_metrics(H_scr, N);
                auto rG = multistart_optimize(lam, N, n_starts, rng,
                                              [](int w) { return mereology_weight(w); }, cfg_p);
                auto rD2 = recover_2local_tps(lam, N, n_starts, rng, cfg_p, cfg_p);
                f_exp3 << N << ",1-local," << sid << "," << ob.kurtosis << ","
                       << m_scr.mereology_G << "," << rG.metrics.mereology_G << ","
                       << m_scr.delta_2 << "," << rD2.metrics.delta_2 << "," << ob.G_lower << "\n";
            }

            // 2) 2-local 1D chain random couplings
            {
                std::vector<double> c(D * D, 0.0);
                for (int i = 0; i < N - 1; ++i) {
                    std::size_t pair = (std::size_t(1) << i) | (std::size_t(1) << (i + 1));
                    c[0 * D + pair] = gauss(rng);
                    c[pair * D + 0] = 0.5 * gauss(rng);
                }
                for (int i = 0; i < N; ++i) {
                    std::size_t b = std::size_t(1) << i;
                    c[b * D + 0] = 0.6 * gauss(rng);
                    c[0 * D + b] = 0.6 * gauss(rng);
                }
                auto H = pauli_reconstruct(c, N);
                auto eig = diagonalize_hermitian(H, D);
                auto lam = normalize_spectrum(eig.eigenvalues);
                auto ob = compute_spectral_obstruction(lam, N);
                auto H_scr = conjugate_diag(random_haar_unitary(D, rng), lam, D);
                auto m_scr = compute_pauli_metrics(H_scr, N);
                auto rG = multistart_optimize(lam, N, n_starts, rng,
                                              [](int w) { return mereology_weight(w); }, cfg_p);
                auto rD2 = recover_2local_tps(lam, N, n_starts, rng, cfg_p, cfg_p);
                f_exp3 << N << ",2-local_1D," << sid << "," << ob.kurtosis << ","
                       << m_scr.mereology_G << "," << rG.metrics.mereology_G << ","
                       << m_scr.delta_2 << "," << rD2.metrics.delta_2 << "," << ob.G_lower << "\n";
            }

            // 3) GUE random spectrum
            {
                auto H = random_gue_normalized(D, rng);
                auto eig = diagonalize_hermitian(H, D);
                auto lam = normalize_spectrum(eig.eigenvalues);
                auto ob = compute_spectral_obstruction(lam, N);
                auto H_scr = conjugate_diag(random_haar_unitary(D, rng), lam, D);
                auto m_scr = compute_pauli_metrics(H_scr, N);
                auto rG = multistart_optimize(lam, N, n_starts, rng,
                                              [](int w) { return mereology_weight(w); }, cfg_p);
                auto rD2 = recover_2local_tps(lam, N, n_starts, rng, cfg_p, cfg_p);
                f_exp3 << N << ",GUE_chaotic," << sid << "," << ob.kurtosis << ","
                       << m_scr.mereology_G << "," << rG.metrics.mereology_G << ","
                       << m_scr.delta_2 << "," << rD2.metrics.delta_2 << "," << ob.G_lower << "\n";
            }

            // 4) Spiked gapped spectrum (1 dominant ground/top state + weak noise on rest)
            {
                std::vector<double> raw(D);
                raw[0] = 6.0 + 0.5 * std::abs(gauss(rng));
                for (std::size_t k = 1; k < D; ++k) raw[k] = 0.2 * gauss(rng);
                auto lam = normalize_spectrum(raw);
                auto ob = compute_spectral_obstruction(lam, N);
                auto H_scr = conjugate_diag(random_haar_unitary(D, rng), lam, D);
                auto m_scr = compute_pauli_metrics(H_scr, N);
                auto rG = multistart_optimize(lam, N, n_starts, rng,
                                              [](int w) { return mereology_weight(w); }, cfg_p);
                auto rD2 = recover_2local_tps(lam, N, n_starts, rng, cfg_p, cfg_p);
                f_exp3 << N << ",Spiked_gapped," << sid << "," << ob.kurtosis << ","
                       << m_scr.mereology_G << "," << rG.metrics.mereology_G << ","
                       << m_scr.delta_2 << "," << rD2.metrics.delta_2 << "," << ob.G_lower << "\n";
            }
        }
        std::cout << "  Completed N=" << N << " phase diagram ensemble (" << n_samples << " per class).\n";
    }

    // =========================================================================
    // EXPERIMENT 5: Exact Rank-r Projector Minima & Ahlswede-Katona Collapse
    // =========================================================================
    std::cout << "\n[Experiment 5] Exact Rank-r Projector Minima (Theorems 4 & 5)...\n";
    std::ofstream f_exp5("results/exp5_projector_exact.csv");
    f_exp5 << "N,r,min_hamming_sum,delta1_exact,delta1_num,abs_diff,G_min_exact,G_num\n";
    summary << "\n=== EXPERIMENT 5: EXACT RANK-r PROJECTOR MINIMA (THEOREMS 4 & 5) ===\n";

    auto compute_min_hamming_sum = [](int N, int r) {
        const int D = 1 << N;
        std::vector<int> sel(D, 0);
        std::fill(sel.begin(), sel.begin() + r, 1);
        std::sort(sel.begin(), sel.end(), std::greater<int>());
        int best = std::numeric_limits<int>::max();
        std::vector<int> pts;
        pts.reserve(r);
        do {
            pts.clear();
            for (int x = 0; x < D; ++x) {
                if (sel[x]) pts.push_back(x);
            }
            int s = 0;
            for (int i = 0; i < r; ++i) {
                for (int j = i + 1; j < r; ++j) {
                    s += 2 * std::popcount(static_cast<unsigned>(pts[i] ^ pts[j]));
                }
            }
            if (s < best) best = s;
        } while (std::prev_permutation(sel.begin(), sel.end()));
        return best;
    };

    OptimizationConfig cfg_e5{320, 1e-9, 1e-12, 0.5};
    for (int N : {3, 4}) {
        const int D = 1 << N;
        const int max_r = D / 2;
        for (int r = 1; r <= max_r; ++r) {
            const int hsum = compute_min_hamming_sum(N, r);
            const double d1_exact =
                1.0 - static_cast<double>(N * r * r - 2 * hsum) / static_cast<double>(r * (D - r));

            std::vector<double> raw(D, -static_cast<double>(r));
            for (int i = 0; i < r; ++i) raw[i] = static_cast<double>(D) - r;
            auto lam = normalize_spectrum(raw);

            auto resD1 = multistart_optimize(lam, N, 10, rng,
                                             [](int w) { return (w > 1) ? 1.0 : 0.0; }, cfg_e5);
            auto resG  = multistart_optimize(lam, N, 10, rng,
                                             [](int w) { return mereology_weight(w); }, cfg_e5);

            const double diff = std::abs(resD1.metrics.delta_1 - d1_exact);
            double g_min_exact = -1.0;
            if (r == 1) {
                g_min_exact = (4.0 / (3.0 * static_cast<double>(D - 1))) *
                              static_cast<double>(N) *
                              (static_cast<double>(D / 2) - std::pow(4.0 / 3.0, N - 1));
            }

            f_exp5 << N << "," << r << "," << hsum << ","
                   << d1_exact << "," << resD1.metrics.delta_1 << "," << diff << ","
                   << (r == 1 ? std::to_string(g_min_exact) : "NA") << ","
                   << resG.metrics.mereology_G << "\n";

            std::cout << "  N=" << N << " r=" << r
                      << ": hsum=" << hsum
                      << ", D1_exact=" << d1_exact
                      << ", D1_num=" << resD1.metrics.delta_1
                      << ", diff=" << diff;
            if (r == 1) {
                std::cout << " | G_min_exact=" << g_min_exact << ", G_num=" << resG.metrics.mereology_G;
            }
            std::cout << "\n";

            summary << "N=" << N << ", r=" << r
                    << ": min_hamming_sum=" << hsum
                    << ", Delta1_exact=" << d1_exact
                    << ", Delta1_num=" << resD1.metrics.delta_1
                    << " (diff=" << diff << ")";
            if (r == 1) {
                summary << ", G_min_exact=" << g_min_exact << ", G_num=" << resG.metrics.mereology_G;
            }
            summary << "\n";
        }
    }

    auto t_end = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t_end - t_start).count();
    summary << "\nTotal simulation runtime: " << elapsed << " s\n";
    std::cout << "\nSimulation completed in " << elapsed << " s. Results written to results/\n";
    return 0;
}
