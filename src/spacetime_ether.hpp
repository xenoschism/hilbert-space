#pragma once

#include "emergent_geometry.hpp"
#include "mereology_engine.hpp"
#include "pauli_transform.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

extern "C" {
void dsyevd_(const char* jobz, const char* uplo, const int* n,
             double* a, const int* lda, double* w,
             double* work, const int* lwork,
             int* iwork, const int* liwork, int* info);

void dgesvd_(const char* jobu, const char* jobvt,
             const int* m, const int* n,
             double* a, const int* lda, double* s,
             double* u, const int* ldu,
             double* vt, const int* ldvt,
             double* work, const int* lwork, int* info);
}

namespace hilbert {

struct PauliTerm {
    std::uint32_t x_mask = 0;
    std::uint32_t z_mask = 0;
    double coeff = 0.0;
};

struct SparseHamiltonian {
    int n_qubits = 0;
    std::size_t dim = 0;
    std::vector<PauliTerm> terms;

    explicit SparseHamiltonian(int n) : n_qubits(n), dim(std::size_t(1) << n) {}

    void add_term(std::uint32_t x_mask, std::uint32_t z_mask, double coeff) {
        if (coeff != 0.0) {
            terms.push_back(PauliTerm{x_mask, z_mask, coeff});
        }
    }

    // Matrix-free out = H * v in O(M * 2^N).
    // Convention: P_{a,b} = i^{popcount(a & b)} X^a Z^b.
    // Action on basis state |y>: P_{a,b} |y> = i^{popcount(a & b)} (-1)^{popcount(b & y)} |y ^ a>.
    void apply(const std::vector<cplx>& v, std::vector<cplx>& out) const {
        out.assign(dim, cplx(0.0, 0.0));
        for (const auto& t : terms) {
            const std::uint32_t a = t.x_mask;
            const std::uint32_t b = t.z_mask;
            const double c = t.coeff;
            if (a == 0 && b == 0) {
                for (std::size_t y = 0; y < dim; ++y) out[y] += c * v[y];
                continue;
            }
            const unsigned k = static_cast<unsigned>(std::popcount(a & b));
            const cplx pref = c * pow_i(k);
            if (pref.imag() == 0.0) {
                const double pr = pref.real();
                for (std::size_t y = 0; y < dim; ++y) {
                    const double sgn = (std::popcount(b & static_cast<std::uint32_t>(y)) & 1) ? -1.0 : 1.0;
                    out[y ^ a] += (pr * sgn) * v[y];
                }
            } else {
                for (std::size_t y = 0; y < dim; ++y) {
                    const double sgn = (std::popcount(b & static_cast<std::uint32_t>(y)) & 1) ? -1.0 : 1.0;
                    out[y ^ a] += (pref * sgn) * v[y];
                }
            }
        }
    }

    // Apply single Pauli operator |out> = P_{a,b} |v>.
    std::vector<cplx> apply_pauli(std::uint32_t a, std::uint32_t b, const std::vector<cplx>& v) const {
        std::vector<cplx> out(dim, cplx(0.0, 0.0));
        const unsigned k = static_cast<unsigned>(std::popcount(a & b));
        const cplx pref = pow_i(k);
        for (std::size_t y = 0; y < dim; ++y) {
            const double sgn = (std::popcount(b & static_cast<std::uint32_t>(y)) & 1) ? -1.0 : 1.0;
            out[y ^ a] = (pref * sgn) * v[y];
        }
        return out;
    }

    double expectation(const std::vector<cplx>& psi) const {
        std::vector<cplx> Hv;
        apply(psi, Hv);
        cplx dot(0.0, 0.0);
        for (std::size_t i = 0; i < dim; ++i) dot += std::conj(psi[i]) * Hv[i];
        return dot.real();
    }
};

inline double pauli_expectation(const std::vector<cplx>& psi,
                                std::uint32_t a,
                                std::uint32_t b) {
    const std::size_t D = psi.size();
    const unsigned k = static_cast<unsigned>(std::popcount(a & b));
    const cplx pref = pow_i(k);
    cplx sum(0.0, 0.0);
    for (std::size_t y = 0; y < D; ++y) {
        const double sgn = (std::popcount(b & static_cast<std::uint32_t>(y)) & 1) ? -1.0 : 1.0;
        sum += std::conj(psi[y ^ a]) * (pref * sgn) * psi[y];
    }
    return sum.real();
}

inline cplx inner_product(const std::vector<cplx>& u, const std::vector<cplx>& v) {
    cplx s(0.0, 0.0);
    for (std::size_t i = 0; i < u.size(); ++i) s += std::conj(u[i]) * v[i];
    return s;
}

inline double vec_norm(const std::vector<cplx>& v) {
    double s = 0.0;
    for (const auto& z : v) s += std::norm(z);
    return std::sqrt(s);
}

inline void normalize_vec(std::vector<cplx>& v) {
    const double inv = 1.0 / vec_norm(v);
    for (auto& z : v) z *= inv;
}

// Diagonalize real symmetric matrix A (row-major n x n). Returns ascending eigenvalues and eigenvectors V (row-major).
inline std::pair<std::vector<double>, std::vector<double>>
diagonalize_real_symmetric(const std::vector<double>& A, int n) {
    std::vector<double> a_col(n * n);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            a_col[c * n + r] = A[r * n + c];
        }
    }
    std::vector<double> w(n, 0.0);
    int lwork = -1, liwork = -1, info = 0;
    double wq = 0.0;
    int iwq = 0;
    dsyevd_("V", "U", &n, a_col.data(), &n, w.data(), &wq, &lwork, &iwq, &liwork, &info);
    if (info != 0) throw std::runtime_error("dsyevd_ query failed");
    lwork = static_cast<int>(wq) + 1;
    liwork = iwq + 1;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsyevd_("V", "U", &n, a_col.data(), &n, w.data(), work.data(), &lwork, iwork.data(), &liwork, &info);
    if (info != 0) throw std::runtime_error("dsyevd_ failed");

    std::vector<double> V(n * n);
    for (int r = 0; r < n; ++r) {
        for (int c = 0; c < n; ++c) {
            V[r * n + c] = a_col[c * n + r];
        }
    }
    return {std::move(w), std::move(V)};
}

struct LanczosGroundResult {
    double ground_energy = 0.0;
    double first_excited_energy = 0.0;
    double residual_norm = 0.0;
    int iters = 0;
    std::vector<cplx> ground_state;
};

// Re-orthogonalized Lanczos solver for the lowest eigenpair of SparseHamiltonian.
inline LanczosGroundResult lanczos_ground_state(const SparseHamiltonian& H,
                                                int max_iters = 100,
                                                double tol = 1e-10) {
    const std::size_t D = H.dim;
    const int m_max = std::min<int>(max_iters, static_cast<int>(D));

    // Deterministic symmetry-breaking seed so all sectors have nonzero overlap.
    std::vector<cplx> q0(D);
    for (std::size_t i = 0; i < D; ++i) {
        const double x = static_cast<double>(i + 1);
        q0[i] = cplx(1.0 + 0.13 * std::sin(0.37 * x) + 0.07 * std::cos(1.13 * x),
                     0.05 * std::sin(0.73 * x));
    }
    normalize_vec(q0);

    std::vector<std::vector<cplx>> Q;
    Q.reserve(m_max);
    Q.push_back(std::move(q0));

    std::vector<double> alpha;
    std::vector<double> beta;
    std::vector<cplx> w(D);

    double e0_prev = 1e18;
    LanczosGroundResult out;

    for (int j = 0; j < m_max; ++j) {
        H.apply(Q[j], w);
        const double aj = inner_product(Q[j], w).real();
        alpha.push_back(aj);

        // Two-pass classical Gram-Schmidt against all prior Krylov vectors for numerical stability
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i <= j; ++i) {
                const cplx ov = inner_product(Q[i], w);
                for (std::size_t k = 0; k < D; ++k) w[k] -= ov * Q[i][k];
            }
        }

        const double bj = vec_norm(w);
        const int m = j + 1;

        bool converged = false;
        if (m >= 8 && (m % 4 == 0 || bj < 1e-13 || m == m_max)) {
            std::vector<double> T(m * m, 0.0);
            for (int r = 0; r < m; ++r) {
                T[r * m + r] = alpha[r];
                if (r + 1 < m) {
                    T[r * m + (r + 1)] = beta[r];
                    T[(r + 1) * m + r] = beta[r];
                }
            }
            auto [evals, V] = diagonalize_real_symmetric(T, m);
            const double res = bj * std::abs(V[(m - 1) * m + 0]);
            if (res < tol || (std::abs(evals[0] - e0_prev) < 1e-13 && res < 1e-7) ||
                bj < 1e-13 || m == m_max) {
                std::vector<cplx> psi(D, cplx(0.0, 0.0));
                for (int i = 0; i < m; ++i) {
                    const double coeff = V[i * m + 0];
                    for (std::size_t k = 0; k < D; ++k) psi[k] += coeff * Q[i][k];
                }
                normalize_vec(psi);
                out.ground_energy = evals[0];
                out.first_excited_energy = (m > 1) ? evals[1] : evals[0];
                out.residual_norm = res;
                out.iters = m;
                out.ground_state = std::move(psi);
                converged = true;
                break;
            }
            e0_prev = evals[0];
        }

        if (converged || bj < 1e-14) break;
        beta.push_back(bj);
        const double inv_b = 1.0 / bj;
        for (auto& z : w) z *= inv_b;
        Q.push_back(w);
    }
    return out;
}

// Compute psi_out = exp(-i * H * dt) * psi via m-step Krylov subspace exponential.
inline std::vector<cplx> krylov_evolve_step(const SparseHamiltonian& H,
                                            const std::vector<cplx>& psi,
                                            double dt,
                                            int krylov_dim = 14) {
    const std::size_t D = H.dim;
    const double psi_nrm = vec_norm(psi);
    if (psi_nrm < 1e-15) return psi;

    const int m_max = std::min<int>(krylov_dim, static_cast<int>(D));
    std::vector<std::vector<cplx>> Q;
    Q.reserve(m_max);
    Q.push_back(psi);
    normalize_vec(Q[0]);

    std::vector<double> alpha;
    std::vector<double> beta;
    std::vector<cplx> w(D);

    int m_actual = 0;
    for (int j = 0; j < m_max; ++j) {
        H.apply(Q[j], w);
        alpha.push_back(inner_product(Q[j], w).real());
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i <= j; ++i) {
                const cplx ov = inner_product(Q[i], w);
                for (std::size_t k = 0; k < D; ++k) w[k] -= ov * Q[i][k];
            }
        }
        m_actual = j + 1;
        if (j + 1 == m_max) break;
        const double bj = vec_norm(w);
        if (bj < 1e-14) break;
        beta.push_back(bj);
        const double inv_b = 1.0 / bj;
        for (auto& z : w) z *= inv_b;
        Q.push_back(w);
    }

    std::vector<double> T(m_actual * m_actual, 0.0);
    for (int r = 0; r < m_actual; ++r) {
        T[r * m_actual + r] = alpha[r];
        if (r + 1 < m_actual) {
            T[r * m_actual + (r + 1)] = beta[r];
            T[(r + 1) * m_actual + r] = beta[r];
        }
    }
    auto [evals, V] = diagonalize_real_symmetric(T, m_actual);

    // u = V * diag(exp(-i * evals * dt)) * V^T * e_0
    std::vector<cplx> u(m_actual, cplx(0.0, 0.0));
    for (int k = 0; k < m_actual; ++k) {
        const cplx weight = std::exp(cplx(0.0, -evals[k] * dt)) * V[0 * m_actual + k];
        for (int i = 0; i < m_actual; ++i) {
            u[i] += V[i * m_actual + k] * weight;
        }
    }

    std::vector<cplx> psi_next(D, cplx(0.0, 0.0));
    for (int i = 0; i < m_actual; ++i) {
        const cplx ci = psi_nrm * u[i];
        for (std::size_t k = 0; k < D; ++k) {
            psi_next[k] += ci * Q[i][k];
        }
    }
    return psi_next;
}

struct StateGeometryInfo {
    int n_qubits = 0;
    std::vector<double> single_entropies;   // S_i in nats
    std::vector<double> mutual_info;        // I(i:j), N x N
    std::vector<double> emergent_distance;  // d(i,j) = -ln(I(i:j)/I_max), N x N
    double i_max = 0.0;
};

inline StateGeometryInfo compute_state_geometry(const std::vector<cplx>& psi, int N) {
    StateGeometryInfo info;
    info.n_qubits = N;
    info.single_entropies.resize(N, 0.0);
    info.mutual_info.assign(N * N, 0.0);
    info.emergent_distance.assign(N * N, 0.0);

    for (int i = 0; i < N; ++i) {
        auto rho_i = reduced_density_1(psi, N, i);
        info.single_entropies[i] = von_neumann_entropy(rho_i, 2);
    }

    double imax = 0.0;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            auto rho_ij = reduced_density_2(psi, N, i, j);
            const double s_ij = von_neumann_entropy(rho_ij, 4);
            const double i_ij = std::max(0.0, info.single_entropies[i] + info.single_entropies[j] - s_ij);
            info.mutual_info[i * N + j] = i_ij;
            info.mutual_info[j * N + i] = i_ij;
            imax = std::max(imax, i_ij);
        }
    }
    info.i_max = imax;
    const double floor_v = 1e-12;
    const double denom = std::max(imax, floor_v);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (i == j) continue;
            const double v = std::max(info.mutual_info[i * N + j], floor_v);
            info.emergent_distance[i * N + j] = -std::log(v / denom);
        }
    }
    return info;
}

struct MDSResult {
    std::vector<double> coords_3d; // N x 3 row-major
    std::vector<double> eigenvalues_desc;
    double var_1d = 0.0;
    double var_2d = 0.0;
    double var_3d = 0.0;
};

// Classical MDS embedding into 3D from N x N distance matrix, aligned via Procrustes to target_3d (if non-empty).
inline MDSResult classical_mds_3d(const std::vector<double>& dist,
                                  int N,
                                  const std::vector<double>& target_3d = {}) {
    std::vector<double> D2(N * N, 0.0);
    std::vector<double> row_mean(N, 0.0);
    double grand_mean = 0.0;
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            const double d2 = dist[i * N + j] * dist[i * N + j];
            D2[i * N + j] = d2;
            row_mean[i] += d2;
            grand_mean += d2;
        }
        row_mean[i] /= static_cast<double>(N);
    }
    grand_mean /= static_cast<double>(N * N);

    std::vector<double> B(N * N, 0.0);
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            B[i * N + j] = -0.5 * (D2[i * N + j] - row_mean[i] - row_mean[j] + grand_mean);
        }
    }

    auto [evals_asc, V] = diagonalize_real_symmetric(B, N);
    MDSResult res;
    res.eigenvalues_desc.resize(N);
    double pos_sum = 0.0;
    for (int k = 0; k < N; ++k) {
        const double ev = evals_asc[N - 1 - k];
        res.eigenvalues_desc[k] = ev;
        if (ev > 0.0) pos_sum += ev;
    }
    if (pos_sum > 0.0) {
        res.var_1d = std::max(0.0, res.eigenvalues_desc[0]) / pos_sum;
        res.var_2d = (std::max(0.0, res.eigenvalues_desc[0]) +
                      std::max(0.0, res.eigenvalues_desc[1])) / pos_sum;
        res.var_3d = (std::max(0.0, res.eigenvalues_desc[0]) +
                      std::max(0.0, res.eigenvalues_desc[1]) +
                      std::max(0.0, res.eigenvalues_desc[2])) / pos_sum;
    }

    res.coords_3d.assign(N * 3, 0.0);
    for (int d = 0; d < 3; ++d) {
        const int col = N - 1 - d;
        const double scale = std::sqrt(std::max(0.0, evals_asc[col]));
        for (int i = 0; i < N; ++i) {
            res.coords_3d[i * 3 + d] = scale * V[i * N + col];
        }
    }

    // Orthogonal Procrustes alignment + isotropic scaling onto target_3d (for visualization)
    if (static_cast<int>(target_3d.size()) == N * 3) {
        double mean_t[3] = {0.0, 0.0, 0.0};
        double mean_m[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 3; ++d) {
                mean_t[d] += target_3d[i * 3 + d] / N;
                mean_m[d] += res.coords_3d[i * 3 + d] / N;
            }
        }
        std::vector<double> T(N * 3), M(N * 3);
        double norm_m2 = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int d = 0; d < 3; ++d) {
                T[i * 3 + d] = target_3d[i * 3 + d] - mean_t[d];
                M[i * 3 + d] = res.coords_3d[i * 3 + d] - mean_m[d];
                norm_m2 += M[i * 3 + d] * M[i * 3 + d];
            }
        }
        // C = M^T * T (3x3 column-major for dgesvd_)
        double C_col[9] = {0};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                double s = 0.0;
                for (int i = 0; i < N; ++i) s += M[i * 3 + r] * T[i * 3 + c];
                C_col[c * 3 + r] = s;
            }
        }
        int three = 3, lwork = 64, info = 0;
        double S[3], U[9], VT[9], work[64];
        dgesvd_("A", "A", &three, &three, C_col, &three, S, U, &three, VT, &three, work, &lwork, &info);
        if (info == 0 && norm_m2 > 1e-14) {
            // R_col = U * VT  => maps M * R_row where R_row = U * VT?
            // Wait: SVD(M^T T) = U S V^T -> optimal orthogonal Q minimizing ||M Q - T||_F is Q = U V^T!
            // In row-major: Q_{a, b} = sum_k U_{a, k} VT_{k, b}.
            // In LAPACK column-major: U_{a,k} = U[k*3 + a], VT_{k,b} = VT[b*3 + k].
            double Q[3][3] = {{0}};
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    for (int k = 0; k < 3; ++k) {
                        Q[a][b] += U[k * 3 + a] * VT[b * 3 + k];
                    }
                }
            }
            const double scale = (S[0] + S[1] + S[2]) / norm_m2;
            for (int i = 0; i < N; ++i) {
                for (int b = 0; b < 3; ++b) {
                    double coord = mean_t[b];
                    for (int a = 0; a < 3; ++a) {
                        coord += scale * M[i * 3 + a] * Q[a][b];
                    }
                    res.coords_3d[i * 3 + b] = coord;
                }
            }
        }
    }
    return res;
}

struct RicciResult {
    std::vector<double> edge_curvature; // N x N (0 if not an active edge)
    std::vector<double> node_curvature; // N
    std::vector<int> active_edges;      // N x N (1 if active, 0 otherwise)
};

// Augmented Forman-Ricci curvature on the emergent mutual-information graph.
// If fixed_edges is empty, active edges have I(i:j) >= rel_thresh * I_max.
// If ref_imax > 0, edge weights are normalized by ref_imax instead of geom.i_max (smooth fixed-unit metric).
inline RicciResult compute_forman_ricci(const StateGeometryInfo& geom,
                                        double rel_thresh = 0.70,
                                        const std::vector<int>& fixed_edges = {},
                                        double ref_imax = -1.0) {
    const int N = geom.n_qubits;
    RicciResult res;
    res.edge_curvature.assign(N * N, 0.0);
    res.node_curvature.assign(N, 0.0);
    res.active_edges.assign(N * N, 0);

    const double imax = (ref_imax > 0.0) ? ref_imax : std::max(geom.i_max, 1e-12);
    std::vector<double> w_edge(N * N, 0.0);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            const double rel = std::max(geom.mutual_info[i * N + j], 1e-9) / imax;
            const bool active = fixed_edges.empty()
                                    ? (geom.mutual_info[i * N + j] / std::max(geom.i_max, 1e-12) >= rel_thresh)
                                    : (fixed_edges[i * N + j] != 0);
            if (active) {
                res.active_edges[i * N + j] = 1;
                res.active_edges[j * N + i] = 1;
                w_edge[i * N + j] = rel;
                w_edge[j * N + i] = rel;
            }
        }
    }

    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            if (!res.active_edges[i * N + j]) continue;
            const double we = w_edge[i * N + j];
            const double wi = 1.0 + geom.single_entropies[i];
            const double wj = 1.0 + geom.single_entropies[j];
            double sum_i = 0.0;
            for (int u = 0; u < N; ++u) {
                if (u != j && res.active_edges[i * N + u]) {
                    sum_i += wi / std::sqrt(we * w_edge[i * N + u]);
                }
            }
            double sum_j = 0.0;
            for (int v = 0; v < N; ++v) {
                if (v != i && res.active_edges[j * N + v]) {
                    sum_j += wj / std::sqrt(we * w_edge[j * N + v]);
                }
            }
            const double kf = we * ((wi / we) + (wj / we) - sum_i - sum_j);
            res.edge_curvature[i * N + j] = kf;
            res.edge_curvature[j * N + i] = kf;
            res.node_curvature[i] += kf;
            res.node_curvature[j] += kf;
        }
    }
    return res;
}

} // namespace hilbert
