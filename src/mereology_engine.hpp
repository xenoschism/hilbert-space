#pragma once

#include "pauli_transform.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

extern "C" {
void zheevd_(const char* jobz, const char* uplo, const int* n,
             std::complex<double>* a, const int* lda, double* w,
             std::complex<double>* work, const int* lwork,
             double* rwork, const int* lrwork,
             int* iwork, const int* liwork, int* info);

void zgesv_(const int* n, const int* nrhs,
            std::complex<double>* a, const int* lda, int* ipiv,
            std::complex<double>* b, const int* ldb, int* info);

void zgemm_(const char* transa, const char* transb,
            const int* m, const int* n, const int* k,
            const std::complex<double>* alpha,
            const std::complex<double>* a, const int* lda,
            const std::complex<double>* b, const int* ldb,
            const std::complex<double>* beta,
            std::complex<double>* c, const int* ldc);
}

namespace hilbert {

// Row-major matrix multiplication C = A * B (D x D).
inline std::vector<cplx> mat_mul(const std::vector<cplx>& A,
                                 const std::vector<cplx>& B,
                                 std::size_t D) {
    // Since row-major A is A^T in column-major, (A*B)^T = B^T * A^T.
    // Calling zgemm_("N", "N", D, D, D, 1, B, D, A, D, 0, C, D) directly computes row-major A*B!
    std::vector<cplx> C(D * D, cplx(0.0, 0.0));
    const int n = static_cast<int>(D);
    const cplx alpha(1.0, 0.0), beta(0.0, 0.0);
    zgemm_("N", "N", &n, &n, &n, &alpha, B.data(), &n, A.data(), &n, &beta, C.data(), &n);
    return C;
}

// Compute U * diag(lambda) * U^dagger (row-major).
inline std::vector<cplx> conjugate_diag(const std::vector<cplx>& U,
                                        const std::vector<double>& lambda,
                                        std::size_t D) {
    // Form B_{k, j} = lambda_k * conj(U_{j, k}), so (U * diag(lambda) * U^dagger)_{i, j} = sum_k U_{i,k} B_{k,j}.
    std::vector<cplx> B(D * D);
    for (std::size_t k = 0; k < D; ++k) {
        const double lam = lambda[k];
        for (std::size_t j = 0; j < D; ++j) {
            B[k * D + j] = lam * std::conj(U[j * D + k]);
        }
    }
    return mat_mul(U, B, D);
}

// Compute A * B^dagger (row-major).
inline std::vector<cplx> mat_mul_adjoint(const std::vector<cplx>& A,
                                         const std::vector<cplx>& B,
                                         std::size_t D) {
    // In column-major, row-major A is A^T and row-major B is B^T.
    // Desired row-major C = A * B^dagger <=> C^T = (B^dagger)^T * A^T = B^* * A^T.
    // Wait: zgemm_("C", "N", ...) takes conjugate transpose of first arg: (B^T)^dagger = B^*.
    // So zgemm_("C", "N", D, D, D, 1, B, D, A, D, 0, C, D) computes C^T = B^* * A^T => C = A * B^dagger!
    std::vector<cplx> C(D * D, cplx(0.0, 0.0));
    const int n = static_cast<int>(D);
    const cplx alpha(1.0, 0.0), beta(0.0, 0.0);
    zgemm_("C", "N", &n, &n, &n, &alpha, B.data(), &n, A.data(), &n, &beta, C.data(), &n);
    return C;
}

// Compute commutator [A, B] = A*B - B*A (row-major).
inline std::vector<cplx> commutator(const std::vector<cplx>& A,
                                    const std::vector<cplx>& B,
                                    std::size_t D) {
    auto AB = mat_mul(A, B, D);
    auto BA = mat_mul(B, A, D);
    for (std::size_t i = 0; i < D * D; ++i) {
        AB[i] -= BA[i];
    }
    return AB;
}

inline double frobenius_norm(const std::vector<cplx>& A) {
    double s = 0.0;
    for (const auto& z : A) {
        s += std::norm(z);
    }
    return std::sqrt(s);
}

inline std::vector<cplx> identity_matrix(std::size_t D) {
    std::vector<cplx> I(D * D, cplx(0.0, 0.0));
    for (std::size_t i = 0; i < D; ++i) I[i * D + i] = cplx(1.0, 0.0);
    return I;
}

inline double unitarity_error(const std::vector<cplx>& U, std::size_t D) {
    auto P = mat_mul_adjoint(U, U, D);
    for (std::size_t i = 0; i < D; ++i) P[i * D + i] -= cplx(1.0, 0.0);
    return frobenius_norm(P);
}

// Polar / QR re-orthogonalization via modified Gram-Schmidt on rows to fix any drift.
inline void reunitarize_rows(std::vector<cplx>& U, std::size_t D) {
    for (std::size_t i = 0; i < D; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            cplx dot(0.0, 0.0);
            for (std::size_t k = 0; k < D; ++k) {
                dot += std::conj(U[j * D + k]) * U[i * D + k];
            }
            for (std::size_t k = 0; k < D; ++k) {
                U[i * D + k] -= dot * U[j * D + k];
            }
        }
        double nrm2 = 0.0;
        for (std::size_t k = 0; k < D; ++k) nrm2 += std::norm(U[i * D + k]);
        double inv = 1.0 / std::sqrt(nrm2);
        for (std::size_t k = 0; k < D; ++k) U[i * D + k] *= inv;
    }
}

// Hermitian eigendecomposition using LAPACK zheevd_.
// Input H is row-major (D x D). Returns eigenvalues ascending and eigenvectors V (row-major, columns are eigenvectors)
// such that H = V * diag(evals) * V^dagger.
struct EigenResult {
    std::vector<double> eigenvalues;
    std::vector<cplx> eigenvectors; // V[row * D + col], col-th column is eigenvector col
};

inline EigenResult diagonalize_hermitian(const std::vector<cplx>& H, std::size_t D) {
    const int n = static_cast<int>(D);
    // Convert row-major H to column-major A_col.
    std::vector<cplx> A_col(D * D);
    for (std::size_t r = 0; r < D; ++r) {
        for (std::size_t c = 0; c < D; ++c) {
            A_col[c * D + r] = H[r * D + c];
        }
    }

    std::vector<double> w(D, 0.0);
    int lwork = -1, lrwork = -1, liwork = -1, info = 0;
    cplx work_q;
    double rwork_q;
    int iwork_q;

    zheevd_("V", "U", &n, A_col.data(), &n, w.data(),
            &work_q, &lwork, &rwork_q, &lrwork, &iwork_q, &liwork, &info);
    if (info != 0) throw std::runtime_error("zheevd_ workspace query failed");

    lwork = static_cast<int>(work_q.real()) + 1;
    lrwork = static_cast<int>(rwork_q) + 1;
    liwork = iwork_q + 1;

    std::vector<cplx> work(lwork);
    std::vector<double> rwork(lrwork);
    std::vector<int> iwork(liwork);

    zheevd_("V", "U", &n, A_col.data(), &n, w.data(),
            work.data(), &lwork, rwork.data(), &lrwork, iwork.data(), &liwork, &info);
    if (info != 0) throw std::runtime_error("zheevd_ failed with info != 0");

    // Convert column-major eigenvectors back to row-major V.
    std::vector<cplx> V(D * D);
    for (std::size_t r = 0; r < D; ++r) {
        for (std::size_t c = 0; c < D; ++c) {
            V[r * D + c] = A_col[c * D + r];
        }
    }
    return EigenResult{std::move(w), std::move(V)};
}

// Compute Cayley retraction step: U_new = (I - (alpha/2) X)^{-1} (I + (alpha/2) X) U
// where X is skew-Hermitian (row-major).
inline std::vector<cplx> cayley_retract(const std::vector<cplx>& X,
                                        double alpha,
                                        const std::vector<cplx>& U,
                                        std::size_t D) {
    const int n = static_cast<int>(D);
    // Build A = I - 0.5*alpha*X (in column-major for zgesv_) and B_row = (I + 0.5*alpha*X) * U.
    std::vector<cplx> P(D * D);
    const double h = 0.5 * alpha;
    for (std::size_t i = 0; i < D * D; ++i) {
        P[i] = h * X[i];
    }
    for (std::size_t i = 0; i < D; ++i) {
        P[i * D + i] += cplx(1.0, 0.0);
    }
    auto B_row = mat_mul(P, U, D);

    // Column-major A_col and B_col
    std::vector<cplx> A_col(D * D);
    std::vector<cplx> B_col(D * D);
    for (std::size_t r = 0; r < D; ++r) {
        for (std::size_t c = 0; c < D; ++c) {
            const cplx delta = (r == c) ? cplx(1.0, 0.0) : cplx(0.0, 0.0);
            A_col[c * D + r] = delta - h * X[r * D + c];
            B_col[c * D + r] = B_row[r * D + c];
        }
    }

    std::vector<int> ipiv(D);
    int info = 0;
    zgesv_(&n, &n, A_col.data(), &n, ipiv.data(), B_col.data(), &n, &info);
    if (info != 0) {
        throw std::runtime_error("zgesv_ failed in cayley_retract");
    }

    std::vector<cplx> U_new(D * D);
    for (std::size_t r = 0; r < D; ++r) {
        for (std::size_t c = 0; c < D; ++c) {
            U_new[r * D + c] = B_col[c * D + r];
        }
    }
    return U_new;
}

// Generate a Haar-random unitary matrix U in U(D) via QR of complex Ginibre matrix (Mezzadri 2007).
template <typename RNG>
inline std::vector<cplx> random_haar_unitary(std::size_t D, RNG& rng) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<cplx> U(D * D);
    for (std::size_t i = 0; i < D * D; ++i) {
        U[i] = cplx(gauss(rng), gauss(rng));
    }
    // Modified Gram-Schmidt on rows with phase normalization to ensure exact Haar measure.
    for (std::size_t i = 0; i < D; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            cplx dot(0.0, 0.0);
            for (std::size_t k = 0; k < D; ++k) {
                dot += std::conj(U[j * D + k]) * U[i * D + k];
            }
            for (std::size_t k = 0; k < D; ++k) {
                U[i * D + k] -= dot * U[j * D + k];
            }
        }
        double nrm2 = 0.0;
        for (std::size_t k = 0; k < D; ++k) nrm2 += std::norm(U[i * D + k]);
        double inv = 1.0 / std::sqrt(nrm2);
        // Phase factor from diagonal entry U[i, i] if nonzero, or standard Mezaddri normalization
        cplx diag = U[i * D + i];
        double diag_abs = std::abs(diag);
        cplx phase = (diag_abs > 1e-15) ? (diag / diag_abs) : cplx(1.0, 0.0);
        // Divide by phase so diagonal R_{ii} > 0
        cplx scale = inv / phase;
        for (std::size_t k = 0; k < D; ++k) U[i * D + k] *= scale;
    }
    return U;
}

// Normalize spectrum so that (1/D) sum E_i = 0 and (1/D) sum E_i^2 = 1.
inline std::vector<double> normalize_spectrum(const std::vector<double>& evals) {
    const double D = static_cast<double>(evals.size());
    double mean = 0.0;
    for (double e : evals) mean += e;
    mean /= D;

    double var = 0.0;
    for (double e : evals) {
        double d = e - mean;
        var += d * d;
    }
    var /= D;
    const double s = std::sqrt(var);
    std::vector<double> out(evals.size());
    for (std::size_t i = 0; i < evals.size(); ++i) {
        out[i] = (evals[i] - mean) / s;
    }
    return out;
}

// Spectral quantities from Theorem 2 (purely functions of eigenvalues).
struct SpectralObstructionInfo {
    double l2 = 0.0;
    double l4 = 0.0;
    double kurtosis = 0.0;        // kappa_4 = ||H||_4^4 / ||H||_2^4
    double delta1_lower = 0.0;    // Theorem 2 sharp 1-local obstruction lower bound
    double G_lower = 0.0;         // Theorem 2 exact floor on G*(H) from kappa_4
    double delta2_lower = 0.0;    // Theorem 2 k=2 obstruction lower bound (sup over p > 2)
    double best_p_k2 = 0.0;
};

inline double normalized_schatten_p(const std::vector<double>& evals, double p) {
    const double D = static_cast<double>(evals.size());
    double sum = 0.0;
    for (double e : evals) {
        sum += std::pow(std::abs(e), p);
    }
    return std::pow(sum / D, 1.0 / p);
}

inline SpectralObstructionInfo compute_spectral_obstruction(const std::vector<double>& evals,
                                                            int n_qubits) {
    const std::size_t D = evals.size();
    const double D_d = static_cast<double>(D);
    SpectralObstructionInfo info;
    info.l2 = normalized_schatten_p(evals, 2.0);
    info.l4 = normalized_schatten_p(evals, 4.0);
    const double ratio = info.l4 / info.l2;
    info.kurtosis = std::pow(ratio, 4.0);

    // Theorem 2(2): sharp 1-local ceiling 3 - 2/N
    const double c1 = 3.0 - 2.0 / static_cast<double>(n_qubits);
    if (info.kurtosis > c1) {
        const double num = std::pow(info.kurtosis, 0.25) - std::pow(c1, 0.25);
        const double den = std::pow(D_d, 0.25);
        const double root = num / den;
        info.delta1_lower = root * root;
        info.G_lower = (16.0 / 9.0) * info.delta1_lower;
    }

    // Theorem 2(3): k = 2 obstruction optimized over p > 2 on a fine grid (including p near 2+).
    double best_d2 = 0.0;
    double best_p = 2.0;
    for (int ip = 1; ip <= 450; ++ip) {
        const double p = (ip <= 50) ? (2.0 + 0.002 * ip) : (2.1 + 0.05 * (ip - 50));
        const double lp = normalized_schatten_p(evals, p);
        const double excess = (lp / info.l2) - (p - 1.0); // (p-1)^{k/2} = p - 1 for k=2
        if (excess > 0.0) {
            const double den = std::pow(D_d, 0.5 - 1.0 / p);
            const double bound = (excess / den) * (excess / den);
            if (bound > best_d2) {
                best_d2 = bound;
                best_p = p;
            }
        }
    }
    info.delta2_lower = best_d2;
    info.best_p_k2 = best_p;
    return info;
}

struct OptimizationConfig {
    int max_iters = 400;
    double grad_tol = 1e-8;
    double rel_tol = 1e-11;
    double init_step = 0.5;
};

struct OptimizationResult {
    std::vector<cplx> U;
    std::vector<cplx> H;
    double final_objective = 0.0;
    double initial_objective = 0.0;
    double grad_norm = 0.0;
    int iters = 0;
    PauliMetrics metrics;
};

// Minimize F_omega(U) = sum_mu omega(w(mu)) |c_mu(U)|^2 over U in U(D)
// using Barzilai-Borwein Riemannian gradient descent with Armijo backtracking and Cayley retraction.
template <typename WeightFn>
inline OptimizationResult optimize_tps(const std::vector<double>& lambda,
                                       int n_qubits,
                                       const std::vector<cplx>& U_init,
                                       const WeightFn& omega,
                                       const OptimizationConfig& cfg = OptimizationConfig()) {
    const std::size_t D = std::size_t(1) << n_qubits;
    std::vector<cplx> U = U_init;
    std::vector<cplx> H = conjugate_diag(U, lambda, D);
    std::vector<cplx> phi_H;

    double f_cur = apply_phi_omega(H, n_qubits, omega, phi_H);
    const double f_init = f_cur;

    // Descent direction X = +(2/D) [H, phi_H] = -grad_lie
    auto compute_descent_dir = [&](const std::vector<cplx>& H_mat,
                                   const std::vector<cplx>& phi_mat) {
        auto X = commutator(H_mat, phi_mat, D);
        const double scale = 2.0 / static_cast<double>(D);
        for (auto& z : X) z *= scale;
        return X;
    };

    std::vector<cplx> X = compute_descent_dir(H, phi_H);
    double gnorm = frobenius_norm(X);
    double alpha = cfg.init_step;

    int iter = 0;

    for (iter = 0; iter < cfg.max_iters; ++iter) {
        if (gnorm < cfg.grad_tol) break;

        // Directional derivative of F along X: dF/ds = -||X||_F^2 * (D/2)?
        // Wait: dF/ds = (2/D) Tr(X [H, phi_H]) = Tr(X^2) = -||X||_F^2 (since X = (2/D)[H, phi_H]).
        // Exact check: ||X||_F^2 = -Tr(X^2). So dF/ds = -gnorm^2!
        const double slope = -gnorm * gnorm;

        // Non-monotone / Armijo backtracking line search
        double step = alpha;
        std::vector<cplx> U_next, H_next, phi_next;
        double f_next = f_cur;
        bool accepted = false;

        for (int ls = 0; ls < 25; ++ls) {
            U_next = cayley_retract(X, step, U, D);
            H_next = conjugate_diag(U_next, lambda, D);
            f_next = apply_phi_omega(H_next, n_qubits, omega, phi_next);
            if (f_next <= f_cur + 1e-4 * step * slope) {
                accepted = true;
                break;
            }
            step *= 0.5;
        }

        if (!accepted) {
            break;
        }

        auto X_next = compute_descent_dir(H_next, phi_next);
        double gnorm_next = frobenius_norm(X_next);

        // Barzilai-Borwein step size estimate using S = step * X, Y = X - X_next (since grad = -X)
        // Wait: grad_new - grad_old = (-X_next) - (-X) = X - X_next.
        // Tangent displacement ~ step * X.
        double s_dot_y = 0.0;
        double s_dot_s = step * step * gnorm * gnorm;
        double y_dot_y = 0.0;
        for (std::size_t i = 0; i < D * D; ++i) {
            const cplx y_i = X[i] - X_next[i];
            const cplx s_i = step * X[i];
            // Riemannian inner product <A, B> = Re Tr(A^dagger B)
            s_dot_y += (std::conj(s_i) * y_i).real();
            y_dot_y += std::norm(y_i);
        }

        if (s_dot_y > 1e-14) {
            double bb1 = s_dot_s / s_dot_y;
            double bb2 = (y_dot_y > 1e-20) ? (s_dot_y / y_dot_y) : bb1;
            // Alternate BB1 / BB2 for fast convergence
            alpha = (iter % 2 == 0) ? bb1 : bb2;
            alpha = std::clamp(alpha, 1e-4, 50.0);
        } else {
            alpha = std::clamp(step * 1.5, 1e-4, 20.0);
        }

        const double rel_change = std::abs(f_cur - f_next) / std::max(1.0, std::abs(f_cur));

        U = std::move(U_next);
        H = std::move(H_next);
        phi_H = std::move(phi_next);
        X = std::move(X_next);
        f_cur = f_next;
        gnorm = gnorm_next;

        if ((iter + 1) % 50 == 0) {
            if (unitarity_error(U, D) > 1e-10) {
                reunitarize_rows(U, D);
                H = conjugate_diag(U, lambda, D);
                f_cur = apply_phi_omega(H, n_qubits, omega, phi_H);
                X = compute_descent_dir(H, phi_H);
                gnorm = frobenius_norm(X);
            }
        }

        if (rel_change < cfg.rel_tol && gnorm < 1e-5) {
            ++iter;
            break;
        }
    }

    OptimizationResult res;
    res.U = std::move(U);
    res.H = std::move(H);
    res.initial_objective = f_init;
    res.final_objective = f_cur;
    res.grad_norm = gnorm;
    res.iters = iter;
    res.metrics = compute_pauli_metrics(res.H, n_qubits);
    return res;
}

} // namespace hilbert
