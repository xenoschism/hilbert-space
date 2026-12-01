#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace hilbert {

using cplx = std::complex<double>;

// Fast Walsh-Hadamard Transform in-place over a vector of length D = 2^N.
// Computes out[b] = sum_y (-1)^{popcount(b & y)} in[y].
inline void fwht_inplace(std::vector<cplx>& data) {
    const std::size_t D = data.size();
    for (std::size_t len = 1; len < D; len <<= 1) {
        for (std::size_t i = 0; i < D; i += (len << 1)) {
            for (std::size_t j = 0; j < len; ++j) {
                const cplx u = data[i + j];
                const cplx v = data[i + j + len];
                data[i + j]       = u + v;
                data[i + j + len] = u - v;
            }
        }
    }
}

// Lookup table for i^k mod 4 and (-i)^k mod 4.
inline cplx pow_i(unsigned k) {
    switch (k & 3u) {
        case 0: return cplx(1.0, 0.0);
        case 1: return cplx(0.0, 1.0);
        case 2: return cplx(-1.0, 0.0);
        case 3: return cplx(0.0, -1.0);
    }
    return cplx(1.0, 0.0);
}

inline cplx pow_minus_i(unsigned k) {
    switch (k & 3u) {
        case 0: return cplx(1.0, 0.0);
        case 1: return cplx(0.0, -1.0);
        case 2: return cplx(-1.0, 0.0);
        case 3: return cplx(0.0, 1.0);
    }
    return cplx(1.0, 0.0);
}

// Pauli basis convention:
// For a, b in {0, ..., D-1},
//   P_{a,b} = bigotimes_{j=0}^{N-1} i^{a_j b_j} X^{a_j} Z^{b_j} = i^{popcount(a & b)} X^a Z^b.
// Each P_{a,b} is Hermitian and satisfies (1/D) Tr(P_{a,b} P_{a',b'}) = delta_{a,a'} delta_{b,b'}.
// Matrix H is stored row-major: H[y * D + x].
struct PauliMetrics {
    int n_qubits = 0;
    std::size_t dim = 0;
    double l2_norm_sq = 0.0;        // (1/D) Tr(H^2) = sum_{a,b} |c_{a,b}|^2
    double traceless_norm_sq = 0.0; // sum_{(a,b)!=(0,0)} |c_{a,b}|^2
    double mereology_G = 0.0;       // Theorem 1: exact G(U)
    double mereology_G_bip = 0.0;   // Theorem 1: exact G_bip(U)
    double delta_1 = 0.0;           // sum_{w > 1} |c_{a,b}|^2 / traceless_norm_sq
    double delta_2 = 0.0;           // sum_{w > 2} |c_{a,b}|^2 / traceless_norm_sq
    std::vector<double> weight_power; // weight_power[w] = sum_{w(a,b)=w} |c_{a,b}|^2
};

// Decomposes Hermitian H (D x D, row-major) into real Pauli coefficients c[a * D + b].
// Complexity: O(N * 4^N).
inline std::vector<double> pauli_decompose(const std::vector<cplx>& H, int n_qubits) {
    const std::size_t D = std::size_t(1) << n_qubits;
    if (H.size() != D * D) {
        throw std::invalid_argument("pauli_decompose: matrix size mismatch");
    }
    std::vector<double> coeffs(D * D, 0.0);
    std::vector<cplx> buf(D);
    const double invD = 1.0 / static_cast<double>(D);

    for (std::size_t a = 0; a < D; ++a) {
        for (std::size_t y = 0; y < D; ++y) {
            buf[y] = H[y * D + (y ^ a)];
        }
        fwht_inplace(buf);
        for (std::size_t b = 0; b < D; ++b) {
            const unsigned k = static_cast<unsigned>(std::popcount(a & b));
            const cplx c = (pow_i(k) * invD) * buf[b];
            coeffs[a * D + b] = c.real();
        }
    }
    return coeffs;
}

// Reconstructs H = sum_{a,b} coeffs[a*D + b] P_{a,b} in O(N * 4^N).
inline std::vector<cplx> pauli_reconstruct(const std::vector<double>& coeffs, int n_qubits) {
    const std::size_t D = std::size_t(1) << n_qubits;
    if (coeffs.size() != D * D) {
        throw std::invalid_argument("pauli_reconstruct: coeffs size mismatch");
    }
    std::vector<cplx> H(D * D, cplx(0.0, 0.0));
    std::vector<cplx> buf(D);

    for (std::size_t a = 0; a < D; ++a) {
        for (std::size_t b = 0; b < D; ++b) {
            const unsigned k = static_cast<unsigned>(std::popcount(a & b));
            buf[b] = coeffs[a * D + b] * pow_minus_i(k);
        }
        fwht_inplace(buf);
        for (std::size_t y = 0; y < D; ++y) {
            H[y * D + (y ^ a)] = buf[y];
        }
    }
    return H;
}

// Applies the superoperator Phi_omega(H) = sum_{a,b} omega(w(a,b)) c_{a,b} P_{a,b}
// and simultaneously computes F_omega(H) = (1/D) Tr(H Phi_omega(H)) = sum_{a,b} omega(w) |c_{a,b}|^2.
// Template WeightFn must satisfy double operator()(int w) const.
template <typename WeightFn>
inline double apply_phi_omega(const std::vector<cplx>& H, int n_qubits,
                              const WeightFn& omega,
                              std::vector<cplx>& phi_H,
                              std::vector<double>* out_weight_power = nullptr) {
    const std::size_t D = std::size_t(1) << n_qubits;
    phi_H.assign(D * D, cplx(0.0, 0.0));
    if (out_weight_power) {
        out_weight_power->assign(n_qubits + 1, 0.0);
    }

    std::vector<double> w_table(n_qubits + 1, 0.0);
    for (int w = 0; w <= n_qubits; ++w) {
        w_table[w] = omega(w);
    }

    std::vector<cplx> buf(D);
    const double invD = 1.0 / static_cast<double>(D);
    double F_omega = 0.0;

    for (std::size_t a = 0; a < D; ++a) {
        for (std::size_t y = 0; y < D; ++y) {
            buf[y] = H[y * D + (y ^ a)];
        }
        fwht_inplace(buf);
        for (std::size_t b = 0; b < D; ++b) {
            const unsigned k = static_cast<unsigned>(std::popcount(a & b));
            const int w = std::popcount(a | b);
            const double c = (pow_i(k) * invD * buf[b]).real();
            const double c2 = c * c;
            const double om = w_table[w];
            F_omega += om * c2;
            if (out_weight_power) {
                (*out_weight_power)[w] += c2;
            }
            buf[b] = (om * c) * pow_minus_i(k);
        }
        fwht_inplace(buf);
        for (std::size_t y = 0; y < D; ++y) {
            phi_H[y * D + (y ^ a)] = buf[y];
        }
    }
    return F_omega;
}

// Theorem 1 weight functions.
inline double mereology_weight(int w) {
    if (w <= 1) return 0.0;
    return (4.0 / 3.0) * static_cast<double>(w) * (1.0 - std::pow(3.0, -(w - 1)));
}

inline double mereology_bip_weight(int w, int n_qubits) {
    if (w <= 1) return 0.0;
    const double D = static_cast<double>(std::size_t(1) << n_qubits);
    const double halfD = D * 0.5;
    return ((2.0 * D) / (3.0 * (halfD + 1.0))) * static_cast<double>(w);
}

inline PauliMetrics compute_pauli_metrics(const std::vector<cplx>& H, int n_qubits) {
    const auto coeffs = pauli_decompose(H, n_qubits);
    const std::size_t D = std::size_t(1) << n_qubits;

    PauliMetrics m;
    m.n_qubits = n_qubits;
    m.dim = D;
    m.weight_power.assign(n_qubits + 1, 0.0);

    for (std::size_t a = 0; a < D; ++a) {
        for (std::size_t b = 0; b < D; ++b) {
            const int w = std::popcount(a | b);
            const double c = coeffs[a * D + b];
            m.weight_power[w] += c * c;
        }
    }

    for (int w = 0; w <= n_qubits; ++w) {
        m.l2_norm_sq += m.weight_power[w];
        if (w >= 1) {
            m.traceless_norm_sq += m.weight_power[w];
        }
        m.mereology_G += mereology_weight(w) * m.weight_power[w];
        m.mereology_G_bip += mereology_bip_weight(w, n_qubits) * m.weight_power[w];
        if (w > 1) m.delta_1 += m.weight_power[w];
        if (w > 2) m.delta_2 += m.weight_power[w];
    }

    if (m.traceless_norm_sq > 0.0) {
        m.delta_1 /= m.traceless_norm_sq;
        m.delta_2 /= m.traceless_norm_sq;
    }
    return m;
}

// Compute 2-body interaction strength matrix J_{ij} = sqrt( sum_{supp(mu)={i,j}} |c_mu|^2 ).
inline std::vector<double> compute_two_body_couplings(const std::vector<double>& coeffs, int n_qubits) {
    const std::size_t D = std::size_t(1) << n_qubits;
    std::vector<double> J(n_qubits * n_qubits, 0.0);
    for (std::size_t a = 0; a < D; ++a) {
        for (std::size_t b = 0; b < D; ++b) {
            const std::size_t supp = a | b;
            if (std::popcount(supp) == 2) {
                const int i = std::countr_zero(supp);
                const int j = std::countr_zero(supp & (supp - 1));
                const double c = coeffs[a * D + b];
                J[i * n_qubits + j] += c * c;
                J[j * n_qubits + i] += c * c;
            }
        }
    }
    for (double& val : J) {
        val = std::sqrt(val);
    }
    return J;
}

// Build single Pauli operator matrix P_{a,b} explicitly (for unit tests and model construction).
inline std::vector<cplx> build_pauli_matrix(std::size_t a, std::size_t b, int n_qubits) {
    const std::size_t D = std::size_t(1) << n_qubits;
    std::vector<cplx> P(D * D, cplx(0.0, 0.0));
    const unsigned k = static_cast<unsigned>(std::popcount(a & b));
    const cplx pref = pow_minus_i(k);
    for (std::size_t y = 0; y < D; ++y) {
        const double sign = (std::popcount(b & y) & 1) ? -1.0 : 1.0;
        P[y * D + (y ^ a)] = pref * sign;
    }
    return P;
}

} // namespace hilbert
