#pragma once

#include "mereology_engine.hpp"
#include "pauli_transform.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace hilbert {

struct EmergentGeometryResult {
    int n_qubits = 0;
    double ground_energy = 0.0;
    double spectral_gap = 0.0;
    std::vector<double> single_entropies;   // S(rho_i) in nats
    std::vector<double> mutual_info;        // I(i:j), N x N
    std::vector<double> emergent_distance;  // d(i,j) = -ln(I(i:j) / I_max), N x N
    std::vector<double> two_body_couplings; // J_{ij}, N x N
};

inline double von_neumann_entropy(const std::vector<cplx>& rho, std::size_t dim) {
    auto eig = diagonalize_hermitian(rho, dim);
    double S = 0.0;
    for (double lam : eig.eigenvalues) {
        if (lam > 1e-14) {
            S -= lam * std::log(lam);
        }
    }
    return S;
}

inline std::vector<cplx> reduced_density_1(const std::vector<cplx>& psi, int n_qubits, int q) {
    const std::size_t D = std::size_t(1) << n_qubits;
    std::vector<cplx> rho(4, cplx(0.0, 0.0));
    const std::size_t mask = std::size_t(1) << q;
    for (std::size_t rest = 0; rest < D; ++rest) {
        if (rest & mask) continue; // iterate over configurations with bit q == 0
        const std::size_t i0 = rest;
        const std::size_t i1 = rest | mask;
        rho[0] += psi[i0] * std::conj(psi[i0]);
        rho[1] += psi[i0] * std::conj(psi[i1]);
        rho[2] += psi[i1] * std::conj(psi[i0]);
        rho[3] += psi[i1] * std::conj(psi[i1]);
    }
    return rho;
}

inline std::vector<cplx> reduced_density_2(const std::vector<cplx>& psi, int n_qubits, int q1, int q2) {
    const std::size_t D = std::size_t(1) << n_qubits;
    std::vector<cplx> rho(16, cplx(0.0, 0.0));
    const std::size_t m1 = std::size_t(1) << q1;
    const std::size_t m2 = std::size_t(1) << q2;
    const std::size_t both = m1 | m2;
    for (std::size_t rest = 0; rest < D; ++rest) {
        if (rest & both) continue; // iterate over configurations with bits q1, q2 == 0
        const std::size_t idx[4] = {
            rest,
            rest | m2,
            rest | m1,
            rest | m1 | m2
        };
        for (int r = 0; r < 4; ++r) {
            for (int c = 0; c < 4; ++c) {
                rho[r * 4 + c] += psi[idx[r]] * std::conj(psi[idx[c]]);
            }
        }
    }
    return rho;
}

inline EmergentGeometryResult analyze_emergent_geometry(const std::vector<cplx>& H, int n_qubits) {
    const std::size_t D = std::size_t(1) << n_qubits;
    auto eig = diagonalize_hermitian(H, D);

    std::vector<cplx> psi0(D);
    for (std::size_t r = 0; r < D; ++r) {
        psi0[r] = eig.eigenvectors[r * D + 0];
    }

    EmergentGeometryResult res;
    res.n_qubits = n_qubits;
    res.ground_energy = eig.eigenvalues[0];
    res.spectral_gap = (D > 1) ? (eig.eigenvalues[1] - eig.eigenvalues[0]) : 0.0;
    res.single_entropies.resize(n_qubits, 0.0);
    res.mutual_info.assign(n_qubits * n_qubits, 0.0);
    res.emergent_distance.assign(n_qubits * n_qubits, 0.0);

    for (int i = 0; i < n_qubits; ++i) {
        auto rho_i = reduced_density_1(psi0, n_qubits, i);
        res.single_entropies[i] = von_neumann_entropy(rho_i, 2);
    }

    double I_max = 0.0;
    for (int i = 0; i < n_qubits; ++i) {
        for (int j = i + 1; j < n_qubits; ++j) {
            auto rho_ij = reduced_density_2(psi0, n_qubits, i, j);
            double S_ij = von_neumann_entropy(rho_ij, 4);
            double I_ij = std::max(0.0, res.single_entropies[i] + res.single_entropies[j] - S_ij);
            res.mutual_info[i * n_qubits + j] = I_ij;
            res.mutual_info[j * n_qubits + i] = I_ij;
            I_max = std::max(I_max, I_ij);
        }
    }

    const double floor_val = 1e-12;
    const double denom = std::max(I_max, floor_val);
    for (int i = 0; i < n_qubits; ++i) {
        for (int j = 0; j < n_qubits; ++j) {
            if (i == j) {
                res.emergent_distance[i * n_qubits + j] = 0.0;
            } else {
                double val = std::max(res.mutual_info[i * n_qubits + j], floor_val);
                res.emergent_distance[i * n_qubits + j] = -std::log(val / denom);
            }
        }
    }

    const auto coeffs = pauli_decompose(H, n_qubits);
    res.two_body_couplings = compute_two_body_couplings(coeffs, n_qubits);
    return res;
}

} // namespace hilbert
