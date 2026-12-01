#include "spacetime_ether.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <string>
#include <vector>

using namespace hilbert;

namespace {

struct RegimeConfig {
    std::string name;
    double J;
    double hx;
    double hz;
};

struct RegimeSummary {
    std::string name;
    double hx = 0.0;
    double E0 = 0.0;
    double gap = 0.0;
    double lanczos_res = 0.0;
    int topo_mismatches = 0;
    double I_max_vac = 0.0;
    double d_MI_vac = 0.0;
    double d_path_vac = 0.0;
    double dE_AB = 0.0;
    double max_norm_err = 0.0;
    double max_energy_err = 0.0;
    double v_LR_origin = 0.0;
    double v_LR_slope = 0.0;
    double v_ripple_origin = 0.0;
    double v_ripple_slope = 0.0;
    double v_ripple_well_slope = 0.0;
    double min_dR_mid = 0.0;
    double t_min_dR_mid = 0.0;
    double min_dd_MI = 0.0;
    double t_min_dd_MI = 0.0;
    double min_dd_path = 0.0;
    double t_min_dd_path = 0.0;
    double min_dD_com = 0.0;
    double t_min_dD_com = 0.0;
    double mean_dD_com_window = 0.0;
    double max_dE_mid_int = 0.0;
    double t_max_dE_mid_int = 0.0;
};

double dijkstra_nonneg(int N,
                       const std::vector<int>& active,
                       const std::vector<double>& dmat,
                       int src,
                       int dst) {
    std::vector<double> dist(N, 1e18);
    dist[src] = 0.0;
    using P = std::pair<double, int>;
    std::priority_queue<P, std::vector<P>, std::greater<P>> pq;
    pq.push({0.0, src});
    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();
        if (d > dist[u]) continue;
        if (u == dst) return d;
        for (int v = 0; v < N; ++v) {
            if (active[u * N + v]) {
                const double w = std::max(0.0, dmat[u * N + v]);
                const double nd = d + w;
                if (nd < dist[v]) {
                    dist[v] = nd;
                    pq.push({nd, v});
                }
            }
        }
    }
    return dist[dst];
}

// Shortest-path distance over all 5-hop Manhattan shortest paths from (0,0) to (3,2) on 3x4 grid,
// evaluated in fixed vacuum units d_uv = -ln(max(I_uv, 1e-12) / I_max_vac).
double min_shortest_lattice_path_length(int Nx,
                                        int Ny,
                                        const StateGeometryInfo& geom,
                                        double imax_ref) {
    const int N = Nx * Ny;
    auto idx = [Nx](int x, int y) { return y * Nx + x; };
    std::vector<double> dp(N, 1e18);
    dp[idx(0, 0)] = 0.0;
    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            const int u = idx(x, y);
            if (x > 0) {
                const int left = idx(x - 1, y);
                const double w = -std::log(std::max(geom.mutual_info[left * N + u], 1e-12) / imax_ref);
                dp[u] = std::min(dp[u], dp[left] + w);
            }
            if (y > 0) {
                const int down = idx(x, y - 1);
                const double w = -std::log(std::max(geom.mutual_info[down * N + u], 1e-12) / imax_ref);
                dp[u] = std::min(dp[u], dp[down] + w);
            }
        }
    }
    return dp[idx(Nx - 1, Ny - 1)];
}

double fit_velocity_origin(const std::vector<double>& t_arr, int r_min, int r_max) {
    double srt = 0.0, sr2 = 0.0;
    for (int r = r_min; r <= r_max; ++r) {
        if (t_arr[r] > 0.0) {
            srt += static_cast<double>(r) * t_arr[r];
            sr2 += static_cast<double>(r * r);
        }
    }
    return (srt > 1e-12) ? (sr2 / srt) : 0.0;
}

double fit_velocity_slope(const std::vector<double>& t_arr, int r_min, int r_max) {
    double mr = 0.0, mt = 0.0;
    int cnt = 0;
    for (int r = r_min; r <= r_max; ++r) {
        if (t_arr[r] >= 0.0) {
            mr += static_cast<double>(r);
            mt += t_arr[r];
            ++cnt;
        }
    }
    if (cnt < 2) return 0.0;
    mr /= cnt;
    mt /= cnt;
    double num = 0.0, den = 0.0;
    for (int r = r_min; r <= r_max; ++r) {
        if (t_arr[r] >= 0.0) {
            const double dr = static_cast<double>(r) - mr;
            const double dt = t_arr[r] - mt;
            num += dr * dt;
            den += dr * dr;
        }
    }
    return (num > 1e-12) ? (den / num) : 0.0;
}

} // namespace

int main() {
    auto t_start = std::chrono::steady_clock::now();

    const int Nx = 4;
    const int Ny = 3;
    const int N = Nx * Ny; // 12 qubits, D = 4096
    auto idx = [Nx](int x, int y) { return y * Nx + x; };
    auto manhattan = [Nx](int a, int b) {
        return std::abs((a % Nx) - (b % Nx)) + std::abs((a / Nx) - (b / Nx));
    };

    std::vector<int> is_lattice_edge(N * N, 0);
    std::vector<std::vector<int>> nbrs(N);
    for (int y = 0; y < Ny; ++y) {
        for (int x = 0; x < Nx; ++x) {
            const int u = idx(x, y);
            auto add_edge = [&](int v) {
                is_lattice_edge[u * N + v] = 1;
                is_lattice_edge[v * N + u] = 1;
                nbrs[u].push_back(v);
                nbrs[v].push_back(u);
            };
            if (x + 1 < Nx) add_edge(idx(x + 1, y));
            if (y + 1 < Ny) add_edge(idx(x, y + 1));
        }
    }

    const int xA = idx(0, 0);          // corner (0,0) = 0
    const int xB = idx(Nx - 1, Ny - 1); // opposite corner (3,2) = 11
    const int mid1 = idx(1, 1);         // interior midpoint = 5
    const int mid2 = idx(2, 1);         // interior midpoint = 6
    const double sep_len = std::sqrt(static_cast<double>((Nx - 1) * (Nx - 1) + (Ny - 1) * (Ny - 1)));
    const double n_x = static_cast<double>(Nx - 1) / sep_len;
    const double n_y = static_cast<double>(Ny - 1) / sep_len;

    const std::vector<RegimeConfig> regimes = {
        {"near_critical", 1.0, 2.1, 0.1},
        {"paramagnetic",  1.0, 3.8, 0.1},
    };

    std::ofstream f_waves("results/twobody_curvature_waves.csv");
    f_waves << std::fixed << std::setprecision(8);
    f_waves << "regime,t,site,x,y,r_from_A,r_from_B,"
            << "delta_E_AB,delta_S_AB,delta_R_AB,delta_X_AB,"
            << "delta_E_A,delta_S_A,delta_R_A,delta_X_A,"
            << "delta_E_int,delta_S_int,delta_R_int\n";

    std::ofstream f_sep("results/twobody_separation.csv");
    f_sep << std::fixed << std::setprecision(8);
    f_sep << "regime,t,norm_err_AB,energy_err_AB,delta_E_tot_AB,delta_S_tot_AB,delta_S_tot_int,"
          << "I_AB,delta_d_MI,delta_d_path_vac,delta_d_path_int,delta_d_geo_inst,"
          << "delta_R_ends,delta_R_mid_AB,delta_R_mid_int,"
          << "D_com_AB,D_com_lin,delta_D_com_int,"
          << "E_mid_AB,E_mid_lin,delta_E_mid_int\n";

    const double dt = 0.05;
    const int n_steps = 100; // t in [0.0, 5.0]
    const int krylov_dim = 14;

    std::cout << "=== Track 2: Two-Body Emergent Gravity & Curvature Waves (3x4 Lattice, N=12, D=4096) ===\n";

    for (const auto& reg : regimes) {
        SparseHamiltonian H(N);
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (is_lattice_edge[i * N + j]) {
                    H.add_term(0, (1u << i) | (1u << j), -reg.J);
                }
            }
            H.add_term(1u << i, 0, -reg.hx);
            H.add_term(0, 1u << i, -reg.hz);
        }

        auto gs = lanczos_ground_state(H, 120, 1e-11);
        auto geom0 = compute_state_geometry(gs.ground_state, N);
        auto ricci0 = compute_forman_ricci(geom0, 0.70);

        int mism = 0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (ricci0.active_edges[i * N + j] != is_lattice_edge[i * N + j]) {
                    ++mism;
                }
            }
        }

        auto site_energy = [&](const std::vector<cplx>& psi, int i) {
            double e = -reg.hx * pauli_expectation(psi, 1u << i, 0)
                       - reg.hz * pauli_expectation(psi, 0, 1u << i);
            for (int j : nbrs[i]) {
                e -= 0.5 * reg.J * pauli_expectation(psi, 0, (1u << i) | (1u << j));
            }
            return e;
        };

        std::vector<double> E0_site(N), X0_site(N);
        for (int i = 0; i < N; ++i) {
            E0_site[i] = site_energy(gs.ground_state, i);
            X0_site[i] = pauli_expectation(gs.ground_state, 1u << i, 0);
        }

        auto compute_dmat = [&](const StateGeometryInfo& g, double imax_ref) {
            std::vector<double> dm(N * N, 0.0);
            for (int i = 0; i < N; ++i) {
                for (int j = 0; j < N; ++j) {
                    if (i != j) {
                        dm[i * N + j] = -std::log(std::max(g.mutual_info[i * N + j], 1e-12) / imax_ref);
                    }
                }
            }
            return dm;
        };

        const double d_MI_vac = -std::log(std::max(geom0.mutual_info[xA * N + xB], 1e-12) / geom0.i_max);
        const double d_path_vac = min_shortest_lattice_path_length(Nx, Ny, geom0, geom0.i_max);
        const double d_geo_inst_vac = dijkstra_nonneg(N, ricci0.active_edges, compute_dmat(geom0, geom0.i_max), xA, xB);
        const double S_tot_vac = std::accumulate(geom0.single_entropies.begin(), geom0.single_entropies.end(), 0.0);

        // Localized spin-flip excitations Z_A, Z_B, and Z_A Z_B
        auto psi_A = H.apply_pauli(0, 1u << xA, gs.ground_state);
        auto psi_B = H.apply_pauli(0, 1u << xB, gs.ground_state);
        auto psi_AB = H.apply_pauli(0, (1u << xA) | (1u << xB), gs.ground_state);
        const double E_AB_init = H.expectation(psi_AB);

        RegimeSummary sum;
        sum.name = reg.name;
        sum.hx = reg.hx;
        sum.E0 = gs.ground_energy;
        sum.gap = gs.first_excited_energy - gs.ground_energy;
        sum.lanczos_res = gs.residual_norm;
        sum.topo_mismatches = mism;
        sum.I_max_vac = geom0.i_max;
        sum.d_MI_vac = d_MI_vac;
        sum.d_path_vac = d_path_vac;
        sum.dE_AB = E_AB_init - gs.ground_energy;

        // Shell buffers on single-body psi_A for v_LR and v_ripple estimation
        const int max_r = (Nx - 1) + (Ny - 1); // 5
        std::vector<int> shell_cnt(max_r + 1, 0);
        for (int i = 0; i < N; ++i) {
            shell_cnt[manhattan(xA, i)]++;
        }
        std::vector<std::vector<double>> dX_shell(n_steps + 1, std::vector<double>(max_r + 1, 0.0));
        std::vector<std::vector<double>> dR_shell(n_steps + 1, std::vector<double>(max_r + 1, 0.0));

        double sum_dD_window = 0.0;
        int cnt_dD_window = 0;

        for (int step = 0; step <= n_steps; ++step) {
            const double t = static_cast<double>(step) * dt;
            const double nrm_err = std::abs(vec_norm(psi_AB) - 1.0);
            const double E_AB_t = H.expectation(psi_AB);
            const double e_err = std::abs(E_AB_t - E_AB_init);
            sum.max_norm_err = std::max(sum.max_norm_err, nrm_err);
            sum.max_energy_err = std::max(sum.max_energy_err, e_err);

            auto gAB = compute_state_geometry(psi_AB, N);
            auto rAB = compute_forman_ricci(gAB, 0.70, ricci0.active_edges, geom0.i_max);
            auto gA = compute_state_geometry(psi_A, N);
            auto rA = compute_forman_ricci(gA, 0.70, ricci0.active_edges, geom0.i_max);
            auto gB = compute_state_geometry(psi_B, N);
            auto rB = compute_forman_ricci(gB, 0.70, ricci0.active_edges, geom0.i_max);

            double dS_tot_AB = 0.0, dS_tot_A = 0.0, dS_tot_B = 0.0;
            double pA_AB = 0.0, wA_AB = 0.0, pB_AB = 0.0, wB_AB = 0.0;
            double pA_lin = 0.0, wA_lin = 0.0, pB_lin = 0.0, wB_lin = 0.0;
            double E_mid_AB = 0.0, E_mid_lin = 0.0;

            for (int y = 0; y < Ny; ++y) {
                for (int x = 0; x < Nx; ++x) {
                    const int i = idx(x, y);
                    const int rA_m = manhattan(xA, i);
                    const int rB_m = manhattan(xB, i);

                    const double dE_AB_i = site_energy(psi_AB, i) - E0_site[i];
                    const double dE_A_i = site_energy(psi_A, i) - E0_site[i];
                    const double dE_B_i = site_energy(psi_B, i) - E0_site[i];
                    const double dE_lin_i = dE_A_i + dE_B_i;
                    const double dE_int_i = dE_AB_i - dE_lin_i;

                    const double dS_AB_i = gAB.single_entropies[i] - geom0.single_entropies[i];
                    const double dS_A_i = gA.single_entropies[i] - geom0.single_entropies[i];
                    const double dS_B_i = gB.single_entropies[i] - geom0.single_entropies[i];
                    const double dS_int_i = dS_AB_i - (dS_A_i + dS_B_i);

                    const double dR_AB_i = rAB.node_curvature[i] - ricci0.node_curvature[i];
                    const double dR_A_i = rA.node_curvature[i] - ricci0.node_curvature[i];
                    const double dR_B_i = rB.node_curvature[i] - ricci0.node_curvature[i];
                    const double dR_int_i = dR_AB_i - (dR_A_i + dR_B_i);

                    const double dX_AB_i = pauli_expectation(psi_AB, 1u << i, 0) - X0_site[i];
                    const double dX_A_i = pauli_expectation(psi_A, 1u << i, 0) - X0_site[i];

                    dX_shell[step][rA_m] += std::abs(dX_A_i) / static_cast<double>(shell_cnt[rA_m]);
                    dR_shell[step][rA_m] += dR_A_i / static_cast<double>(shell_cnt[rA_m]);

                    dS_tot_AB += dS_AB_i;
                    dS_tot_A += dS_A_i;
                    dS_tot_B += dS_B_i;

                    const double proj = static_cast<double>(x) * n_x + static_cast<double>(y) * n_y;
                    // Voronoi partition: 6*x + 4*y < 13 is closer to (0,0), > 13 is closer to (3,2)
                    if (6 * x + 4 * y < 13) {
                        pA_AB += proj * dE_AB_i;
                        wA_AB += dE_AB_i;
                        pA_lin += proj * dE_lin_i;
                        wA_lin += dE_lin_i;
                    } else {
                        pB_AB += proj * dE_AB_i;
                        wB_AB += dE_AB_i;
                        pB_lin += proj * dE_lin_i;
                        wB_lin += dE_lin_i;
                    }

                    if (rA_m >= 2 && rB_m >= 2) {
                        E_mid_AB += dE_AB_i;
                        E_mid_lin += dE_lin_i;
                    }

                    f_waves << reg.name << "," << t << "," << i << "," << x << "," << y << ","
                            << rA_m << "," << rB_m << ","
                            << dE_AB_i << "," << dS_AB_i << "," << dR_AB_i << "," << dX_AB_i << ","
                            << dE_A_i << "," << dS_A_i << "," << dR_A_i << "," << dX_A_i << ","
                            << dE_int_i << "," << dS_int_i << "," << dR_int_i << "\n";
                }
            }

            const double I_AB_val = gAB.mutual_info[xA * N + xB];
            const double dd_MI = (-std::log(std::max(I_AB_val, 1e-12) / geom0.i_max)) - d_MI_vac;
            const double dd_path_AB = min_shortest_lattice_path_length(Nx, Ny, gAB, geom0.i_max) - d_path_vac;
            const double dd_path_A = min_shortest_lattice_path_length(Nx, Ny, gA, geom0.i_max) - d_path_vac;
            const double dd_path_B = min_shortest_lattice_path_length(Nx, Ny, gB, geom0.i_max) - d_path_vac;
            const double dd_path_int = dd_path_AB - (dd_path_A + dd_path_B);

            const double dd_geo_inst = dijkstra_nonneg(N, ricci0.active_edges, compute_dmat(gAB, gAB.i_max), xA, xB) - d_geo_inst_vac;

            const double dR_ends = 0.5 * ((rAB.node_curvature[xA] - ricci0.node_curvature[xA]) +
                                          (rAB.node_curvature[xB] - ricci0.node_curvature[xB]));
            const double dR_mid_AB = 0.5 * ((rAB.node_curvature[mid1] - ricci0.node_curvature[mid1]) +
                                            (rAB.node_curvature[mid2] - ricci0.node_curvature[mid2]));
            const double dR_mid_A = 0.5 * ((rA.node_curvature[mid1] - ricci0.node_curvature[mid1]) +
                                           (rA.node_curvature[mid2] - ricci0.node_curvature[mid2]));
            const double dR_mid_B = 0.5 * ((rB.node_curvature[mid1] - ricci0.node_curvature[mid1]) +
                                           (rB.node_curvature[mid2] - ricci0.node_curvature[mid2]));
            const double dR_mid_int = dR_mid_AB - (dR_mid_A + dR_mid_B);

            const double D_com_AB = (pB_AB / wB_AB) - (pA_AB / wA_AB);
            const double D_com_lin = (pB_lin / wB_lin) - (pA_lin / wA_lin);
            const double dD_com_int = D_com_AB - D_com_lin;
            const double dE_mid_int = E_mid_AB - E_mid_lin;

            f_sep << reg.name << "," << t << "," << nrm_err << "," << e_err << ","
                  << (E_AB_t - gs.ground_energy) << "," << dS_tot_AB << ","
                  << (dS_tot_AB - dS_tot_A - dS_tot_B) << ","
                  << I_AB_val << "," << dd_MI << "," << dd_path_AB << "," << dd_path_int << ","
                  << dd_geo_inst << "," << dR_ends << "," << dR_mid_AB << "," << dR_mid_int << ","
                  << D_com_AB << "," << D_com_lin << "," << dD_com_int << ","
                  << E_mid_AB << "," << E_mid_lin << "," << dE_mid_int << "\n";

            if (dR_mid_AB < sum.min_dR_mid) {
                sum.min_dR_mid = dR_mid_AB;
                sum.t_min_dR_mid = t;
            }
            if (dd_MI < sum.min_dd_MI) {
                sum.min_dd_MI = dd_MI;
                sum.t_min_dd_MI = t;
            }
            if (dd_path_AB < sum.min_dd_path) {
                sum.min_dd_path = dd_path_AB;
                sum.t_min_dd_path = t;
            }
            if (dD_com_int < sum.min_dD_com) {
                sum.min_dD_com = dD_com_int;
                sum.t_min_dD_com = t;
            }
            if (dE_mid_int > sum.max_dE_mid_int) {
                sum.max_dE_mid_int = dE_mid_int;
                sum.t_max_dE_mid_int = t;
            }
            if (t >= 0.5 - 1e-9 && t <= 4.0 + 1e-9) {
                sum_dD_window += dD_com_int;
                ++cnt_dD_window;
            }

            if (step < n_steps) {
                psi_AB = krylov_evolve_step(H, psi_AB, dt, krylov_dim);
                psi_A = krylov_evolve_step(H, psi_A, dt, krylov_dim);
                psi_B = krylov_evolve_step(H, psi_B, dt, krylov_dim);
            }
        }

        sum.mean_dD_com_window = sum_dD_window / std::max(cnt_dD_window, 1);

        // Quantify propagation speeds on single-body wave
        std::vector<double> t_lr(max_r + 1, -1.0);
        std::vector<double> t_ron(max_r + 1, -1.0);
        std::vector<double> t_rwell(max_r + 1, -1.0);
        for (int r = 0; r <= max_r; ++r) {
            double min_r_val = 0.0;
            for (int s = 0; s <= n_steps; ++s) {
                const double t = static_cast<double>(s) * dt;
                if (t_lr[r] < 0.0 && dX_shell[s][r] >= 0.03) {
                    t_lr[r] = t;
                }
                if (t <= 2.5 && dR_shell[s][r] < min_r_val) {
                    min_r_val = dR_shell[s][r];
                    t_rwell[r] = t;
                }
            }
            for (int s = 0; s <= n_steps; ++s) {
                if (t_ron[r] < 0.0 && -dR_shell[s][r] >= 0.25 * (-min_r_val)) {
                    t_ron[r] = static_cast<double>(s) * dt;
                    break;
                }
            }
        }

        sum.v_LR_origin = fit_velocity_origin(t_lr, 1, max_r);
        sum.v_LR_slope = fit_velocity_slope(t_lr, 1, max_r);
        sum.v_ripple_origin = fit_velocity_origin(t_ron, 1, max_r);
        sum.v_ripple_slope = fit_velocity_slope(t_ron, 0, max_r);
        sum.v_ripple_well_slope = fit_velocity_slope(t_rwell, 0, max_r);

        std::cout << "\n[" << reg.name << "] hx=" << reg.hx << ", E0=" << sum.E0
                  << ", gap=" << sum.gap << ", res=" << sum.lanczos_res
                  << ", topo_mismatches=" << sum.topo_mismatches << "/66\n"
                  << "  Vac: S_tot=" << S_tot_vac << ", I_max=" << sum.I_max_vac
                  << ", d_MI_vac=" << sum.d_MI_vac << ", d_path_vac=" << sum.d_path_vac << "\n"
                  << "  Exc: dE_AB=" << sum.dE_AB << ", max_norm_err=" << sum.max_norm_err
                  << ", max_energy_err=" << sum.max_energy_err << "\n"
                  << "  Speeds: v_LR=" << sum.v_LR_origin << " (slope " << sum.v_LR_slope << ")"
                  << ", v_ripple=" << sum.v_ripple_origin << " (slope " << sum.v_ripple_slope
                  << ", well_slope " << sum.v_ripple_well_slope << ")"
                  << ", ratio v_ripple/v_LR=" << (sum.v_ripple_origin / sum.v_LR_origin) << "\n"
                  << "  Curvature/Metric: min dR_mid=" << sum.min_dR_mid << " (t=" << sum.t_min_dR_mid << ")"
                  << ", min dd_MI=" << sum.min_dd_MI << " (t=" << sum.t_min_dd_MI << ")"
                  << ", min dd_path=" << sum.min_dd_path << " (t=" << sum.t_min_dd_path << ")\n"
                  << "  Attraction: min dD_com_int=" << sum.min_dD_com << " (t=" << sum.t_min_dD_com << ")"
                  << ", mean dD_com_int[0.5,4.0]=" << sum.mean_dD_com_window
                  << ", max dE_mid_int=" << sum.max_dE_mid_int << " (t=" << sum.t_max_dE_mid_int << ")\n";

        std::cout << "  Arrival times (r=0..5): t_LR=[";
        for (int r = 0; r <= max_r; ++r) std::cout << t_lr[r] << (r < max_r ? ", " : "");
        std::cout << "], t_R_on=[";
        for (int r = 0; r <= max_r; ++r) std::cout << t_ron[r] << (r < max_r ? ", " : "");
        std::cout << "]\n";
    }

    auto t_end = std::chrono::steady_clock::now();
    const double elapsed = std::chrono::duration<double>(t_end - t_start).count();
    std::cout << "\nTotal simulation runtime: " << elapsed << " s\n";
    return 0;
}
