#include "spacetime_ether.hpp"

#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace hilbert;

static double pearson_corr(const std::vector<double>& a, const std::vector<double>& b) {
    const double n = static_cast<double>(a.size());
    double ma = 0.0, mb = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        ma += a[i];
        mb += b[i];
    }
    ma /= n;
    mb /= n;
    double num = 0.0, da = 0.0, db = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double xa = a[i] - ma;
        const double xb = b[i] - mb;
        num += xa * xb;
        da += xa * xa;
        db += xb * xb;
    }
    return num / std::sqrt(std::max(da * db, 1e-24));
}

// Apply single-qubit Y rotation exp(-i * theta * Y_q) = cos(theta) I - i sin(theta) Y_q
static std::vector<cplx> apply_ry_half_angle(const std::vector<cplx>& psi, int q, double theta) {
    const std::size_t D = psi.size();
    const std::size_t mask = std::size_t(1) << q;
    const double c = std::cos(theta);
    const double s = std::sin(theta);
    std::vector<cplx> out(D);
    // Y|0> = i|1>, Y|1> = -i|0> => (-i sin theta) Y|0> = +sin(theta)|1>, (-i sin theta) Y|1> = -sin(theta)|0>.
    for (std::size_t rest = 0; rest < D; ++rest) {
        if (rest & mask) continue;
        const std::size_t i0 = rest;
        const std::size_t i1 = rest | mask;
        out[i0] = c * psi[i0] - s * psi[i1];
        out[i1] = s * psi[i0] + c * psi[i1];
    }
    return out;
}

int main() {
    auto t0 = std::chrono::steady_clock::now();
    std::ofstream summary("results/spacetime_summary.txt");
    summary << std::fixed << std::setprecision(6);

    std::cout << "=== 3D Emergent Spacetime, Gravity & Qubit Ether Simulation ===\n";

    // =========================================================================
    // EXPERIMENT A: Emergent 3D Space on a 2x2x3 Lattice (N=12, D=4096)
    // =========================================================================
    std::cout << "\n[Experiment A] 3D Emergent Space from Entanglement (2x2x3 lattice, N=12)...\n";
    const int Nx = 2, Ny = 2, Nz = 3;
    const int N3d = Nx * Ny * Nz; // 12
    auto idx3d = [&](int x, int y, int z) { return x + Nx * (y + Ny * z); };

    std::vector<double> true_coords(N3d * 3, 0.0);
    for (int z = 0; z < Nz; ++z) {
        for (int y = 0; y < Ny; ++y) {
            for (int x = 0; x < Nx; ++x) {
                const int q = idx3d(x, y, z);
                true_coords[q * 3 + 0] = static_cast<double>(x);
                true_coords[q * 3 + 1] = static_cast<double>(y);
                true_coords[q * 3 + 2] = static_cast<double>(z);
            }
        }
    }

    SparseHamiltonian H3d(N3d);
    std::vector<int> is_lattice_edge(N3d * N3d, 0);
    for (int z = 0; z < Nz; ++z) {
        for (int y = 0; y < Ny; ++y) {
            for (int x = 0; x < Nx; ++x) {
                const int u = idx3d(x, y, z);
                if (x + 1 < Nx) {
                    int v = idx3d(x + 1, y, z);
                    H3d.add_term(0, (1u << u) | (1u << v), -1.0);
                    is_lattice_edge[u * N3d + v] = is_lattice_edge[v * N3d + u] = 1;
                }
                if (y + 1 < Ny) {
                    int v = idx3d(x, y + 1, z);
                    H3d.add_term(0, (1u << u) | (1u << v), -1.0);
                    is_lattice_edge[u * N3d + v] = is_lattice_edge[v * N3d + u] = 1;
                }
                if (z + 1 < Nz) {
                    int v = idx3d(x, y, z + 1);
                    H3d.add_term(0, (1u << u) | (1u << v), -1.0);
                    is_lattice_edge[u * N3d + v] = is_lattice_edge[v * N3d + u] = 1;
                }
                H3d.add_term(1u << u, 0, -2.5);
                H3d.add_term(0, 1u << u, -0.1);
            }
        }
    }

    auto gs3d = lanczos_ground_state(H3d, 80, 1e-10);
    auto geom_vac = compute_state_geometry(gs3d.ground_state, N3d);
    auto mds_vac = classical_mds_3d(geom_vac.emergent_distance, N3d, true_coords);
    auto ricci_vac = compute_forman_ricci(geom_vac, 0.70);

    std::vector<double> true_d_vec, em_d_vec;
    double procrustes_rmse = 0.0;
    for (int i = 0; i < N3d; ++i) {
        for (int d = 0; d < 3; ++d) {
            double diff = mds_vac.coords_3d[i * 3 + d] - true_coords[i * 3 + d];
            procrustes_rmse += diff * diff;
        }
        for (int j = i + 1; j < N3d; ++j) {
            double r2 = 0.0;
            for (int d = 0; d < 3; ++d) {
                double df = true_coords[i * 3 + d] - true_coords[j * 3 + d];
                r2 += df * df;
            }
            true_d_vec.push_back(std::sqrt(r2));
            em_d_vec.push_back(geom_vac.emergent_distance[i * N3d + j]);
        }
    }
    procrustes_rmse = std::sqrt(procrustes_rmse / N3d);
    const double dist_corr = pearson_corr(true_d_vec, em_d_vec);

    {
        std::ofstream f_emb("results/spacetime_3d_embedding.csv");
        f_emb << "node,tx,ty,tz,mx,my,mz,S_i,R_i\n";
        for (int i = 0; i < N3d; ++i) {
            f_emb << i << "," << true_coords[i * 3 + 0] << "," << true_coords[i * 3 + 1] << ","
                  << true_coords[i * 3 + 2] << "," << mds_vac.coords_3d[i * 3 + 0] << ","
                  << mds_vac.coords_3d[i * 3 + 1] << "," << mds_vac.coords_3d[i * 3 + 2] << ","
                  << geom_vac.single_entropies[i] << "," << ricci_vac.node_curvature[i] << "\n";
        }

        std::ofstream f_edg("results/spacetime_3d_edges.csv");
        f_edg << "i,j,true_dist,I_ij,d_ij,kappa_F,is_lattice_edge,is_emergent_edge\n";
        for (int i = 0; i < N3d; ++i) {
            for (int j = i + 1; j < N3d; ++j) {
                double r2 = 0.0;
                for (int d = 0; d < 3; ++d) {
                    double df = true_coords[i * 3 + d] - true_coords[j * 3 + d];
                    r2 += df * df;
                }
                f_edg << i << "," << j << "," << std::sqrt(r2) << ","
                      << geom_vac.mutual_info[i * N3d + j] << ","
                      << geom_vac.emergent_distance[i * N3d + j] << ","
                      << ricci_vac.edge_curvature[i * N3d + j] << ","
                      << is_lattice_edge[i * N3d + j] << ","
                      << ricci_vac.active_edges[i * N3d + j] << "\n";
            }
        }
    }

    std::cout << "  E0=" << gs3d.ground_energy << " (res=" << gs3d.residual_norm
              << "), MDS variance (1D/2D/3D)=" << mds_vac.var_1d << "/" << mds_vac.var_2d << "/"
              << mds_vac.var_3d << ", dist corr r=" << dist_corr
              << ", Procrustes RMSE=" << procrustes_rmse << "\n";

    summary << "=== EXPERIMENT A: 3D EMERGENT SPACE (2x2x3 LATTICE, N=12) ===\n"
            << "Ground energy E0 = " << gs3d.ground_energy << ", gap = "
            << (gs3d.first_excited_energy - gs3d.ground_energy) << ", Lanczos residual = "
            << gs3d.residual_norm << "\n"
            << "MDS positive variance explained: 1D = " << mds_vac.var_1d
            << ", 2D = " << mds_vac.var_2d << ", 3D = " << mds_vac.var_3d << "\n"
            << "Distance Pearson correlation (true Euclidean vs emergent d_ij) = " << dist_corr << "\n"
            << "Procrustes 3D coordinate RMSE = " << procrustes_rmse << "\n\n";

    // =========================================================================
    // EXPERIMENT B: Emergent Gravity Response (Energy -> Curvature & Metric)
    // =========================================================================
    std::cout << "\n[Experiment B] Emergent Gravity Response on 2x2x3 Lattice (node x0=4)...\n";
    const int x0 = 4; // interior node (0,0,1)
    const double S_tot_vac = std::accumulate(geom_vac.single_entropies.begin(),
                                             geom_vac.single_entropies.end(), 0.0);
    const double R_tot_vac = std::accumulate(ricci_vac.node_curvature.begin(),
                                             ricci_vac.node_curvature.end(), 0.0);
    auto mean_incident_dist_vac_units = [&](const StateGeometryInfo& g, int node) {
        double s = 0.0;
        int cnt = 0;
        for (int j = 0; j < N3d; ++j) {
            if (ricci_vac.active_edges[node * N3d + j]) {
                const double v = std::max(g.mutual_info[node * N3d + j], 1e-12);
                s += -std::log(v / geom_vac.i_max);
                ++cnt;
            }
        }
        return s / std::max(cnt, 1);
    };
    const double d_loc_vac = mean_incident_dist_vac_units(geom_vac, x0);

    std::ofstream f_grav("results/spacetime_gravity_response.csv");
    f_grav << "theta,delta_E,delta_S_tot,delta_S_x0,delta_d_loc,delta_R_x0,delta_R_tot\n";

    const int n_angles = 11;
    const double tau_relax = 0.5;
    for (int ia = 0; ia < n_angles; ++ia) {
        const double theta = (0.5 * M_PI) * static_cast<double>(ia) / static_cast<double>(n_angles - 1);
        auto psi_pulse = apply_ry_half_angle(gs3d.ground_state, x0, theta);
        // Evolve by tau_relax under H3d so the local energy packet entangles with the surrounding vacuum
        // (pure local unitaries leave mutual information invariant; H3d dynamics mediates the backreaction).
        auto psi_exc = (ia == 0) ? gs3d.ground_state : krylov_evolve_step(H3d, psi_pulse, tau_relax, 14);
        const double E_exc = H3d.expectation(psi_exc);
        const double dE = E_exc - gs3d.ground_energy;

        auto geom_exc = compute_state_geometry(psi_exc, N3d);
        auto ricci_exc = compute_forman_ricci(geom_exc, 0.70, ricci_vac.active_edges, geom_vac.i_max);

        const double S_tot = std::accumulate(geom_exc.single_entropies.begin(),
                                             geom_exc.single_entropies.end(), 0.0);
        const double R_tot = std::accumulate(ricci_exc.node_curvature.begin(),
                                             ricci_exc.node_curvature.end(), 0.0);
        const double dS_tot = S_tot - S_tot_vac;
        const double dS_x0 = geom_exc.single_entropies[x0] - geom_vac.single_entropies[x0];
        const double dd_loc = mean_incident_dist_vac_units(geom_exc, x0) - d_loc_vac;
        const double dR_x0 = ricci_exc.node_curvature[x0] - ricci_vac.node_curvature[x0];
        const double dR_tot = R_tot - R_tot_vac;

        f_grav << theta << "," << dE << "," << dS_tot << "," << dS_x0 << ","
               << dd_loc << "," << dR_x0 << "," << dR_tot << "\n";

        if (ia == n_angles - 1) {
            std::ofstream f_field("results/spacetime_gravity_field.csv");
            f_field << "node,r_from_x0,delta_S_i,delta_R_i,delta_d_mean_i,S_exc_i,R_exc_i\n";
            for (int i = 0; i < N3d; ++i) {
                double r2 = 0.0;
                for (int d = 0; d < 3; ++d) {
                    double df = true_coords[i * 3 + d] - true_coords[x0 * 3 + d];
                    r2 += df * df;
                }
                const double dd_i = mean_incident_dist_vac_units(geom_exc, i) -
                                    mean_incident_dist_vac_units(geom_vac, i);
                f_field << i << "," << std::sqrt(r2) << ","
                        << (geom_exc.single_entropies[i] - geom_vac.single_entropies[i]) << ","
                        << (ricci_exc.node_curvature[i] - ricci_vac.node_curvature[i]) << ","
                        << dd_i << "," << geom_exc.single_entropies[i] << ","
                        << ricci_exc.node_curvature[i] << "\n";
            }
            std::cout << "  Full excitation (theta=pi/2): dE=" << dE << ", dS_tot=" << dS_tot
                      << ", dR_x0=" << dR_x0 << ", dR_tot=" << dR_tot << ", dd_loc=" << dd_loc << "\n";
            summary << "=== EXPERIMENT B: EMERGENT GRAVITY BACKREACTION (theta=pi/2 at x0=4) ===\n"
                    << "Injected energy dE = " << dE << "\n"
                    << "Total entanglement shift dS_tot = " << dS_tot << "\n"
                    << "Local distance shift dd_loc = " << dd_loc << "\n"
                    << "Local Ricci curvature shift dR_x0 = " << dR_x0 << ", dR_tot = " << dR_tot << "\n\n";
        }
    }

    // =========================================================================
    // EXPERIMENT C: Quantum Ether Light Cone (N=14 Chain, D=16384)
    // =========================================================================
    std::cout << "\n[Experiment C] Quantum Ether Light Cone & Dispersion (N=14 chain, D=16384)...\n";
    const int N14 = 14;
    const int x_src = 6;
    SparseHamiltonian H14(N14);
    for (int i = 0; i < N14 - 1; ++i) {
        H14.add_term(0, (1u << i) | (1u << (i + 1)), -1.0);
    }
    for (int i = 0; i < N14; ++i) {
        H14.add_term(1u << i, 0, -1.5);
    }

    auto gs14 = lanczos_ground_state(H14, 90, 1e-10);
    std::vector<double> X0_exp(N14), S0_exp(N14);
    for (int j = 0; j < N14; ++j) {
        X0_exp[j] = pauli_expectation(gs14.ground_state, 1u << j, 0);
        S0_exp[j] = von_neumann_entropy(reduced_density_1(gs14.ground_state, N14, j), 2);
    }

    auto psi_t = H14.apply_pauli(0, 1u << x_src, gs14.ground_state); // Z_6 |psi_0>
    std::ofstream f_lc("results/spacetime_lightcone.csv");
    f_lc << "t,site,dist_from_src,delta_X,delta_S\n";

    const double dt = 0.1;
    const int n_steps = 50; // t in [0.0, 5.0]
    std::vector<std::vector<double>> dx_grid(n_steps + 1, std::vector<double>(N14, 0.0));
    double max_norm_err = 0.0;

    for (int step = 0; step <= n_steps; ++step) {
        const double t = step * dt;
        max_norm_err = std::max(max_norm_err, std::abs(vec_norm(psi_t) - 1.0));
        for (int j = 0; j < N14; ++j) {
            const double dX = std::abs(pauli_expectation(psi_t, 1u << j, 0) - X0_exp[j]);
            const double dS = von_neumann_entropy(reduced_density_1(psi_t, N14, j), 2) - S0_exp[j];
            dx_grid[step][j] = dX;
            f_lc << t << "," << j << "," << std::abs(j - x_src) << "," << dX << "," << dS << "\n";
        }
        if (step < n_steps) {
            psi_t = krylov_evolve_step(H14, psi_t, dt, 14);
        }
    }

    // Estimate Lieb-Robinson velocity v_LR from first arrival times where dX >= 0.03
    double sum_r_t = 0.0, sum_r2 = 0.0;
    for (int j = 0; j < N14; ++j) {
        const int r = std::abs(j - x_src);
        if (r == 0) continue;
        for (int step = 0; step <= n_steps; ++step) {
            if (dx_grid[step][j] >= 0.03) {
                const double t_arr = step * dt;
                sum_r_t += r * t_arr;
                sum_r2 += r * r;
                break;
            }
        }
    }
    const double v_lr = (sum_r_t > 1e-9) ? (sum_r2 / sum_r_t) : 0.0;
    std::cout << "  E0=" << gs14.ground_energy << ", max norm drift=" << max_norm_err
              << ", estimated emergent v_LR=" << v_lr << " sites/time\n";

    summary << "=== EXPERIMENT C: QUANTUM ETHER LIGHT CONE (N=14 CHAIN, D=16384) ===\n"
            << "Ground energy E0 = " << gs14.ground_energy << ", max norm drift = " << max_norm_err << "\n"
            << "Estimated emergent Lieb-Robinson velocity v_LR = " << v_lr << " sites/unit-time\n\n";

    // =========================================================================
    // EXPERIMENT D: Qubit Ether Gauge Defects on 2x3 Toric Code (N=12, D=4096)
    // =========================================================================
    std::cout << "\n[Experiment D] Qubit Ether & Emergent Gauge Defects (2x3 Toric Code, N=12)...\n";
    const int TR = 2, TC = 3;
    const int Ntc = 12;
    auto h_edge = [&](int r, int c) { return (r % TR) * TC + (c % TC); };
    auto v_edge = [&](int r, int c) { return 6 + (r % TR) * TC + (c % TC); };

    SparseHamiltonian Htc(Ntc);
    struct StabOp {
        std::string kind;
        int r, c;
        std::uint32_t x_mask, z_mask;
    };
    std::vector<StabOp> stabs;

    for (int r = 0; r < TR; ++r) {
        for (int c = 0; c < TC; ++c) {
            const std::uint32_t ax =
                (1u << h_edge(r, c)) | (1u << h_edge(r, (c + TC - 1) % TC)) |
                (1u << v_edge(r, c)) | (1u << v_edge((r + TR - 1) % TR, c));
            Htc.add_term(ax, 0, -1.0);
            stabs.push_back({"A_v", r, c, ax, 0});

            const std::uint32_t bz =
                (1u << h_edge(r, c)) | (1u << h_edge((r + 1) % TR, c)) |
                (1u << v_edge(r, c)) | (1u << v_edge(r, (c + 1) % TC));
            Htc.add_term(0, bz, -1.0);
            stabs.push_back({"B_p", r, c, 0, bz});
        }
    }
    for (int e = 0; e < Ntc; ++e) {
        Htc.add_term(1u << e, 0, -0.15);
        Htc.add_term(0, 1u << e, -0.15);
    }

    auto gstc = lanczos_ground_state(Htc, 90, 1e-10);
    const std::uint32_t e0 = 0; // horizontal edge (0,0) -> (0,1)
    auto psi_e = Htc.apply_pauli(0, 1u << e0, gstc.ground_state); // Z_{e0} -> e-anyon pair
    auto psi_m = Htc.apply_pauli(1u << e0, 0, gstc.ground_state); // X_{e0} -> m-anyon pair

    std::ofstream f_tc("results/spacetime_toric_ether.csv");
    f_tc << "sector,op_type,r_or_edge,c_or_kind,val_vac,val_exc,delta\n";

    auto log_tc = [&](const std::string& sector, const std::vector<cplx>& psi_exc) {
        for (const auto& st : stabs) {
            const double vv = pauli_expectation(gstc.ground_state, st.x_mask, st.z_mask);
            const double ve = pauli_expectation(psi_exc, st.x_mask, st.z_mask);
            f_tc << sector << "," << st.kind << "," << st.r << "," << st.c << ","
                 << vv << "," << ve << "," << (ve - vv) << "\n";
        }
        for (int e = 0; e < Ntc; ++e) {
            const double sv = von_neumann_entropy(reduced_density_1(gstc.ground_state, Ntc, e), 2);
            const double se = von_neumann_entropy(reduced_density_1(psi_exc, Ntc, e), 2);
            f_tc << sector << ",S_edge," << e << "," << (e < 6 ? "H" : "V") << ","
                 << sv << "," << se << "," << (se - sv) << "\n";
        }
    };
    log_tc("e_pair", psi_e);
    log_tc("m_pair", psi_m);

    const double dE_e = Htc.expectation(psi_e) - gstc.ground_energy;
    const double dE_m = Htc.expectation(psi_m) - gstc.ground_energy;
    const double a00_e = pauli_expectation(psi_e, stabs[0].x_mask, stabs[0].z_mask);
    const double b00_m = pauli_expectation(psi_m, stabs[1].x_mask, stabs[1].z_mask);

    std::cout << "  E0=" << gstc.ground_energy << ", dE(e-pair)=" << dE_e << " (A_00=" << a00_e
              << "), dE(m-pair)=" << dE_m << " (B_00=" << b00_m << ")\n";

    summary << "=== EXPERIMENT D: QUBIT ETHER & TORIC GAUGE DEFECTS (2x3 TORUS, N=12) ===\n"
            << "Ground energy E0 = " << gstc.ground_energy << "\n"
            << "Electric e-anyon pair (Z_0): dE = " << dE_e << ", flipped star <A_00> = " << a00_e << "\n"
            << "Magnetic m-anyon pair (X_0): dE = " << dE_m << ", flipped plaq <B_00> = " << b00_m << "\n\n";

    auto t1 = std::chrono::steady_clock::now();
    const double elapsed = std::chrono::duration<double>(t1 - t0).count();
    summary << "Total spacetime_sim runtime: " << elapsed << " s\n";
    std::cout << "\nSpacetime simulation finished in " << elapsed << " s.\n";
    return 0;
}
