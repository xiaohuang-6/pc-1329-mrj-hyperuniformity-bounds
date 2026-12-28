// Apache-2.0 License
// PC-1329: Standalone zero-dependency C++17 deformable-cell enthalpy-FIRE
// jammed-packing generator and exact structural/hyperuniformity analyzer.
// Supports d=2 (monodisperse or bidisperse) and d=3 (monodisperse or bidisperse),
// exact triclinic minimum-image geometry, local-hemisphere rattler decomposition,
// full 2x2 backbone-rattler structure-factor matrix (S_tot, S_BB, S_RR, S_BR),
// spectral density chi_V(k), real-space local number-variance decomposition
// (Var N_tot, Var N_B, Var N_R, Cov(N_B, N_R)), g2(r), order metrics (Q6/psi6),
// hard-sphere MC distance-to-jamming scan, and 1D exact analytical benchmarks.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.1415926535897932384626433832795;

// Deterministic SplitMix64 PRNG (portable, zero <random> libstdc++ variance).
struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed) {}
    uint64_t next_u64() {
        uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform01() {
        return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    double uniform(double a, double b) { return a + (b - a) * uniform01(); }
    double normal01() {
        double u1 = std::max(uniform01(), 1e-300);
        double u2 = uniform01();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * PI * u2);
    }
};

struct Mat3 {
    double m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    static Mat3 identity() { return Mat3{}; }
};

struct Vec3 {
    double v[3] = {0.0, 0.0, 0.0};
    double& operator[](int i) { return v[i]; }
    double operator[](int i) const { return v[i]; }
};

inline double wrap01(double x) {
    x -= std::floor(x);
    if (x >= 1.0) x -= 1.0;
    if (x < 0.0) x += 1.0;
    return x;
}

inline double wrap_half(double x) {
    return x - std::round(x);
}

Vec3 mat_vec(const Mat3& A, const Vec3& x, int d) {
    Vec3 r;
    for (int a = 0; a < d; ++a) {
        double sum = 0.0;
        for (int b = 0; b < d; ++b) sum += A.m[a][b] * x[b];
        r[a] = sum;
    }
    return r;
}

double mat_det(const Mat3& A, int d) {
    if (d == 2) return A.m[0][0] * A.m[1][1] - A.m[0][1] * A.m[1][0];
    return A.m[0][0] * (A.m[1][1] * A.m[2][2] - A.m[1][2] * A.m[2][1])
         - A.m[0][1] * (A.m[1][0] * A.m[2][2] - A.m[1][2] * A.m[2][0])
         + A.m[0][2] * (A.m[1][0] * A.m[2][1] - A.m[1][1] * A.m[2][0]);
}

Mat3 mat_inv(const Mat3& A, int d) {
    Mat3 inv = Mat3::identity();
    double det = mat_det(A, d);
    if (d == 2) {
        inv.m[0][0] =  A.m[1][1] / det;
        inv.m[0][1] = -A.m[0][1] / det;
        inv.m[1][0] = -A.m[1][0] / det;
        inv.m[1][1] =  A.m[0][0] / det;
        return inv;
    }
    inv.m[0][0] =  (A.m[1][1] * A.m[2][2] - A.m[1][2] * A.m[2][1]) / det;
    inv.m[0][1] = -(A.m[0][1] * A.m[2][2] - A.m[0][2] * A.m[2][1]) / det;
    inv.m[0][2] =  (A.m[0][1] * A.m[1][2] - A.m[0][2] * A.m[1][1]) / det;
    inv.m[1][0] = -(A.m[1][0] * A.m[2][2] - A.m[1][2] * A.m[2][0]) / det;
    inv.m[1][1] =  (A.m[0][0] * A.m[2][2] - A.m[0][2] * A.m[2][0]) / det;
    inv.m[1][2] = -(A.m[0][0] * A.m[1][2] - A.m[0][2] * A.m[1][0]) / det;
    inv.m[2][0] =  (A.m[1][0] * A.m[2][1] - A.m[1][1] * A.m[2][0]) / det;
    inv.m[2][1] = -(A.m[0][0] * A.m[2][1] - A.m[0][1] * A.m[2][0]) / det;
    inv.m[2][2] =  (A.m[0][0] * A.m[1][1] - A.m[0][1] * A.m[1][0]) / det;
    return inv;
}

Mat3 mat_mul(const Mat3& A, const Mat3& B, int d) {
    Mat3 C;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            C.m[a][b] = (a == b) ? 1.0 : 0.0;
    for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b) {
            double s = 0.0;
            for (int c = 0; c < d; ++c) s += A.m[a][c] * B.m[c][b];
            C.m[a][b] = s;
        }
    return C;
}

Vec3 box_heights(const Mat3& H, int d) {
    Mat3 Hi = mat_inv(H, d);
    Vec3 h;
    for (int a = 0; a < d; ++a) {
        double n2 = 0.0;
        for (int b = 0; b < d; ++b) n2 += Hi.m[a][b] * Hi.m[a][b];
        h[a] = 1.0 / std::sqrt(n2);
    }
    return h;
}

double min_height(const Mat3& H, int d) {
    Vec3 h = box_heights(H, d);
    double m = h[0];
    for (int a = 1; a < d; ++a) m = std::min(m, h[a]);
    return m;
}

struct ShortestVec {
    double norm = 0.0;
    int n[3] = {0, 0, 0};
};

// Shortest nonzero vector in integer span of columns of M over [-bound, bound]^d \ {0}.
ShortestVec shortest_lattice_vec(const Mat3& M, int d, int bound) {
    ShortestVec best;
    best.norm = std::numeric_limits<double>::infinity();
    int z_lim = (d == 3) ? bound : 0;
    for (int n0 = -bound; n0 <= bound; ++n0) {
        for (int n1 = -bound; n1 <= bound; ++n1) {
            for (int n2 = -z_lim; n2 <= z_lim; ++n2) {
                if (n0 == 0 && n1 == 0 && n2 == 0) continue;
                Vec3 nv;
                nv[0] = n0; nv[1] = n1; nv[2] = n2;
                Vec3 v = mat_vec(M, nv, d);
                double nm2 = 0.0;
                for (int a = 0; a < d; ++a) nm2 += v[a] * v[a];
                double nm = std::sqrt(nm2);
                if (nm < best.norm) {
                    best.norm = nm;
                    best.n[0] = n0; best.n[1] = n1; best.n[2] = n2;
                }
            }
        }
    }
    return best;
}

Mat3 reciprocal_basis(const Mat3& H, int d) {
    Mat3 Hi = mat_inv(H, d);
    Mat3 B;
    for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
            B.m[a][b] = 2.0 * PI * Hi.m[b][a];
    return B;
}

double sphere_vol(double r, int d) {
    if (d == 2) return PI * r * r;
    return (4.0 / 3.0) * PI * r * r * r;
}

// Form factor m_tilde(k; a) for hard disk (d=2) or hard sphere (d=3).
double form_factor(double k, double a, int d) {
    double ka = k * a;
    if (d == 2) {
        if (ka < 1e-3) {
            double x2 = ka * ka;
            return PI * a * a * (1.0 - x2 / 8.0 + x2 * x2 / 192.0 - x2 * x2 * x2 / 9216.0);
        }
        return (2.0 * PI * a / k) * std::cyl_bessel_j(1.0, ka);
    } else {
        if (ka < 1e-2) {
            double x2 = ka * ka;
            return (4.0 / 3.0) * PI * a * a * a
                 * (1.0 - x2 / 10.0 + x2 * x2 / 280.0 - x2 * x2 * x2 / 15120.0);
        }
        return (4.0 * PI / (k * k * k)) * (std::sin(ka) - ka * std::cos(ka));
    }
}

struct NeighborList {
    int nc[3] = {1, 1, 1};
    bool use_cells = false;
    std::vector<int> head;
    std::vector<int> next;
};

void build_cells(const std::vector<Vec3>& s, const Mat3& H, int d, double rcut, NeighborList& nl) {
    Vec3 h = box_heights(H, d);
    nl.use_cells = true;
    int total = 1;
    for (int a = 0; a < d; ++a) {
        nl.nc[a] = static_cast<int>(std::floor(h[a] / rcut));
        if (nl.nc[a] < 4) {
            nl.use_cells = false;
            break;
        }
        if (nl.nc[a] > 64) nl.nc[a] = 64;
        total *= nl.nc[a];
    }
    if (!nl.use_cells) return;
    if (static_cast<int>(nl.head.size()) != total) nl.head.assign(total, -1);
    else std::fill(nl.head.begin(), nl.head.end(), -1);
    int N = static_cast<int>(s.size());
    nl.next.resize(N);
    for (int i = 0; i < N; ++i) {
        int c[3] = {0, 0, 0};
        for (int a = 0; a < d; ++a) {
            int idx = static_cast<int>(wrap01(s[i][a]) * nl.nc[a]);
            if (idx >= nl.nc[a]) idx = nl.nc[a] - 1;
            if (idx < 0) idx = 0;
            c[a] = idx;
        }
        int cid = (d == 2) ? (c[0] * nl.nc[1] + c[1])
                           : ((c[0] * nl.nc[1] + c[1]) * nl.nc[2] + c[2]);
        nl.next[i] = nl.head[cid];
        nl.head[cid] = i;
    }
}

struct Packing {
    int d = 3;
    int N = 0;
    bool bidisperse = false;
    double ratio = 1.4;
    double r_max = 0.5;
    double r_mean = 0.5;
    double V_particles = 0.0;
    Mat3 H = Mat3::identity();
    std::vector<Vec3> s;     // fractional coords in [0,1)^d
    std::vector<double> rad; // radii
};

struct EnergyGrad {
    double U = 0.0;
    double P = 0.0;
    double shear_rms = 0.0;
    double max_force = 0.0;
    double mean_contact_force = 0.0;
    double max_overlap = 0.0;
    int contacts = 0;
    Mat3 sigma; // positive for compression
    std::vector<Vec3> F;
};

// Compute energy, forces (Cartesian), virial stress tensor, and active contacts.
EnergyGrad eval_harmonic(const Packing& pk, NeighborList& nl) {
    const int d = pk.d;
    const int N = pk.N;
    EnergyGrad eg;
    eg.F.assign(N, Vec3{});
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            eg.sigma.m[a][b] = 0.0;
    const double V = mat_det(pk.H, d);
    const double rcut = 2.0 * pk.r_max * 1.0001;
    build_cells(pk.s, pk.H, d, rcut, nl);

    double sum_f = 0.0;
    auto handle_pair = [&](int i, int j) {
        Vec3 ds;
        for (int a = 0; a < d; ++a) ds[a] = wrap_half(pk.s[i][a] - pk.s[j][a]);
        Vec3 dr = mat_vec(pk.H, ds, d);
        double r2 = 0.0;
        for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
        double sig = pk.rad[i] + pk.rad[j];
        if (r2 >= sig * sig) return;
        double r = std::sqrt(std::max(r2, 1e-30));
        double ov = 1.0 - r / sig;
        eg.U += 0.5 * ov * ov;
        double fmag = ov / sig;
        double inv_r = (r > 1e-15) ? (1.0 / r) : 0.0;
        double scale = fmag * inv_r;
        for (int a = 0; a < d; ++a) {
            double fa = scale * dr[a];
            eg.F[i][a] += fa;
            eg.F[j][a] -= fa;
            for (int b = 0; b < d; ++b) {
                eg.sigma.m[a][b] += fa * dr[b];
            }
        }
        sum_f += fmag;
        eg.max_overlap = std::max(eg.max_overlap, ov);
        eg.contacts += 1;
    };

    if (!nl.use_cells) {
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
                handle_pair(i, j);
    } else if (d == 2) {
        const int nx = nl.nc[0], ny = nl.nc[1];
        for (int cx = 0; cx < nx; ++cx) {
            for (int cy = 0; cy < ny; ++cy) {
                int c1 = cx * ny + cy;
                for (int i = nl.head[c1]; i != -1; i = nl.next[i]) {
                    for (int ox = -1; ox <= 1; ++ox) {
                        int qx = (cx + ox + nx) % nx;
                        for (int oy = -1; oy <= 1; ++oy) {
                            int qy = (cy + oy + ny) % ny;
                            int c2 = qx * ny + qy;
                            if (c2 < c1) continue;
                            for (int j = nl.head[c2]; j != -1; j = nl.next[j]) {
                                if (c2 == c1 && j <= i) continue;
                                handle_pair(i, j);
                            }
                        }
                    }
                }
            }
        }
    } else {
        const int nx = nl.nc[0], ny = nl.nc[1], nz = nl.nc[2];
        for (int cx = 0; cx < nx; ++cx) {
            for (int cy = 0; cy < ny; ++cy) {
                for (int cz = 0; cz < nz; ++cz) {
                    int c1 = (cx * ny + cy) * nz + cz;
                    for (int i = nl.head[c1]; i != -1; i = nl.next[i]) {
                        for (int ox = -1; ox <= 1; ++ox) {
                            int qx = (cx + ox + nx) % nx;
                            for (int oy = -1; oy <= 1; ++oy) {
                                int qy = (cy + oy + ny) % ny;
                                for (int oz = -1; oz <= 1; ++oz) {
                                    int qz = (cz + oz + nz) % nz;
                                    int c2 = (qx * ny + qy) * nz + qz;
                                    if (c2 < c1) continue;
                                    for (int j = nl.head[c2]; j != -1; j = nl.next[j]) {
                                        if (c2 == c1 && j <= i) continue;
                                        handle_pair(i, j);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    double tr = 0.0;
    for (int a = 0; a < d; ++a) {
        for (int b = 0; b < d; ++b) eg.sigma.m[a][b] /= V;
        tr += eg.sigma.m[a][a];
    }
    eg.P = tr / d;
    double sh2 = 0.0;
    for (int a = 0; a < d; ++a) {
        for (int b = 0; b < d; ++b) {
            double dev = eg.sigma.m[a][b] - ((a == b) ? eg.P : 0.0);
            sh2 += dev * dev;
        }
    }
    eg.shear_rms = std::sqrt(sh2);
    double maxf2 = 0.0;
    for (int i = 0; i < N; ++i) {
        double f2 = 0.0;
        for (int a = 0; a < d; ++a) f2 += eg.F[i][a] * eg.F[i][a];
        if (f2 > maxf2) maxf2 = f2;
    }
    eg.max_force = std::sqrt(maxf2);
    eg.mean_contact_force = (eg.contacts > 0) ? (sum_f / eg.contacts) : 0.0;
    return eg;
}

// Enthalpy-FIRE minimization over fractional coords s and symmetric box strain eps.
// Minimizes H = U(H s) + P_target * det(H) => force balance F_i = 0 and Sigma = P_target * I.
EnergyGrad minimize_enthalpy_fire(Packing& pk, double P_target, bool allow_shear,
                                  int max_steps, double force_tol_rel, double stress_tol_rel) {
    const int d = pk.d;
    const int N = pk.N;
    NeighborList nl;
    std::vector<Vec3> v_cart(N, Vec3{});
    double v_e[3][3] = {};
    double dt = 0.08;
    const double dt_max = 0.5;
    const double dt_min = 1e-4;
    const double f_inc = 1.1;
    const double f_dec = 0.5;
    const double alpha0 = 0.1;
    const double f_alpha = 0.99;
    const int N_min = 5;
    double alpha = alpha0;
    int n_pos = 0;

    // Characteristic strain-coordinate scaling: q_e = sqrt(N) * D_mean * e
    // so dq_e ~ O(1) matches particle displacements, and F_qe = d(-H)/dq_e.
    const double D_mean = 2.0 * pk.r_mean;
    const double strain_scale = std::sqrt(static_cast<double>(N)) * D_mean;

    EnergyGrad eg = eval_harmonic(pk, nl);
    for (int step = 0; step < max_steps; ++step) {
        const double V = mat_det(pk.H, d);
        double f_qe[3][3] = {};
        double max_stress_err = 0.0;
        for (int a = 0; a < d; ++a) {
            for (int b = 0; b < d; ++b) {
                double diff = eg.sigma.m[a][b] - ((a == b) ? P_target : 0.0);
                if (!allow_shear && a != b) {
                    diff = 0.0;
                }
                if (allow_shear) {
                    max_stress_err = std::max(max_stress_err, std::abs(diff));
                }
                f_qe[a][b] = V * diff / strain_scale;
            }
        }
        if (!allow_shear) {
            double p_diff = eg.P - P_target;
            max_stress_err = std::abs(p_diff);
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    f_qe[a][b] = (a < d && b == a) ? (V * p_diff / strain_scale) : 0.0;
        }
        // Symmetrize strain force for off-diagonals (factor 2 in quadratic? keep symmetric matrix).
        if (allow_shear) {
            for (int a = 0; a < d; ++a)
                for (int b = a + 1; b < d; ++b) {
                    double avg = 0.5 * (f_qe[a][b] + f_qe[b][a]);
                    f_qe[a][b] = f_qe[b][a] = avg;
                }
        }

        double ref_f = std::max(eg.mean_contact_force, P_target * D_mean);
        double rel_f = eg.max_force / std::max(ref_f, 1e-30);
        double rel_s = max_stress_err / std::max(P_target, 1e-30);
        if (step >= 20 && rel_f < force_tol_rel && rel_s < stress_tol_rel) {
            break;
        }

        double power = 0.0, vnorm2 = 0.0, fnorm2 = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int a = 0; a < d; ++a) {
                power += eg.F[i][a] * v_cart[i][a];
                vnorm2 += v_cart[i][a] * v_cart[i][a];
                fnorm2 += eg.F[i][a] * eg.F[i][a];
            }
        }
        for (int a = 0; a < d; ++a) {
            for (int b = 0; b < d; ++b) {
                double w = (a == b) ? 1.0 : 1.0;
                power += w * f_qe[a][b] * v_e[a][b];
                vnorm2 += w * v_e[a][b] * v_e[a][b];
                fnorm2 += w * f_qe[a][b] * f_qe[a][b];
            }
        }

        if (power > 0.0) {
            double vnorm = std::sqrt(vnorm2);
            double fnorm = std::sqrt(std::max(fnorm2, 1e-300));
            double c = alpha * (vnorm / fnorm);
            for (int i = 0; i < N; ++i)
                for (int a = 0; a < d; ++a)
                    v_cart[i][a] = (1.0 - alpha) * v_cart[i][a] + c * eg.F[i][a];
            for (int a = 0; a < d; ++a)
                for (int b = 0; b < d; ++b)
                    v_e[a][b] = (1.0 - alpha) * v_e[a][b] + c * f_qe[a][b];
            n_pos++;
            if (n_pos > N_min) {
                dt = std::min(dt * f_inc, dt_max);
                alpha *= f_alpha;
            }
        } else {
            for (int i = 0; i < N; ++i)
                for (int a = 0; a < d; ++a)
                    v_cart[i][a] = 0.0;
            for (int a = 0; a < d; ++a)
                for (int b = 0; b < d; ++b)
                    v_e[a][b] = 0.0;
            dt = std::max(dt * f_dec, dt_min);
            alpha = alpha0;
            n_pos = 0;
        }

        // Semi-implicit Euler step with step-size clamping for stability.
        double max_disp = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int a = 0; a < d; ++a) {
                v_cart[i][a] += eg.F[i][a] * dt;
                max_disp = std::max(max_disp, std::abs(v_cart[i][a] * dt));
            }
        }
        double max_de = 0.0;
        Mat3 de = Mat3::identity();
        for (int a = 0; a < d; ++a) {
            for (int b = 0; b < d; ++b) {
                v_e[a][b] += f_qe[a][b] * dt;
                double dval = v_e[a][b] * dt / strain_scale;
                max_de = std::max(max_de, std::abs(dval));
                de.m[a][b] = (a == b ? 1.0 : 0.0) + dval;
            }
        }
        double scale_step = 1.0;
        if (max_disp > 0.05 * pk.r_mean) scale_step = std::min(scale_step, 0.05 * pk.r_mean / max_disp);
        if (max_de > 0.005) scale_step = std::min(scale_step, 0.005 / max_de);
        if (scale_step < 1.0) {
            for (int a = 0; a < d; ++a)
                for (int b = 0; b < d; ++b)
                    de.m[a][b] = (a == b ? 1.0 : 0.0) + scale_step * (v_e[a][b] * dt / strain_scale);
        }

        Mat3 Hi = mat_inv(pk.H, d);
        for (int i = 0; i < N; ++i) {
            Vec3 dx;
            for (int a = 0; a < d; ++a) dx[a] = scale_step * v_cart[i][a] * dt;
            Vec3 ds = mat_vec(Hi, dx, d);
            for (int a = 0; a < d; ++a) pk.s[i][a] = wrap01(pk.s[i][a] + ds[a]);
        }

        // Apply symmetric strain deformation while guarding against extreme shear skew.
        Mat3 H_new = mat_mul(de, pk.H, d);
        if (mat_det(H_new, d) > 0.1 * pk.V_particles) {
            double diag_avg = 0.0;
            for (int a = 0; a < d; ++a) diag_avg += H_new.m[a][a];
            diag_avg /= d;
            double off_max = 0.0;
            for (int a = 0; a < d; ++a)
                for (int b = 0; b < d; ++b)
                    if (a != b) off_max = std::max(off_max, std::abs(H_new.m[a][b]));
            if (off_max < 0.12 * diag_avg) {
                pk.H = H_new;
            } else {
                // Keep isotropic part only if shear grew too large.
                double det_ratio = mat_det(H_new, d) / V;
                double s_iso = std::pow(det_ratio, 1.0 / d);
                for (int a = 0; a < d; ++a)
                    for (int b = 0; b < d; ++b)
                        pk.H.m[a][b] *= s_iso;
                for (int a = 0; a < d; ++a)
                    for (int b = 0; b < d; ++b)
                        if (a != b) v_e[a][b] = 0.0;
            }
        }

        // Keep center of mass drift bounded (optional; periodic invariant anyway).
        eg = eval_harmonic(pk, nl);
    }
    return eg;
}

Packing init_packing(int d, int N, bool bidisperse, double phi_init, uint64_t seed) {
    Packing pk;
    pk.d = d;
    pk.N = N;
    pk.bidisperse = bidisperse;
    pk.ratio = 1.4;
    pk.rad.resize(N);
    pk.V_particles = 0.0;
    double r_sum = 0.0;
    pk.r_max = 0.5;
    for (int i = 0; i < N; ++i) {
        double r = (bidisperse && (i % 2 == 1)) ? (0.5 * pk.ratio) : 0.5;
        pk.rad[i] = r;
        pk.r_max = std::max(pk.r_max, r);
        pk.V_particles += sphere_vol(r, d);
        r_sum += r;
    }
    pk.r_mean = r_sum / N;
    double V_box = pk.V_particles / phi_init;
    double L = std::pow(V_box, 1.0 / d);
    pk.H = Mat3::identity();
    for (int a = 0; a < d; ++a) pk.H.m[a][a] = L;

    Rng rng(seed);
    pk.s.resize(N);
    for (int i = 0; i < N; ++i) {
        for (int a = 0; a < d; ++a) pk.s[i][a] = rng.uniform01();
    }
    // Pre-relax overlaps with fixed-volume soft FIRE so initial state is smooth.
    NeighborList nl;
    std::vector<Vec3> v(N, Vec3{});
    double dt = 0.05;
    Mat3 Hi = mat_inv(pk.H, d);
    for (int step = 0; step < 300; ++step) {
        EnergyGrad eg = eval_harmonic(pk, nl);
        if (eg.max_overlap < 0.05) break;
        double maxf = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int a = 0; a < d; ++a) {
                v[i][a] = 0.85 * v[i][a] + eg.F[i][a] * dt;
                maxf = std::max(maxf, std::abs(v[i][a] * dt));
            }
        }
        double sc = (maxf > 0.1 * pk.r_mean) ? (0.1 * pk.r_mean / maxf) : 1.0;
        for (int i = 0; i < N; ++i) {
            Vec3 dx;
            for (int a = 0; a < d; ++a) dx[a] = sc * v[i][a] * dt;
            Vec3 ds = mat_vec(Hi, dx, d);
            for (int a = 0; a < d; ++a) pk.s[i][a] = wrap01(pk.s[i][a] + ds[a]);
        }
    }
    return pk;
}

// Local-jamming hemisphere test: returns true if unit vectors u[0..m-1] do NOT
// all lie in a closed hemisphere (i.e. 0 lies strictly inside conv(u)).
bool is_locally_jammed(const std::vector<Vec3>& u, int d) {
    const int m = static_cast<int>(u.size());
    if (m < d + 1) return false;
    const double eps = 1e-12;
    if (d == 2) {
        std::vector<double> ang(m);
        for (int i = 0; i < m; ++i) ang[i] = std::atan2(u[i][1], u[i][0]);
        std::sort(ang.begin(), ang.end());
        double max_gap = 0.0;
        for (int i = 0; i < m; ++i) {
            double nxt = (i + 1 < m) ? ang[i + 1] : (ang[0] + 2.0 * PI);
            max_gap = std::max(max_gap, nxt - ang[i]);
        }
        return max_gap < PI - eps;
    }
    // d == 3: test separating planes through origin spanned by any two contacts (a, b).
    for (int a = 0; a < m; ++a) {
        for (int b = a + 1; b < m; ++b) {
            double nx = u[a][1] * u[b][2] - u[a][2] * u[b][1];
            double ny = u[a][2] * u[b][0] - u[a][0] * u[b][2];
            double nz = u[a][0] * u[b][1] - u[a][1] * u[b][0];
            double nn = std::sqrt(nx * nx + ny * ny + nz * nz);
            if (nn < 1e-12) continue;
            nx /= nn; ny /= nn; nz /= nn;
            bool all_pos = true, all_neg = true;
            for (int c = 0; c < m; ++c) {
                if (c == a || c == b) continue;
                double dot = nx * u[c][0] + ny * u[c][1] + nz * u[c][2];
                if (dot < -eps) all_pos = false;
                if (dot >  eps) all_neg = false;
                if (!all_pos && !all_neg) break;
            }
            if (all_pos || all_neg) return false;
        }
    }
    return true;
}

struct BackboneResult {
    std::vector<int> is_backbone; // 1 = backbone, 0 = rattler
    int N_b = 0;
    int Z_b = 0;
};

// Iteratively remove rattlers under contact gap tolerance x_tol: r_ij / (r_i+r_j) - 1 <= x_tol.
BackboneResult find_backbone(const Packing& pk, double x_tol) {
    const int d = pk.d;
    const int N = pk.N;
    const double rcut = 2.0 * pk.r_max * (1.0 + x_tol) * 1.0001;
    NeighborList nl;
    build_cells(pk.s, pk.H, d, rcut, nl);

    std::vector<std::vector<std::pair<int, Vec3>>> adj(N);
    auto add_edge = [&](int i, int j) {
        Vec3 ds;
        for (int a = 0; a < d; ++a) ds[a] = wrap_half(pk.s[i][a] - pk.s[j][a]);
        Vec3 dr = mat_vec(pk.H, ds, d);
        double r2 = 0.0;
        for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
        double sig = pk.rad[i] + pk.rad[j];
        double thresh = sig * (1.0 + x_tol);
        if (r2 > thresh * thresh) return;
        double r = std::sqrt(std::max(r2, 1e-30));
        Vec3 u;
        for (int a = 0; a < d; ++a) u[a] = dr[a] / r;
        Vec3 mu;
        for (int a = 0; a < d; ++a) mu[a] = -u[a];
        adj[i].push_back({j, mu});
        adj[j].push_back({i, u});
    };

    if (!nl.use_cells) {
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j)
                add_edge(i, j);
    } else if (d == 2) {
        const int nx = nl.nc[0], ny = nl.nc[1];
        for (int cx = 0; cx < nx; ++cx)
            for (int cy = 0; cy < ny; ++cy) {
                int c1 = cx * ny + cy;
                for (int i = nl.head[c1]; i != -1; i = nl.next[i])
                    for (int ox = -1; ox <= 1; ++ox) {
                        int qx = (cx + ox + nx) % nx;
                        for (int oy = -1; oy <= 1; ++oy) {
                            int qy = (cy + oy + ny) % ny;
                            int c2 = qx * ny + qy;
                            if (c2 < c1) continue;
                            for (int j = nl.head[c2]; j != -1; j = nl.next[j]) {
                                if (c2 == c1 && j <= i) continue;
                                add_edge(i, j);
                            }
                        }
                    }
            }
    } else {
        const int nx = nl.nc[0], ny = nl.nc[1], nz = nl.nc[2];
        for (int cx = 0; cx < nx; ++cx)
            for (int cy = 0; cy < ny; ++cy)
                for (int cz = 0; cz < nz; ++cz) {
                    int c1 = (cx * ny + cy) * nz + cz;
                    for (int i = nl.head[c1]; i != -1; i = nl.next[i])
                        for (int ox = -1; ox <= 1; ++ox) {
                            int qx = (cx + ox + nx) % nx;
                            for (int oy = -1; oy <= 1; ++oy) {
                                int qy = (cy + oy + ny) % ny;
                                for (int oz = -1; oz <= 1; ++oz) {
                                    int qz = (cz + oz + nz) % nz;
                                    int c2 = (qx * ny + qy) * nz + qz;
                                    if (c2 < c1) continue;
                                    for (int j = nl.head[c2]; j != -1; j = nl.next[j]) {
                                        if (c2 == c1 && j <= i) continue;
                                        add_edge(i, j);
                                    }
                                }
                            }
                        }
                }
    }

    BackboneResult br;
    br.is_backbone.assign(N, 1);
    bool changed = true;
    std::vector<Vec3> ulist;
    while (changed) {
        changed = false;
        for (int i = 0; i < N; ++i) {
            if (!br.is_backbone[i]) continue;
            ulist.clear();
            for (const auto& pr : adj[i]) {
                if (br.is_backbone[pr.first]) ulist.push_back(pr.second);
            }
            if (!is_locally_jammed(ulist, d)) {
                br.is_backbone[i] = 0;
                changed = true;
            }
        }
    }
    int deg_sum = 0;
    for (int i = 0; i < N; ++i) {
        if (!br.is_backbone[i]) continue;
        br.N_b++;
        for (const auto& pr : adj[i])
            if (br.is_backbone[pr.first]) deg_sum++;
    }
    br.Z_b = deg_sum / 2;
    return br;
}

// Hard-sphere Metropolis MC moves at fixed reduced box H (used for phi < phi_J scan).
double relax_hs_mc(Packing& pk, int sweeps, uint64_t seed) {
    const int d = pk.d;
    const int N = pk.N;
    Rng rng(seed);
    double step = 0.04 * pk.r_mean;
    Mat3 Hi = mat_inv(pk.H, d);
    // Use direct neighbor check for modest N (scan runs at N=512).
    auto overlaps = [&](int i, const Vec3& s_cand) {
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            Vec3 ds;
            for (int a = 0; a < d; ++a) ds[a] = wrap_half(s_cand[a] - pk.s[j][a]);
            Vec3 dr = mat_vec(pk.H, ds, d);
            double r2 = 0.0;
            for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            double sig = pk.rad[i] + pk.rad[j];
            if (r2 < sig * sig) return true;
        }
        return false;
    };
    int acc = 0, tot = 0;
    for (int sw = 0; sw < sweeps; ++sw) {
        int sw_acc = 0;
        for (int m = 0; m < N; ++m) {
            int i = static_cast<int>(rng.next_u64() % static_cast<uint64_t>(N));
            Vec3 dx;
            for (int a = 0; a < d; ++a) dx[a] = rng.uniform(-step, step);
            Vec3 ds = mat_vec(Hi, dx, d);
            Vec3 sc;
            for (int a = 0; a < d; ++a) sc[a] = wrap01(pk.s[i][a] + ds[a]);
            if (!overlaps(i, sc)) {
                pk.s[i] = sc;
                sw_acc++;
            }
            tot++;
        }
        acc += sw_acc;
        double rate = static_cast<double>(sw_acc) / N;
        if (rate > 0.55) step *= 1.15;
        else if (rate < 0.25) step *= 0.85;
        step = std::min(step, 0.5 * pk.r_mean);
    }
    return static_cast<double>(acc) / std::max(tot, 1);
}

// Compute bond-orientational order metric: global |psi_6| (2D) or local mean Q6 (3D).
double compute_order_metric(const Packing& pk) {
    const int d = pk.d;
    const int N = pk.N;
    const double cutoff = 2.0 * pk.r_max * 1.25;
    if (d == 2) {
        double re_tot = 0.0, im_tot = 0.0;
        int cnt = 0;
        for (int i = 0; i < N; ++i) {
            double re = 0.0, im = 0.0;
            int nb = 0;
            for (int j = 0; j < N; ++j) {
                if (i == j) continue;
                Vec3 ds;
                for (int a = 0; a < 2; ++a) ds[a] = wrap_half(pk.s[j][a] - pk.s[i][a]);
                Vec3 dr = mat_vec(pk.H, ds, 2);
                double r = std::sqrt(dr[0] * dr[0] + dr[1] * dr[1]);
                double sig = pk.rad[i] + pk.rad[j];
                if (r < 1.3 * sig) {
                    double th = std::atan2(dr[1], dr[0]);
                    re += std::cos(6.0 * th);
                    im += std::sin(6.0 * th);
                    nb++;
                }
            }
            if (nb > 0) {
                re_tot += re / nb;
                im_tot += im / nb;
                cnt++;
            }
        }
        return (cnt > 0) ? std::hypot(re_tot / cnt, im_tot / cnt) : 0.0;
    } else {
        // Global Steinhardt Q6 using exact associated Legendre polynomials P_6^m(x).
        // P_6^m(x) with norm sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!).
        auto p6m_norm = [](int m, double z, double sinth) -> double {
            double z2 = z * z, z4 = z2 * z2, z6 = z4 * z2;
            double s = sinth;
            double val = 0.0;
            switch (m) {
                case 0: val = (231.0 * z6 - 315.0 * z4 + 105.0 * z2 - 5.0) / 16.0; break;
                case 1: val = -21.0 * s * z * (33.0 * z4 - 30.0 * z2 + 5.0) / 8.0; break;
                case 2: val = 105.0 * s * s * (33.0 * z4 - 18.0 * z2 + 1.0) / 8.0; break;
                case 3: val = -315.0 * s * s * s * z * (11.0 * z2 - 3.0) / 2.0; break;
                case 4: val = 945.0 * s * s * s * s * (11.0 * z2 - 1.0) / 2.0; break;
                case 5: val = -10395.0 * s * s * s * s * s * z; break;
                case 6: val = 10395.0 * s * s * s * s * s * s; break;
                default: val = 0.0; break;
            }
            static const double fact[13] = {
                1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600
            };
            double norm = std::sqrt((13.0 / (4.0 * PI)) * fact[6 - m] / fact[6 + m]);
            return norm * val;
        };
        double qre[7] = {}, qim[7] = {};
        int bonds = 0;
        double cut2 = cutoff * cutoff;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                Vec3 ds;
                for (int a = 0; a < 3; ++a) ds[a] = wrap_half(pk.s[j][a] - pk.s[i][a]);
                Vec3 dr = mat_vec(pk.H, ds, 3);
                double r2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
                if (r2 > cut2 || r2 < 1e-24) continue;
                double r = std::sqrt(r2);
                double z = dr[2] / r;
                double sinth = std::sqrt(std::max(0.0, 1.0 - z * z));
                double phi = std::atan2(dr[1], dr[0]);
                for (int m = 0; m <= 6; ++m) {
                    double p = p6m_norm(m, z, sinth);
                    qre[m] += p * std::cos(m * phi);
                    qim[m] += p * std::sin(m * phi);
                }
                bonds++;
            }
        }
        if (bonds == 0) return 0.0;
        double q2 = (qre[0] * qre[0] + qim[0] * qim[0]);
        for (int m = 1; m <= 6; ++m) q2 += 2.0 * (qre[m] * qre[m] + qim[m] * qim[m]);
        q2 /= (static_cast<double>(bonds) * bonds);
        return std::sqrt((4.0 * PI / 13.0) * q2);
    }
}

struct KBin {
    double k_sum = 0.0;
    double Stot_sum = 0.0;
    double SBB_sum = 0.0;
    double SRR_sum = 0.0;
    double SBR_sum = 0.0;
    double chiV_sum = 0.0;
    int count = 0;
};

struct SpecStats {
    std::vector<KBin> bins;
    double max_decomp_err = 0.0;
    double min_psd_det = 0.0;
    double S_peak = 0.0;
    double k_peak = 0.0;
    int n_kvecs = 0;
};

// Exact integer-wavevector structure factor decomposition and spectral density.
SpecStats compute_spectra(const Packing& pk, const std::vector<int>& is_bb,
                          int n_small_max, double kD_max, int n_bins) {
    const int d = pk.d;
    const int N = pk.N;
    const double D = 2.0 * pk.r_mean;
    const double V = mat_det(pk.H, d);
    // Reciprocal lattice B = 2*pi * (H^{-1})^T, so k = B * n => k . r = 2*pi * (n . s)!
    Mat3 Hi = mat_inv(pk.H, d);
    Mat3 B;
    for (int a = 0; a < d; ++a)
        for (int b = 0; b < d; ++b)
            B.m[a][b] = 2.0 * PI * Hi.m[b][a];

    int NB = 0, NR = 0;
    for (int i = 0; i < N; ++i) {
        if (is_bb[i]) NB++; else NR++;
    }
    double p = static_cast<double>(NR) / N;

    std::vector<Vec3> kvecs;
    std::vector<double> kmags;
    const double k_max = kD_max * (2.0 * PI / D);
    const double k_small = (d == 2 ? 0.55 : 0.65) * (2.0 * PI / D);
    int n_lim = 0;
    Vec3 h = box_heights(pk.H, d);
    double hmax = h[0];
    for (int a = 1; a < d; ++a) hmax = std::max(hmax, h[a]);
    n_lim = std::min(n_small_max, static_cast<int>(std::ceil(k_max * hmax / (2.0 * PI))) + 1);
    Rng thin_rng(0xC0FFEE1329ULL + static_cast<uint64_t>(N * 17 + d));

    if (d == 2) {
        for (int nx = 0; nx <= n_lim; ++nx) {
            for (int ny = (nx == 0 ? 1 : -n_lim); ny <= n_lim; ++ny) {
                Vec3 nv; nv[0] = nx; nv[1] = ny;
                Vec3 kv = mat_vec(B, nv, 2);
                double km = std::hypot(kv[0], kv[1]);
                if (km > k_max) continue;
                if (km > k_small && thin_rng.uniform01() > 0.25) continue;
                kvecs.push_back(nv);
                kmags.push_back(km);
            }
        }
    } else {
        for (int nx = 0; nx <= n_lim; ++nx) {
            int ny0 = (nx == 0 ? 0 : -n_lim);
            for (int ny = ny0; ny <= n_lim; ++ny) {
                int nz0 = (nx == 0 && ny == 0 ? 1 : -n_lim);
                for (int nz = nz0; nz <= n_lim; ++nz) {
                    Vec3 nv; nv[0] = nx; nv[1] = ny; nv[2] = nz;
                    Vec3 kv = mat_vec(B, nv, 3);
                    double km = std::sqrt(kv[0] * kv[0] + kv[1] * kv[1] + kv[2] * kv[2]);
                    if (km > k_max) continue;
                    // Keep ALL small-k vectors; thin large-k shells deterministically for speed.
                    double keep = 1.0;
                    if (km > k_small) {
                        double shell_est = 4.0 * PI * (km * hmax / (2.0 * PI)) * (km * hmax / (2.0 * PI));
                        keep = std::min(1.0, 28.0 / std::max(shell_est, 1.0));
                    }
                    if (keep < 1.0 && thin_rng.uniform01() > keep) continue;
                    kvecs.push_back(nv);
                    kmags.push_back(km);
                }
            }
        }
    }

    // Log-spaced bins from k_min to k_max.
    double k_min = *std::min_element(kmags.begin(), kmags.end());
    double lk_min = std::log(k_min * 0.999);
    double lk_max = std::log(k_max * 1.001);
    SpecStats st;
    st.bins.resize(n_bins);
    st.n_kvecs = static_cast<int>(kvecs.size());
    st.min_psd_det = std::numeric_limits<double>::infinity();

    std::vector<double> m_unique;
    for (int i = 0; i < N; ++i) {
        bool found = false;
        for (double r : m_unique) if (std::abs(r - pk.rad[i]) < 1e-14) { found = true; break; }
        if (!found) m_unique.push_back(pk.rad[i]);
    }
    std::vector<int> sp_idx(N, 0);
    for (int i = 0; i < N; ++i)
        for (size_t u = 0; u < m_unique.size(); ++u)
            if (std::abs(pk.rad[i] - m_unique[u]) < 1e-14) sp_idx[i] = static_cast<int>(u);

    std::vector<double> ff(m_unique.size());
    for (size_t qi = 0; qi < kvecs.size(); ++qi) {
        const Vec3& nv = kvecs[qi];
        const double km = kmags[qi];
        for (size_t u = 0; u < m_unique.size(); ++u) ff[u] = form_factor(km, m_unique[u], d);

        double reB = 0.0, imB = 0.0, reR = 0.0, imR = 0.0, reM = 0.0, imM = 0.0;
        for (int i = 0; i < N; ++i) {
            double dot = 0.0;
            for (int a = 0; a < d; ++a) dot += nv[a] * pk.s[i][a];
            double ang = -2.0 * PI * dot;
            double cs = std::cos(ang), sn = std::sin(ang);
            if (is_bb[i]) { reB += cs; imB += sn; }
            else          { reR += cs; imR += sn; }
            double w = ff[sp_idx[i]];
            reM += w * cs; imM += w * sn;
        }
        double reT = reB + reR, imT = imB + imR;
        double Stot = (reT * reT + imT * imT) / N;
        double SBB = (NB > 0) ? (reB * reB + imB * imB) / NB : 0.0;
        double SRR = (NR > 0) ? (reR * reR + imR * imR) / NR : 0.0;
        double SBR = (NB > 0 && NR > 0)
                   ? (reB * reR + imB * imR) / std::sqrt(static_cast<double>(NB) * NR)
                   : 0.0;
        double chiV = (reM * reM + imM * imM) / V;

        if (NR > 0 && NB > 0) {
            double rhs = (1.0 - p) * SBB + p * SRR + 2.0 * std::sqrt(p * (1.0 - p)) * SBR;
            st.max_decomp_err = std::max(st.max_decomp_err, std::abs(Stot - rhs));
            double det_m = SBB * SRR - SBR * SBR;
            st.min_psd_det = std::min(st.min_psd_det, det_m);
        }

        int bi = static_cast<int>((std::log(km) - lk_min) / (lk_max - lk_min) * n_bins);
        if (bi < 0) bi = 0;
        if (bi >= n_bins) bi = n_bins - 1;
        KBin& b = st.bins[bi];
        b.k_sum += km;
        b.Stot_sum += Stot;
        b.SBB_sum += SBB;
        b.SRR_sum += SRR;
        b.SBR_sum += SBR;
        b.chiV_sum += chiV;
        b.count++;
    }
    if (!std::isfinite(st.min_psd_det)) st.min_psd_det = 0.0;
    for (const auto& b : st.bins) {
        if (b.count == 0) continue;
        double savg = b.Stot_sum / b.count;
        if (savg > st.S_peak) {
            st.S_peak = savg;
            st.k_peak = b.k_sum / b.count;
        }
    }
    return st;
}

struct WinBin {
    double R = 0.0;
    double mean_tot = 0.0, var_tot = 0.0;
    double var_bb = 0.0, var_rr = 0.0, cov_br = 0.0;
};

// Direct real-space spherical-window local number variance decomposition.
std::vector<WinBin> compute_number_variance(const Packing& pk, const std::vector<int>& is_bb,
                                            int n_win, int n_radii, uint64_t seed) {
    const int d = pk.d;
    const int N = pk.N;
    const double D = 2.0 * pk.r_mean;
    double hmin = min_height(pk.H, d);
    double R_min = 0.6 * D;
    double R_max = 0.36 * hmin;
    if (R_max <= R_min) R_max = R_min * 1.5;

    std::vector<double> R2(n_radii);
    std::vector<WinBin> wb(n_radii);
    for (int ri = 0; ri < n_radii; ++ri) {
        double t = (n_radii > 1) ? static_cast<double>(ri) / (n_radii - 1) : 0.0;
        double R = R_min * std::pow(R_max / R_min, t);
        wb[ri].R = R;
        R2[ri] = R * R;
    }

    Rng rng(seed);
    std::vector<double> sumB(n_radii, 0.0), sumR(n_radii, 0.0);
    std::vector<double> sumBB(n_radii, 0.0), sumRR(n_radii, 0.0), sumBR(n_radii, 0.0);
    std::vector<int> cB(n_radii), cR(n_radii);

    for (int w = 0; w < n_win; ++w) {
        Vec3 sc;
        for (int a = 0; a < d; ++a) sc[a] = rng.uniform01();
        std::fill(cB.begin(), cB.end(), 0);
        std::fill(cR.begin(), cR.end(), 0);
        for (int i = 0; i < N; ++i) {
            Vec3 ds;
            for (int a = 0; a < d; ++a) ds[a] = wrap_half(pk.s[i][a] - sc[a]);
            Vec3 dr = mat_vec(pk.H, ds, d);
            double r2 = 0.0;
            for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
            if (r2 > R2[n_radii - 1]) continue;
            // Binary search smallest radius containing particle i.
            int lo = static_cast<int>(std::lower_bound(R2.begin(), R2.end(), r2) - R2.begin());
            if (is_bb[i]) {
                for (int ri = lo; ri < n_radii; ++ri) cB[ri]++;
            } else {
                for (int ri = lo; ri < n_radii; ++ri) cR[ri]++;
            }
        }
        for (int ri = 0; ri < n_radii; ++ri) {
            double b = cB[ri], r = cR[ri];
            sumB[ri] += b; sumR[ri] += r;
            sumBB[ri] += b * b; sumRR[ri] += r * r; sumBR[ri] += b * r;
        }
    }
    for (int ri = 0; ri < n_radii; ++ri) {
        double mB = sumB[ri] / n_win;
        double mR = sumR[ri] / n_win;
        wb[ri].mean_tot = mB + mR;
        wb[ri].var_bb = std::max(0.0, sumBB[ri] / n_win - mB * mB);
        wb[ri].var_rr = std::max(0.0, sumRR[ri] / n_win - mR * mR);
        wb[ri].cov_br = sumBR[ri] / n_win - mB * mR;
        wb[ri].var_tot = std::max(0.0, wb[ri].var_bb + wb[ri].var_rr + 2.0 * wb[ri].cov_br);
    }
    return wb;
}

// Compute pair correlation g2(r).
std::vector<std::pair<double, double>> compute_g2(const Packing& pk, int n_bins, double rD_max) {
    const int d = pk.d;
    const int N = pk.N;
    const double D = 2.0 * pk.r_mean;
    const double V = mat_det(pk.H, d);
    const double rho = N / V;
    const double r_max = std::min(rD_max * D, 0.45 * min_height(pk.H, d));
    const double dr_bin = r_max / n_bins;
    std::vector<double> hist(n_bins, 0.0);
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            Vec3 ds;
            for (int a = 0; a < d; ++a) ds[a] = wrap_half(pk.s[i][a] - pk.s[j][a]);
            Vec3 dv = mat_vec(pk.H, ds, d);
            double r2 = 0.0;
            for (int a = 0; a < d; ++a) r2 += dv[a] * dv[a];
            if (r2 >= r_max * r_max) continue;
            int bi = static_cast<int>(std::sqrt(r2) / dr_bin);
            if (bi >= 0 && bi < n_bins) hist[bi] += 2.0;
        }
    }
    std::vector<std::pair<double, double>> res;
    res.reserve(n_bins);
    for (int bi = 0; bi < n_bins; ++bi) {
        double r0 = bi * dr_bin;
        double r1 = (bi + 1) * dr_bin;
        double vshell = sphere_vol(r1, d) - sphere_vol(r0, d);
        double g = hist[bi] / (N * rho * vshell);
        res.push_back({(r0 + 0.5 * dr_bin) / D, g});
    }
    return res;
}

void write_config_json(const std::string& path, const Packing& pk,
                       const std::vector<int>& is_bb, double P_target, double phi,
                       const EnergyGrad& eg, double x_tol_export) {
    std::ofstream out(path);
    out << std::setprecision(16);
    out << "{\n";
    out << "  \"d\": " << pk.d << ",\n";
    out << "  \"N\": " << pk.N << ",\n";
    out << "  \"phi\": " << phi << ",\n";
    out << "  \"P_target\": " << P_target << ",\n";
    out << "  \"P_actual\": " << eg.P << ",\n";
    out << "  \"shear_rms\": " << eg.shear_rms << ",\n";
    out << "  \"x_tol_export\": " << x_tol_export << ",\n";
    out << "  \"H\": [";
    for (int a = 0; a < pk.d; ++a) {
        out << (a ? ", " : "") << "[";
        for (int b = 0; b < pk.d; ++b) out << (b ? ", " : "") << pk.H.m[a][b];
        out << "]";
    }
    out << "],\n";
    out << "  \"rad\": [";
    for (int i = 0; i < pk.N; ++i) out << (i ? ", " : "") << pk.rad[i];
    out << "],\n";
    out << "  \"is_bb\": [";
    for (int i = 0; i < pk.N; ++i) out << (i ? ", " : "") << is_bb[i];
    out << "],\n";
    out << "  \"s\": [";
    for (int i = 0; i < pk.N; ++i) {
        out << (i ? ", " : "") << "[";
        for (int a = 0; a < pk.d; ++a) out << (a ? ", " : "") << pk.s[i][a];
        out << "]";
    }
    out << "]\n}\n";
}

void run_benchmark_1d(int N, uint64_t seed) {
    Rng rng(seed);
    auto eval_1d = [&](const std::vector<double>& x, double L, const char* label) {
        int M = static_cast<int>(x.size());
        std::vector<std::pair<double, double>> sk;
        int nmax = std::min(M / 2, 120);
        for (int n = 1; n <= nmax; ++n) {
            double k = 2.0 * PI * n / L;
            double re = 0.0, im = 0.0;
            for (int j = 0; j < M; ++j) {
                double ang = -k * x[j];
                re += std::cos(ang);
                im += std::sin(ang);
            }
            sk.push_back({k, (re * re + im * im) / M});
        }
        std::cout << "    \"" << label << "\": {\"M\": " << M << ", \"L\": " << L << ", \"S\": [";
        for (size_t i = 0; i < sk.size(); ++i)
            std::cout << (i ? ", " : "") << "[" << sk[i].first << ", " << sk[i].second << "]";
        std::cout << "]}";
    };

    std::cout << std::setprecision(12) << "{\n  \"N\": " << N << ",\n  \"seed\": " << seed << ",\n  \"cases\": {\n";
    // Case 1: Gaussian perturbed 1D lattice, sigma = 0.12 => S(k) = 1 - exp(-sigma^2 k^2) (alpha=2, Class I).
    {
        std::vector<double> x(N);
        for (int i = 0; i < N; ++i) x[i] = i + 0.12 * rng.normal01();
        eval_1d(x, static_cast<double>(N), "gaussian_perturbed_a2");
        std::cout << ",\n";
    }
    // Case 2: Cauchy perturbed 1D lattice, gamma = 0.08 => S(k) = 1 - exp(-2 gamma |k|) (alpha=1, Class II!).
    {
        std::vector<double> x(N);
        for (int i = 0; i < N; ++i) {
            double u = rng.uniform(-0.5 + 1e-12, 0.5 - 1e-12);
            double c = 0.08 * std::tan(PI * u);
            // Wrap into [0, N) to prevent numerical phase precision loss.
            x[i] = std::fmod(std::fmod(i + c, static_cast<double>(N)) + N, static_cast<double>(N));
        }
        eval_1d(x, static_cast<double>(N), "cauchy_perturbed_a1");
        std::cout << ",\n";
    }
    // Case 3: Randomly vacated 1D lattice, p = 0.25 => S(k) = p = 0.25 for all 0 < k < 2pi (non-HU).
    {
        std::vector<double> x;
        for (int i = 0; i < N; ++i)
            if (rng.uniform01() >= 0.25) x.push_back(static_cast<double>(i));
        eval_1d(x, static_cast<double>(N), "vacated_lattice_p025");
        std::cout << "\n";
    }
    std::cout << "  }\n}\n";
}

struct XtolK0Entry {
    double x_tol = 0.0;
    int N_b = 0;
    int N_r = 0;
    int Z_b = 0;
    int delta_Z = 0;
    double S_tot = 0.0;
    double S_BB = 0.0;
    double S_RR = 0.0;
    double S_BR = 0.0;
    double r_BR = 0.0;
};

// Evaluate exact single-wavevector 2x2 decomposition at integer reciprocal index nvec.
XtolK0Entry eval_at_kvec(const Packing& pk, const int nvec[3], double x_tol) {
    const int d = pk.d;
    const int N = pk.N;
    BackboneResult br = find_backbone(pk, x_tol);
    int NB = br.N_b;
    int NR = N - NB;
    int Z_iso = d * (NB - 1) + d * (d + 1) / 2;
    double reB = 0.0, imB = 0.0, reR = 0.0, imR = 0.0;
    for (int i = 0; i < N; ++i) {
        double dot = 0.0;
        for (int a = 0; a < d; ++a) dot += nvec[a] * pk.s[i][a];
        double ang = -2.0 * PI * dot;
        double cs = std::cos(ang), sn = std::sin(ang);
        if (br.is_backbone[i]) { reB += cs; imB += sn; }
        else                   { reR += cs; imR += sn; }
    }
    double reT = reB + reR, imT = imB + imR;
    XtolK0Entry e;
    e.x_tol = x_tol;
    e.N_b = NB;
    e.N_r = NR;
    e.Z_b = br.Z_b;
    e.delta_Z = br.Z_b - Z_iso;
    e.S_tot = (reT * reT + imT * imT) / N;
    e.S_BB = (NB > 0) ? (reB * reB + imB * imB) / NB : 0.0;
    e.S_RR = (NR > 0) ? (reR * reR + imR * imR) / NR : 0.0;
    e.S_BR = (NB > 0 && NR > 0)
           ? (reB * reR + imB * imR) / std::sqrt(static_cast<double>(NB) * NR)
           : 0.0;
    double denom = std::sqrt(std::max(e.S_BB * e.S_RR, 0.0));
    e.r_BR = (denom > 1e-12) ? (e.S_BR / denom) : 0.0;
    return e;
}

void emit_result_json(const Packing& pk, const EnergyGrad& eg,
                      const std::vector<double>& x_tols,
                      const std::vector<std::pair<double, int>>& nb_curve,
                      const std::vector<XtolK0Entry>& xtol_k0,
                      const BackboneResult& br_ref, double x_tol_ref,
                      const SpecStats& sp, const std::vector<WinBin>& wb,
                      const std::vector<std::pair<double, double>>& g2,
                      double order_metric, double phi, double phi_frac,
                      double mc_acc, uint64_t seed, double P_final) {
    const int d = pk.d;
    const int N = pk.N;
    const double D = 2.0 * pk.r_mean;
    const double V = mat_det(pk.H, d);
    const double hmin = min_height(pk.H, d);
    const ShortestVec lam1 = shortest_lattice_vec(pk.H, d, 3);
    const Mat3 B = reciprocal_basis(pk.H, d);
    const ShortestVec kmin = shortest_lattice_vec(B, d, 3);
    const double k_cubic = 2.0 * PI / std::pow(V, 1.0 / d);
    const int Z_iso = d * (br_ref.N_b - 1) + d * (d + 1) / 2;
    const double phi_R = static_cast<double>(N - br_ref.N_b) / N;

    std::cout << std::setprecision(12) << "{\n";
    std::cout << "  \"d\": " << d << ", \"N\": " << N
              << ", \"bidisperse\": " << (pk.bidisperse ? "true" : "false")
              << ", \"seed\": " << seed
              << ", \"phi\": " << phi
              << ", \"phi_frac\": " << phi_frac
              << ", \"mc_acc\": " << mc_acc
              << ", \"D_mean\": " << D
              << ", \"V\": " << V
              << ", \"rho\": " << (N / V)
              << ", \"h_min\": " << hmin
              << ", \"lambda_1_L\": " << lam1.norm
              << ", \"k_min_H\": " << kmin.norm
              << ", \"k_cubic_eff\": " << k_cubic
              << ", \"k_min_nvec\": [" << kmin.n[0] << ", " << kmin.n[1] << (d == 3 ? (std::string(", ") + std::to_string(kmin.n[2])) : "") << "]"
              << ", \"R_alpha2_bound_F\": " << (0.25 * hmin)
              << ", \"R_alpha2_disjoint\": " << (0.25 * lam1.norm)
              << ", \"R_max_used\": " << (0.36 * hmin)
              << ", \"R_win_inside_F\": " << (0.50 * hmin)
              << ", \"P_target\": " << P_final
              << ", \"P_actual\": " << eg.P
              << ", \"shear_rms\": " << eg.shear_rms
              << ", \"shear_over_P\": " << (eg.shear_rms / std::max(eg.P, 1e-30))
              << ", \"max_force_rel\": " << (eg.max_force / std::max(std::max(eg.mean_contact_force, eg.P * D), 1e-30))
              << ", \"max_overlap\": " << eg.max_overlap
              << ", \"contacts_active\": " << eg.contacts
              << ", \"x_tol_ref\": " << x_tol_ref
              << ", \"N_b\": " << br_ref.N_b
              << ", \"N_r\": " << (N - br_ref.N_b)
              << ", \"phi_R\": " << phi_R
              << ", \"Z_b\": " << br_ref.Z_b
              << ", \"Z_iso\": " << Z_iso
              << ", \"delta_Z\": " << (br_ref.Z_b - Z_iso)
              << ", \"z_b_mean\": " << (br_ref.N_b > 0 ? 2.0 * br_ref.Z_b / br_ref.N_b : 0.0)
              << ", \"order_metric\": " << order_metric
              << ", \"n_kvecs\": " << sp.n_kvecs
              << ", \"max_decomp_err\": " << sp.max_decomp_err
              << ", \"min_psd_det\": " << sp.min_psd_det
              << ", \"S_peak\": " << sp.S_peak
              << ", \"k_peak_scaled\": " << (sp.k_peak * D / (2.0 * PI))
              << ",\n";

    std::cout << "  \"xtol_k0_sweep\": [";
    for (size_t i = 0; i < xtol_k0.size(); ++i) {
        const auto& e = xtol_k0[i];
        std::cout << (i ? ", " : "")
                  << "[" << e.x_tol << ", " << e.N_b << ", " << e.N_r << ", "
                  << e.Z_b << ", " << e.delta_Z << ", "
                  << e.S_tot << ", " << e.S_BB << ", " << e.S_RR << ", "
                  << e.S_BR << ", " << e.r_BR << "]";
    }
    std::cout << "],\n";

    std::cout << "  \"nb_curve\": [";
    for (size_t i = 0; i < nb_curve.size(); ++i) {
        std::cout << (i ? ", " : "") << "[" << nb_curve[i].first << ", "
                  << static_cast<double>(nb_curve[i].second) / N << "]";
    }
    std::cout << "],\n";
    (void)x_tols;

    std::cout << "  \"spectra\": [";
    bool first = true;
    for (const auto& b : sp.bins) {
        if (b.count == 0) continue;
        double km = b.k_sum / b.count;
        std::cout << (first ? "" : ", ")
                  << "[" << (km * D / (2.0 * PI))
                  << ", " << (b.Stot_sum / b.count)
                  << ", " << (b.SBB_sum / b.count)
                  << ", " << (b.SRR_sum / b.count)
                  << ", " << (b.SBR_sum / b.count)
                  << ", " << (b.chiV_sum / b.count)
                  << ", " << b.count << "]";
        first = false;
    }
    std::cout << "],\n";

    std::cout << "  \"win_var\": [";
    for (size_t i = 0; i < wb.size(); ++i) {
        std::cout << (i ? ", " : "")
                  << "[" << (wb[i].R / D)
                  << ", " << wb[i].mean_tot
                  << ", " << wb[i].var_tot
                  << ", " << wb[i].var_bb
                  << ", " << wb[i].var_rr
                  << ", " << wb[i].cov_br << "]";
    }
    std::cout << "],\n";

    std::cout << "  \"g2\": [";
    for (size_t i = 0; i < g2.size(); ++i) {
        std::cout << (i ? ", " : "") << "[" << g2[i].first << ", " << g2[i].second << "]";
    }
    std::cout << "]\n}\n";
}

} // namespace

int main(int argc, char** argv) {
    int d = 3;
    int N = 256;
    bool bidisperse = false;
    bool allow_shear = true;
    bool benchmark_1d = false;
    uint64_t seed = 1;
    double P_final = 1e-8;
    double phi_frac = 1.0;
    double fluid_phi = -1.0;
    int mc_sweeps = 1200;
    int n_win = 15000;
    int max_steps_stage = 12000;
    std::string export_cfg = "";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&]() -> std::string {
            if (i + 1 >= argc) { std::cerr << "Missing value for " << a << "\n"; std::exit(2); }
            return argv[++i];
        };
        if (a == "--d") d = std::stoi(need());
        else if (a == "--N") N = std::stoi(need());
        else if (a == "--bidisperse") bidisperse = (std::stoi(need()) != 0);
        else if (a == "--shear") allow_shear = (std::stoi(need()) != 0);
        else if (a == "--seed") seed = std::stoull(need());
        else if (a == "--p-final") P_final = std::stod(need());
        else if (a == "--phi-frac") phi_frac = std::stod(need());
        else if (a == "--fluid-phi") fluid_phi = std::stod(need());
        else if (a == "--mc-sweeps") mc_sweeps = std::stoi(need());
        else if (a == "--n-win") n_win = std::stoi(need());
        else if (a == "--max-steps") max_steps_stage = std::stoi(need());
        else if (a == "--export-cfg") export_cfg = need();
        else if (a == "--benchmark-1d") benchmark_1d = true;
        else { std::cerr << "Unknown arg: " << a << "\n"; return 2; }
    }

    if (benchmark_1d) {
        run_benchmark_1d(N, seed);
        return 0;
    }
    if (d != 2 && d != 3) {
        std::cerr << "Only d=2 or d=3 supported\n";
        return 2;
    }

    if (fluid_phi > 0.0) {
        // Strictly overlap-free equilibrium hard-sphere fluid:
        // 1) Start from exact FCC lattice at phi_start = min(fluid_phi, 0.25) (zero overlaps identically).
        // 2) Melt completely with MC sweeps.
        // 3) Gently compress in <= 12 steps to fluid_phi with overlap-free MC relaxation.
        Packing pk;
        pk.d = d; pk.N = N; pk.bidisperse = bidisperse; pk.ratio = 1.4;
        pk.rad.assign(N, 0.5); pk.r_max = 0.5; pk.r_mean = 0.5;
        pk.V_particles = N * sphere_vol(0.5, d);
        double phi_cur = std::min(fluid_phi, 0.35);
        double L = std::pow(pk.V_particles / phi_cur, 1.0 / d);
        pk.H = Mat3::identity();
        for (int a = 0; a < d; ++a) pk.H.m[a][a] = L;
        pk.s.resize(N);
        int nc = 1;
        while (4 * nc * nc * nc < N) nc++;
        const double basis[4][3] = {{0,0,0},{0.5,0.5,0},{0.5,0,0.5},{0,0.5,0.5}};
        int idx = 0;
        for (int ix = 0; ix < nc && idx < N; ++ix)
            for (int iy = 0; iy < nc && idx < N; ++iy)
                for (int iz = 0; iz < nc && idx < N; ++iz)
                    for (int b = 0; b < 4 && idx < N; ++b) {
                        pk.s[idx][0] = (ix + basis[b][0]) / nc;
                        pk.s[idx][1] = (iy + basis[b][1]) / nc;
                        pk.s[idx][2] = (iz + basis[b][2]) / nc;
                        idx++;
                    }
        // Melt lattice completely at phi_cur (<= 0.25 melts in ~100 sweeps).
        relax_hs_mc(pk, 400, seed ^ 0x11111329ULL);
        NeighborList nl;
        // Gradual isotropic compression using max allowable nearest-pair scaling (guaranteed zero overlaps!).
        for (int st = 0; st < 1500 && phi_cur < fluid_phi * (1.0 - 1e-12); ++st) {
            // Exact minimum r_ij / sig_ij across all pairs:
            double min_ratio = 1e9;
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    Vec3 ds;
                    for (int a = 0; a < d; ++a) ds[a] = wrap_half(pk.s[i][a] - pk.s[j][a]);
                    Vec3 dr = mat_vec(pk.H, ds, d);
                    double r2 = 0.0;
                    for (int a = 0; a < d; ++a) r2 += dr[a] * dr[a];
                    double sig = pk.rad[i] + pk.rad[j];
                    min_ratio = std::min(min_ratio, std::sqrt(r2) / sig);
                }
            }
            if (min_ratio > 1.0 + 1e-7) {
                double sc_max = 1.0 / (1.0 + 0.90 * (min_ratio - 1.0));
                double sc_goal = std::pow(phi_cur / fluid_phi, 1.0 / d);
                double sc = std::max(sc_goal, sc_max);
                for (int a = 0; a < d; ++a)
                    for (int b = 0; b < d; ++b)
                        pk.H.m[a][b] *= sc;
                phi_cur = pk.V_particles / mat_det(pk.H, d);
            }
            relax_hs_mc(pk, 25, seed ^ static_cast<uint64_t>(st * 7919 + 42));
        }
        // Final production equilibration at exact fluid_phi (zero overlaps!).
        double mc_acc = relax_hs_mc(pk, mc_sweeps, seed ^ 0x77771329ULL);
        EnergyGrad eg = eval_harmonic(pk, nl);
        double phi = pk.V_particles / mat_det(pk.H, d);
        const double x_tol_ref = 1e-5;
        BackboneResult br_ref = find_backbone(pk, x_tol_ref);
        std::vector<double> x_tols = {1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1};
        std::vector<std::pair<double, int>> nb_curve;
        for (double xt : x_tols) nb_curve.push_back({xt, find_backbone(pk, xt).N_b});
        const ShortestVec kmin_fl = shortest_lattice_vec(reciprocal_basis(pk.H, d), d, 3);
        std::vector<double> xt_sw = {1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
        std::vector<XtolK0Entry> xtol_k0;
        for (double xt : xt_sw) xtol_k0.push_back(eval_at_kvec(pk, kmin_fl.n, xt));
        SpecStats sp = compute_spectra(pk, br_ref.is_backbone, (d == 2 ? 64 : 24), 1.65, 24);
        std::vector<WinBin> wb = compute_number_variance(pk, br_ref.is_backbone, n_win, 14, seed ^ 0x55551329ULL);
        auto g2 = compute_g2(pk, 80, 4.0);
        double order_metric = compute_order_metric(pk);
        emit_result_json(pk, eg, x_tols, nb_curve, xtol_k0, br_ref, x_tol_ref, sp, wb, g2,
                         order_metric, phi, fluid_phi, mc_acc, seed, 0.0);
        return 0;
    }

    double phi_init = (d == 2) ? (bidisperse ? 0.88 : 0.90) : 0.69;
    Packing pk = init_packing(d, N, bidisperse, phi_init, seed);

    // Geometric pressure continuation ladder down to P_final.
    std::vector<double> ladder;
    double p_cur = 1e-2;
    while (p_cur > P_final * 1.5) {
        ladder.push_back(p_cur);
        p_cur *= 0.1;
    }
    ladder.push_back(P_final);

    EnergyGrad eg;
    for (size_t li = 0; li < ladder.size(); ++li) {
        bool last = (li + 1 == ladder.size());
        double ftol = last ? 1e-9 : 1e-5;
        double stol = last ? 1e-6 : 1e-3;
        int steps = last ? (max_steps_stage * 2) : max_steps_stage;
        eg = minimize_enthalpy_fire(pk, ladder[li], allow_shear, steps, ftol, stol);
    }

    double phi_J = pk.V_particles / mat_det(pk.H, d);
    double phi = phi_J;
    double mc_acc = 0.0;
    const double x_tol_ref = 1e-5;
    BackboneResult br_ref = find_backbone(pk, x_tol_ref);

    if (!export_cfg.empty()) {
        write_config_json(export_cfg, pk, br_ref.is_backbone, P_final, phi_J, eg, x_tol_ref);
    }

    if (phi_frac < 0.999999) {
        double scale = std::pow(1.0 / phi_frac, 1.0 / d);
        for (int a = 0; a < d; ++a)
            for (int b = 0; b < d; ++b)
                pk.H.m[a][b] *= scale;
        phi = pk.V_particles / mat_det(pk.H, d);
        mc_acc = relax_hs_mc(pk, mc_sweeps, seed ^ 0x99999999ULL);
        NeighborList nl;
        eg = eval_harmonic(pk, nl);
        br_ref = find_backbone(pk, x_tol_ref);
    }

    std::vector<double> x_tols = {1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1};
    std::vector<std::pair<double, int>> nb_curve;
    nb_curve.reserve(x_tols.size());
    for (double xt : x_tols) {
        BackboneResult br = find_backbone(pk, xt);
        nb_curve.push_back({xt, br.N_b});
    }

    double kD_max = 1.65;
    int n_small_max = (d == 2) ? 64 : 24;
    const ShortestVec kmin_j = shortest_lattice_vec(reciprocal_basis(pk.H, d), d, 3);
    std::vector<double> xt_sw = {1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
    std::vector<XtolK0Entry> xtol_k0;
    xtol_k0.reserve(xt_sw.size());
    for (double xt : xt_sw) xtol_k0.push_back(eval_at_kvec(pk, kmin_j.n, xt));
    SpecStats sp = compute_spectra(pk, br_ref.is_backbone, n_small_max, kD_max, 24);
    std::vector<WinBin> wb = compute_number_variance(pk, br_ref.is_backbone, n_win, 14, seed ^ 0x55551329ULL);
    auto g2 = compute_g2(pk, 80, 4.0);
    double order_metric = compute_order_metric(pk);

    emit_result_json(pk, eg, x_tols, nb_curve, xtol_k0, br_ref, x_tol_ref, sp, wb, g2,
                     order_metric, phi, phi_frac, mc_acc, seed, P_final);
    return 0;
}
