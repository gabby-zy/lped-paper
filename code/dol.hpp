// Distributed online optimization with learned preconditioners (L-PED) and baselines.
// Header-only, C++17, no dependencies. All randomness comes from explicit seeds.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace dol {

typedef std::vector<double> Vec;

// ---------------------------------------------------------------- random numbers
struct Rng {
    uint64_t s[4];
    bool hasSpare = false;
    double spare = 0;
    static uint64_t splitmix(uint64_t& x) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ull);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    explicit Rng(uint64_t seed) { for (int i = 0; i < 4; i++) s[i] = splitmix(seed); }
    static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    uint64_t next() {
        uint64_t r = rotl(s[0] + s[3], 23) + s[0], t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
        return r;
    }
    double uni() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    double uni(double a, double b) { return a + (b - a) * uni(); }
    double logUni(double a, double b) { return std::exp(uni(std::log(a), std::log(b))); }
    int below(int n) { return (int)(uni() * n); }
    double normal() {
        if (hasSpare) { hasSpare = false; return spare; }
        double u, v, q;
        do { u = 2 * uni() - 1; v = 2 * uni() - 1; q = u * u + v * v; } while (q >= 1 || q == 0);
        double f = std::sqrt(-2 * std::log(q) / q);
        spare = v * f; hasSpare = true;
        return u * f;
    }
};

// ---------------------------------------------------------------- small dense linear algebra (row-major n x n)
inline void matVec(const double* A, const double* x, double* y, int n) {
    for (int i = 0; i < n; i++) {
        const double* a = A + (size_t)i * n;
        double s = 0;
        for (int j = 0; j < n; j++) s += a[j] * x[j];
        y[i] = s;
    }
}
inline double quadForm(const double* A, const double* x, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) {
        const double* a = A + (size_t)i * n;
        double r = 0;
        for (int j = 0; j < n; j++) r += a[j] * x[j];
        s += r * x[i];
    }
    return s;
}
// In-place Cholesky A = L L^T (lower part holds L). Returns false if not positive definite.
inline bool cholesky(Vec& A, int n) {
    for (int j = 0; j < n; j++) {
        double s = A[(size_t)j * n + j];
        for (int k = 0; k < j; k++) s -= A[(size_t)j * n + k] * A[(size_t)j * n + k];
        if (s <= 0) return false;
        double l = std::sqrt(s);
        A[(size_t)j * n + j] = l;
        for (int i = j + 1; i < n; i++) {
            double t = A[(size_t)i * n + j];
            for (int k = 0; k < j; k++) t -= A[(size_t)i * n + k] * A[(size_t)j * n + k];
            A[(size_t)i * n + j] = t / l;
        }
    }
    return true;
}
inline void cholSolve(const Vec& L, int n, const double* b, double* x) {
    for (int i = 0; i < n; i++) {
        double t = b[i];
        for (int k = 0; k < i; k++) t -= L[(size_t)i * n + k] * x[k];
        x[i] = t / L[(size_t)i * n + i];
    }
    for (int i = n - 1; i >= 0; i--) {
        double t = x[i];
        for (int k = i + 1; k < n; k++) t -= L[(size_t)k * n + i] * x[k];
        x[i] = t / L[(size_t)i * n + i];
    }
}
// Cyclic Jacobi for a symmetric matrix: eigenvalues in w, eigenvectors in the columns of V (if given).
inline void jacobiEig(Vec A, int n, Vec& w, Vec* V = nullptr) {
    if (V) { V->assign((size_t)n * n, 0.0); for (int i = 0; i < n; i++) (*V)[(size_t)i * n + i] = 1; }
    for (int sweep = 0; sweep < 100; sweep++) {
        double off = 0, diag = 0;
        for (int i = 0; i < n; i++) {
            diag += A[(size_t)i * n + i] * A[(size_t)i * n + i];
            for (int j = i + 1; j < n; j++) off += A[(size_t)i * n + j] * A[(size_t)i * n + j];
        }
        if (off <= 1e-28 * (diag + off) || off == 0) break;
        for (int p = 0; p < n; p++)
            for (int q = p + 1; q < n; q++) {
                double apq = A[(size_t)p * n + q];
                if (std::fabs(apq) < 1e-300) continue;
                double theta = (A[(size_t)q * n + q] - A[(size_t)p * n + p]) / (2 * apq);
                double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < n; k++) {
                    double akp = A[(size_t)k * n + p], akq = A[(size_t)k * n + q];
                    A[(size_t)k * n + p] = c * akp - s * akq;
                    A[(size_t)k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; k++) {
                    double apk = A[(size_t)p * n + k], aqk = A[(size_t)q * n + k];
                    A[(size_t)p * n + k] = c * apk - s * aqk;
                    A[(size_t)q * n + k] = s * apk + c * aqk;
                }
                if (V)
                    for (int k = 0; k < n; k++) {
                        double vkp = (*V)[(size_t)k * n + p], vkq = (*V)[(size_t)k * n + q];
                        (*V)[(size_t)k * n + p] = c * vkp - s * vkq;
                        (*V)[(size_t)k * n + q] = s * vkp + c * vkq;
                    }
            }
    }
    w.resize(n);
    for (int i = 0; i < n; i++) w[i] = A[(size_t)i * n + i];
}

// ---------------------------------------------------------------- graphs
struct Graph {
    int n = 0;
    std::vector<std::vector<int>> nb;
    void addEdge(int a, int b) {
        if (a == b) return;
        if (std::find(nb[a].begin(), nb[a].end(), b) != nb[a].end()) return;
        nb[a].push_back(b); nb[b].push_back(a);
    }
    bool connected() const {
        std::vector<char> seen(n, 0);
        std::vector<int> st{0};
        seen[0] = 1;
        int cnt = 1;
        while (!st.empty()) {
            int u = st.back(); st.pop_back();
            for (int v : nb[u]) if (!seen[v]) { seen[v] = 1; cnt++; st.push_back(v); }
        }
        return cnt == n;
    }
    int edges() const { int e = 0; for (auto& l : nb) e += (int)l.size(); return e / 2; }
    // Metropolis weight of edge (i,j); the self weight is 1 - sum.
    double metro(int i, int j) const { return 1.0 / (1 + std::max(nb[i].size(), nb[j].size())); }
};
inline Graph ringGraph(int n) {
    Graph g; g.n = n; g.nb.resize(n);
    for (int i = 0; i < n; i++) g.addEdge(i, (i + 1) % n);
    return g;
}
inline Graph erGraph(int n, double p, Rng& rng) {
    for (;;) {
        Graph g; g.n = n; g.nb.resize(n);
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) if (rng.uni() < p) g.addEdge(i, j);
        if (g.connected()) return g;
    }
}
inline Graph gridGraph(int rows, int cols) {
    Graph g; g.n = rows * cols; g.nb.resize(g.n);
    for (int r = 0; r < rows; r++) for (int c = 0; c < cols; c++) {
        if (c + 1 < cols) g.addEdge(r * cols + c, r * cols + c + 1);
        if (r + 1 < rows) g.addEdge(r * cols + c, (r + 1) * cols + c);
    }
    return g;
}
inline Graph geoGraph(int n, double radius, Rng& rng) {
    for (;;) {
        Graph g; g.n = n; g.nb.resize(n);
        Vec px(n), py(n);
        for (int i = 0; i < n; i++) { px[i] = rng.uni(); py[i] = rng.uni(); }
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            double dx = px[i] - px[j], dy = py[i] - py[j];
            if (dx * dx + dy * dy < radius * radius) g.addEdge(i, j);
        }
        if (g.connected()) return g;
    }
}

// ---------------------------------------------------------------- problem instances
// Local cost f_{i,t}(x) = 0.5 x^T H_i x - q_{i,t}^T x + const, gradient H_i x - q_{i,t}.
struct Instance {
    int n = 0, d = 0, T = 0;
    Graph g;
    Vec H;        // n * d * d
    Vec D;        // n * d, diagonal majorizer: mu*D_i <= H_i <= D_i
    Vec Hbar;     // d * d, sum of H_i
    Vec q;        // T * n * d
    Vec xstar;    // T * d, minimizer of the realized global cost
    Vec latent;   // T * d, latent target (empty if not applicable)
    Vec burst;    // T * d, 1 where the coordinate is inside a burst (ground truth, only used by the oracle reference)
    Vec scale;    // d, coordinate scale used to report latent errors in normalized units
    Vec cw;       // per directed edge slot: n * maxdeg * d, edge weights c_{ij,l}
    int maxdeg = 0;
    double muRel = 0;    // min_i lambda_min(D_i^-1/2 H_i D_i^-1/2)
    double sigmaL = 0;   // min_l lambda_min^+(D^-1/2 L_l D^-1/2)
    double condRaw = 0;  // max_i L_i / min_i mu_i (unscaled)
    double Lmax = 0;     // max_i lambda_max(H_i)
    // Non-quadratic variant (nq): f_{i,t}(x) = sum_r rho(a_ir^T (x - w_{i,t})), w_{i,t} = latent_t + offset_i, with
    // rho(u) = delta u^2/2 + (1 - delta) c^2 (sqrt(1 + u^2/c^2) - 1); its curvature lies in (delta, 1], so that
    // delta*mu*D_i <= Hessian <= D_i for the majorizer D_i of A_i^T A_i.
    bool nq = false;
    int m = 0;
    double nqDelta = 1, nqC = 1;
    Vec A;        // n * m * d, measurement rows a_ir
    Vec ab;       // n * m, a_ir^T offset_i
    Vec nu;       // T * n * m, measurement noise (enters the gradient feedback only)
    double fmin = 0;     // minimum of the noise-free global cost (the same at every slot)
    const double* Hi(int i) const { return &H[(size_t)i * d * d]; }
    const double* Di(int i) const { return &D[(size_t)i * d]; }
    const double* qit(int t, int i) const { return &q[((size_t)t * n + i) * d]; }
    const double* xs(int t) const { return &xstar[(size_t)t * d]; }
    const double* cij(int i, int k) const { return &cw[((size_t)i * maxdeg + k) * d]; }
};

// ---------------------------------------------------------------- non-quadratic costs
inline double nqRho(double u, double delta, double c) { return 0.5 * delta * u * u + (1 - delta) * c * c * (std::sqrt(1 + u * u / (c * c)) - 1); }
inline double nqPsi(double u, double delta, double c) { return delta * u + (1 - delta) * u / std::sqrt(1 + u * u / (c * c)); }
inline double nqCurv(double u, double delta, double c) { double q = 1 + u * u / (c * c); return delta + (1 - delta) / (q * std::sqrt(q)); }
// G(y) = sum_{i,r} rho(a_ir^T y - ab_ir): noise-free global cost as a function of y = x - latent_t
inline double nqGlobal(const Instance& in, const double* y) {
    int n = in.n, d = in.d, m = in.m;
    double tot = 0;
    for (int i = 0; i < n; i++) {
        const double* Ai = &in.A[(size_t)i * m * d];
        const double* ab = &in.ab[(size_t)i * m];
        for (int r = 0; r < m; r++) {
            const double* a = Ai + (size_t)r * d;
            double u = -ab[r];
            for (int l = 0; l < d; l++) u += a[l] * y[l];
            tot += nqRho(u, in.nqDelta, in.nqC);
        }
    }
    return tot;
}
// Minimizer y* of G by damped Newton; the minimizer of the global cost of slot t is latent_t + y*.
inline void nqSolveOffset(Instance& in, Vec& y) {
    int n = in.n, d = in.d, m = in.m;
    y.assign(d, 0.0);
    Vec g(d), Hm((size_t)d * d), step(d), yn(d);
    double val = nqGlobal(in, y.data());
    for (int it = 0; it < 100; it++) {
        std::fill(g.begin(), g.end(), 0.0);
        std::fill(Hm.begin(), Hm.end(), 0.0);
        for (int i = 0; i < n; i++) {
            const double* Ai = &in.A[(size_t)i * m * d];
            const double* ab = &in.ab[(size_t)i * m];
            for (int r = 0; r < m; r++) {
                const double* a = Ai + (size_t)r * d;
                double u = -ab[r];
                for (int l = 0; l < d; l++) u += a[l] * y[l];
                double p = nqPsi(u, in.nqDelta, in.nqC), c2 = nqCurv(u, in.nqDelta, in.nqC);
                for (int l = 0; l < d; l++) {
                    g[l] += a[l] * p;
                    for (int k = 0; k < d; k++) Hm[(size_t)l * d + k] += c2 * a[l] * a[k];
                }
            }
        }
        if (!cholesky(Hm, d)) break;
        cholSolve(Hm, d, g.data(), step.data());
        double dec = 0;
        for (int l = 0; l < d; l++) dec += g[l] * step[l];
        bool moved = false;
        double s = 1;
        for (int bt = 0; bt < 40 && !moved; bt++, s *= 0.5) {
            for (int l = 0; l < d; l++) yn[l] = y[l] - s * step[l];
            double v = nqGlobal(in, yn.data());
            if (v < val - 1e-4 * s * dec) { y = yn; val = v; moved = true; }
        }
        if (!moved) break;
    }
    in.fmin = val;
}
// n times the regret of slot t: sum over the nodes j of G(x_j - latent_t) - G(y*)
inline double nqRegretSum(const Instance& in, int t, const Vec& x) {
    int n = in.n, d = in.d;
    Vec y(d);
    double tot = 0;
    for (int j = 0; j < n; j++) {
        for (int l = 0; l < d; l++) y[l] = x[(size_t)j * d + l] - in.latent[(size_t)t * d + l];
        tot += nqGlobal(in, y.data()) - in.fmin;
    }
    return tot;
}

// Edge weights c_{ij,l} = chi * min(D_il, D_jl) / (2 max(deg_i, deg_j)), so that 2 sum_j c_ij <= D_i.
inline void buildEdgeWeights(Instance& in, double chi = 1.0) {
    int n = in.n, d = in.d;
    in.maxdeg = 0;
    for (auto& l : in.g.nb) in.maxdeg = std::max(in.maxdeg, (int)l.size());
    in.cw.assign((size_t)n * in.maxdeg * d, 0.0);
    for (int i = 0; i < n; i++)
        for (size_t k = 0; k < in.g.nb[i].size(); k++) {
            int j = in.g.nb[i][k];
            double dg = (double)std::max(in.g.nb[i].size(), in.g.nb[j].size());
            for (int l = 0; l < d; l++)
                in.cw[((size_t)i * in.maxdeg + k) * d + l] = chi * std::min(in.D[(size_t)i * d + l], in.D[(size_t)j * d + l]) / (2 * dg);
        }
}

// Constants used by the certificate: muRel and sigmaL (needs D and the edge weights).
inline void computeConstants(Instance& in) {
    int n = in.n, d = in.d;
    double muRel = 1e300, Lmax = 0, muMin = 1e300;
    for (int i = 0; i < n; i++) {
        Vec S((size_t)d * d), w;
        for (int a = 0; a < d; a++) for (int b = 0; b < d; b++)
            S[(size_t)a * d + b] = in.Hi(i)[(size_t)a * d + b] / std::sqrt(in.Di(i)[a] * in.Di(i)[b]);
        jacobiEig(S, d, w);
        muRel = std::min(muRel, *std::min_element(w.begin(), w.end()));
        Vec R(in.Hi(i), in.Hi(i) + (size_t)d * d);
        jacobiEig(R, d, w);
        Lmax = std::max(Lmax, *std::max_element(w.begin(), w.end()));
        muMin = std::min(muMin, *std::min_element(w.begin(), w.end()));
    }
    in.muRel = muRel; in.Lmax = Lmax; in.condRaw = Lmax / muMin;
    double sig = 1e300;
    for (int l = 0; l < d; l++) {
        Vec Lh((size_t)n * n, 0.0), w;
        for (int i = 0; i < n; i++)
            for (size_t k = 0; k < in.g.nb[i].size(); k++) {
                int j = in.g.nb[i][k];
                double c = in.cij(i, (int)k)[l];
                Lh[(size_t)i * n + i] += c / in.Di(i)[l];
                Lh[(size_t)i * n + j] -= c / std::sqrt(in.Di(i)[l] * in.Di(j)[l]);
            }
        jacobiEig(Lh, n, w);
        std::sort(w.begin(), w.end());
        sig = std::min(sig, w[1]);   // w[0] is the zero eigenvalue
    }
    in.sigmaL = sig;
}

// Minimizers x*_t = Hbar^{-1} sum_i q_{i,t} for the linear terms qsrc (T * n * d).
inline void computeMinimizers(Instance& in, const Vec& qsrc) {
    int n = in.n, d = in.d;
    in.Hbar.assign((size_t)d * d, 0.0);
    for (int i = 0; i < n; i++) for (int k = 0; k < d * d; k++) in.Hbar[k] += in.H[(size_t)i * d * d + k];
    Vec L = in.Hbar;
    if (!cholesky(L, d)) { std::fprintf(stderr, "Hbar not positive definite\n"); std::exit(1); }
    in.xstar.assign((size_t)in.T * d, 0.0);
    Vec rhs(d);
    for (int t = 0; t < in.T; t++) {
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) rhs[l] += qsrc[((size_t)t * n + i) * d + l];
        cholSolve(L, d, rhs.data(), &in.xstar[(size_t)t * d]);
    }
}

// Diagonal majorizer D_i = lambda_max(diag(H)^-1/2 H diag(H)^-1/2) * diag(H_i)  (H_i <= D_i).
inline void buildMajorizer(Instance& in) {
    int n = in.n, d = in.d;
    in.D.assign((size_t)n * d, 0.0);
    for (int i = 0; i < n; i++) {
        Vec S((size_t)d * d), w;
        const double* Hm = in.Hi(i);
        for (int a = 0; a < d; a++) for (int b = 0; b < d; b++)
            S[(size_t)a * d + b] = Hm[(size_t)a * d + b] / std::sqrt(Hm[(size_t)a * d + a] * Hm[(size_t)b * d + b]);
        jacobiEig(S, d, w);
        double lm = *std::max_element(w.begin(), w.end()) * (1 + 1e-9);
        for (int a = 0; a < d; a++) in.D[(size_t)i * d + a] = lm * Hm[(size_t)a * d + a];
    }
}

struct Family {
    int n = 10, d = 10, m = 40, T = 600;
    int graph = 1;            // 0 ring, 1 Erdos-Renyi, 2 random geometric, 3 grid (n must be a square)
    double erp = 0.35, geoRadius = 0.3;
    double coordSpread = 1.0; // log10 half-range of the coordinate scales
    double nodeSpread = 0.5;  // log10 half-range of the node-specific factors
    double noiseLo = 0.5, noiseHi = 2.0;
    double quietLo = 0.004, quietHi = 0.03;
    double burstLo = 0.15, burstHi = 0.5;
    double burstStart = 1.0 / 250, burstStop = 1.0 / 25;
    double burstFrac = 0.5;   // share of coordinates hit by a burst
    int drift = 0;            // 0 regime-switching random walk, 1 sinusoids plus jumps, 2 ramps
    double omega = 1.0;       // share of the common noise kept: 1 = independent sensor noise, 0 = partition noise (sums to zero)
    double bias = 0.0;        // persistent offset of each node's local minimizer (normalized units)
    double biasDrift = 0.0;   // per-slot random-walk step of the offsets (normalized units)
    bool cleanComparator = true;  // regret against the minimizers of the noise-free costs (noise = gradient error)
    bool nq = false;          // non-quadratic costs (see Instance); nqC is the scale c in units of the noise level
    double nqDelta = 0.3, nqC = 1.5;
    double outlierProb = 0.0, outlierScale = 8.0;   // share of the noise samples multiplied by outlierScale
    double hetLo = 0.3, hetHi = 3.0;                // range of the per-coordinate factor of the quiet drift
};

// path (optional): prescribed latent path, T * d in normalized units, used instead of the drift model
inline Instance makeInstance(const Family& fam, uint64_t seed, const Vec* path = nullptr) {
    Rng rng(seed);
    Instance in;
    int n = fam.n, d = fam.d, m = fam.m, T = fam.T;
    in.n = n; in.d = d; in.T = T;
    if (fam.graph == 0) in.g = ringGraph(n);
    else if (fam.graph == 1) in.g = erGraph(n, fam.erp, rng);
    else if (fam.graph == 2) in.g = geoGraph(n, fam.geoRadius, rng);
    else { int r = (int)std::lround(std::sqrt((double)n)); in.g = gridGraph(r, n / r); }

    // sensing matrices A_i = G_i diag(s_i), s_il = sigma_l * tau_il
    Vec sigma(d);
    for (int l = 0; l < d; l++) sigma[l] = std::pow(10.0, rng.uni(-fam.coordSpread, fam.coordSpread));
    in.scale = sigma;
    std::vector<Vec> A(n, Vec((size_t)m * d));
    in.H.assign((size_t)n * d * d, 0.0);
    for (int i = 0; i < n; i++) {
        Vec s(d);
        for (int l = 0; l < d; l++) s[l] = sigma[l] * std::pow(10.0, rng.uni(-fam.nodeSpread, fam.nodeSpread));
        for (int r = 0; r < m; r++) for (int l = 0; l < d; l++) A[i][(size_t)r * d + l] = rng.normal() / std::sqrt((double)m) * s[l];
        double* Hm = &in.H[(size_t)i * d * d];
        for (int r = 0; r < m; r++) {
            const double* a = &A[i][(size_t)r * d];
            for (int p = 0; p < d; p++) for (int qq = 0; qq < d; qq++) Hm[(size_t)p * d + qq] += a[p] * a[qq];
        }
    }

    // latent path in normalized units u (x0 = u / sigma)
    double noise = rng.logUni(fam.noiseLo, fam.noiseHi);
    double quiet = rng.logUni(fam.quietLo, fam.quietHi);
    double burst = rng.logUni(fam.burstLo, fam.burstHi);
    Vec het(d);
    for (int l = 0; l < d; l++) het[l] = rng.logUni(fam.hetLo, fam.hetHi);
    in.latent.assign((size_t)T * d, 0.0);
    in.burst.assign((size_t)T * d, 0.0);
    Vec u(d), vel(d, 0.0), phase(d), freq(d), amp(d);
    for (int l = 0; l < d; l++) {
        u[l] = 0.5 * rng.normal();
        phase[l] = rng.uni(0, 6.283185307179586);
        freq[l] = 6.283185307179586 / rng.logUni(60, 600);
        amp[l] = rng.uni(0.3, 1.5);
    }
    bool inBurst = false;
    std::vector<char> hit(d, 0);
    for (int t = 0; t < T; t++) {
        if (path) {
            for (int l = 0; l < d; l++) u[l] = (*path)[(size_t)t * d + l];
        } else if (fam.drift == 0) {
            if (!inBurst && rng.uni() < fam.burstStart) {
                inBurst = true;
                for (int l = 0; l < d; l++) hit[l] = rng.uni() < fam.burstFrac;
            } else if (inBurst && rng.uni() < fam.burstStop) inBurst = false;
            for (int l = 0; l < d; l++) {
                double sd = quiet * het[l];
                if (inBurst && hit[l]) { sd = burst; in.burst[(size_t)t * d + l] = 1; }
                u[l] += sd * rng.normal();
            }
        } else if (fam.drift == 1) {
            for (int l = 0; l < d; l++) {
                u[l] += amp[l] * (std::sin(freq[l] * (t + 1) + phase[l]) - std::sin(freq[l] * t + phase[l]));
                if (rng.uni() < 1.0 / 400) u[l] += rng.normal();
            }
        } else {
            if (!inBurst && rng.uni() < fam.burstStart) {
                inBurst = true;
                for (int l = 0; l < d; l++) vel[l] = rng.uni() < fam.burstFrac ? 0.5 * burst * rng.normal() : 0.0;
            } else if (inBurst && rng.uni() < fam.burstStop) { inBurst = false; std::fill(vel.begin(), vel.end(), 0.0); }
            for (int l = 0; l < d; l++) u[l] += vel[l] + quiet * het[l] * rng.normal();
        }
        for (int l = 0; l < d; l++) in.latent[(size_t)t * d + l] = u[l] / sigma[l];
    }

    // q_{i,t} = H_i x0_t + xi_{i,t},  xi_{i,t} = A_i^T nu_{i,t} - (1 - omega) H_i Hbar^{-1} sum_j A_j^T nu_{j,t}
    in.q.assign((size_t)T * n * d, 0.0);
    Vec HbarL((size_t)d * d, 0.0);
    for (int i = 0; i < n; i++) for (int k = 0; k < d * d; k++) HbarL[k] += in.H[(size_t)i * d * d + k];
    cholesky(HbarL, d);
    Vec xi((size_t)n * d), tot(d), corr(d), hv(d), beta((size_t)n * d, 0.0), tgt(d);
    Vec qclean(fam.cleanComparator ? (size_t)T * n * d : 0);
    for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) beta[(size_t)i * d + l] = fam.bias * rng.normal() / sigma[l];
    if (fam.nq) in.nu.assign((size_t)T * n * m, 0.0);
    for (int t = 0; t < T; t++) {
        const double* x0 = &in.latent[(size_t)t * d];
        std::fill(xi.begin(), xi.end(), 0.0);
        std::fill(tot.begin(), tot.end(), 0.0);
        for (int i = 0; i < n; i++)
            for (int r = 0; r < m; r++) {
                const double* a = &A[i][(size_t)r * d];
                double nu = noise * rng.normal();
                if (fam.outlierProb > 0 && rng.uni() < fam.outlierProb) nu *= fam.outlierScale;
                if (fam.nq) in.nu[((size_t)t * n + i) * m + r] = nu;
                for (int l = 0; l < d; l++) xi[(size_t)i * d + l] += a[l] * nu;
            }
        for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) tot[l] += xi[(size_t)i * d + l];
        cholSolve(HbarL, d, tot.data(), corr.data());
        for (int i = 0; i < n; i++) {
            double* qq = &in.q[((size_t)t * n + i) * d];
            for (int l = 0; l < d; l++) {
                if (fam.biasDrift > 0) beta[(size_t)i * d + l] += fam.biasDrift * rng.normal() / sigma[l];
                tgt[l] = x0[l] + beta[(size_t)i * d + l];
            }
            matVec(in.Hi(i), tgt.data(), qq, d);
            if (fam.cleanComparator) for (int l = 0; l < d; l++) qclean[((size_t)t * n + i) * d + l] = qq[l];
            matVec(in.Hi(i), corr.data(), hv.data(), d);
            for (int l = 0; l < d; l++) qq[l] += xi[(size_t)i * d + l] - (1 - fam.omega) * hv[l];
        }
    }
    buildMajorizer(in);
    buildEdgeWeights(in);
    computeConstants(in);
    computeMinimizers(in, fam.cleanComparator ? qclean : in.q);
    if (fam.nq) {
        if (fam.biasDrift > 0) { std::fprintf(stderr, "non-quadratic costs need constant offsets\n"); std::exit(1); }
        in.nq = true; in.m = m; in.nqDelta = fam.nqDelta; in.nqC = fam.nqC * noise;
        in.A.resize((size_t)n * m * d);
        in.ab.assign((size_t)n * m, 0.0);
        for (int i = 0; i < n; i++) {
            std::copy(A[i].begin(), A[i].end(), in.A.begin() + (size_t)i * m * d);
            for (int r = 0; r < m; r++) {
                double s = 0;
                for (int l = 0; l < d; l++) s += A[i][(size_t)r * d + l] * beta[(size_t)i * d + l];
                in.ab[(size_t)i * m + r] = s;
            }
        }
        in.muRel *= fam.nqDelta;   // Assumption 1 holds with mu = delta * mu(A^T A)
        Vec y;
        nqSolveOffset(in, y);
        for (int t = 0; t < T; t++) for (int l = 0; l < d; l++) in.xstar[(size_t)t * d + l] = in.latent[(size_t)t * d + l] + y[l];
        Vec().swap(in.q);
    }
    return in;
}

// ---------------------------------------------------------------- results of one run
struct RunStats {
    double regret = 0;   // (1/T) sum_t (1/n) sum_i [F_t(x_it) - F_t(x*_t)]
    double track = 0;    // (1/T) sum_t (1/n) sum_i ||x_it - x*_t||^2 in normalized units
    double latent = 0;   // same against the latent target
    double thetaMean = 0;
    bool diverged = false;
};
struct Trace {            // optional per-slot series
    int node = 0, coord = 0;
    Vec regret, theta, err;
};

struct Accum {
    const Instance& in;
    int from;
    double reg = 0, trk = 0, lat = 0;
    Vec e, tmp;
    Accum(const Instance& i, int burn) : in(i), from(burn), e(i.d), tmp(i.d) {}
    // adds the cost of the decisions x (n*d) at slot t; returns the slot regret
    double add(int t, const Vec& x) {
        int n = in.n, d = in.d;
        const double* xs = in.xs(t);
        double r = 0, k = 0, la = 0;
        for (int i = 0; i < n; i++) {
            for (int l = 0; l < d; l++) e[l] = x[(size_t)i * d + l] - xs[l];
            if (!in.nq) r += 0.5 * quadForm(in.Hbar.data(), e.data(), d);
            for (int l = 0; l < d; l++) { double v = e[l] * in.scale[l]; k += v * v; }
            if (!in.latent.empty())
                for (int l = 0; l < d; l++) { double v = (x[(size_t)i * d + l] - in.latent[(size_t)t * d + l]) * in.scale[l]; la += v * v; }
        }
        if (in.nq) r = nqRegretSum(in, t, x);
        r /= n; k /= n; la /= n;
        if (t >= from) { reg += r; trk += k; lat += la; }
        return r;
    }
    RunStats done() const {
        RunStats s;
        int cnt = in.T - from;
        s.regret = reg / cnt; s.track = trk / cnt; s.latent = lat / cnt;
        s.diverged = !(std::isfinite(reg)) || reg > 1e200;
        return s;
    }
};

// ---------------------------------------------------------------- baselines with scalar steps
inline void mixMetropolis(const Instance& in, const Vec& x, Vec& out) {
    int n = in.n, d = in.d;
    for (int i = 0; i < n; i++) {
        double self = 1;
        double* o = &out[(size_t)i * d];
        for (int l = 0; l < d; l++) o[l] = 0;
        for (int j : in.g.nb[i]) {
            double w = in.g.metro(i, j);
            self -= w;
            const double* xj = &x[(size_t)j * d];
            for (int l = 0; l < d; l++) o[l] += w * xj[l];
        }
        const double* xi = &x[(size_t)i * d];
        for (int l = 0; l < d; l++) o[l] += self * xi[l];
    }
}
inline void gradAll(const Instance& in, int t, const Vec& x, Vec& g) {
    int n = in.n, d = in.d;
    if (in.nq) {
        // g_i = sum_r a_ir psi(a_ir^T (x_i - latent_t) - ab_ir - nu_ir,t): gradient computed from the noisy measurements
        int m = in.m;
        const double* x0 = &in.latent[(size_t)t * d];
        for (int i = 0; i < n; i++) {
            const double* Ai = &in.A[(size_t)i * m * d];
            const double* ab = &in.ab[(size_t)i * m];
            const double* nu = &in.nu[((size_t)t * n + i) * m];
            const double* xi = &x[(size_t)i * d];
            double* gi = &g[(size_t)i * d];
            for (int l = 0; l < d; l++) gi[l] = 0;
            for (int r = 0; r < m; r++) {
                const double* a = Ai + (size_t)r * d;
                double u = -ab[r] - nu[r];
                for (int l = 0; l < d; l++) u += a[l] * (xi[l] - x0[l]);
                double p = nqPsi(u, in.nqDelta, in.nqC);
                for (int l = 0; l < d; l++) gi[l] += a[l] * p;
            }
        }
        return;
    }
    for (int i = 0; i < n; i++) {
        matVec(in.Hi(i), &x[(size_t)i * d], &g[(size_t)i * d], d);
        const double* q = in.qit(t, i);
        for (int l = 0; l < d; l++) g[(size_t)i * d + l] -= q[l];
    }
}

// Decentralized online gradient descent: x+ = W x - alpha * grad.
inline RunStats runDOGD(const Instance& in, double alpha, int burn = 0) {
    int n = in.n, d = in.d;
    Vec x((size_t)n * d, 0.0), g((size_t)n * d), wx((size_t)n * d);
    Accum acc(in, burn);
    for (int t = 0; t < in.T; t++) {
        if (!(acc.add(t, x) < 1e150)) { RunStats s; s.diverged = true; s.regret = s.track = s.latent = 1e300; return s; }
        gradAll(in, t, x, g);
        mixMetropolis(in, x, wx);
        for (size_t k = 0; k < x.size(); k++) x[k] = wx[k] - alpha * g[k];
    }
    return acc.done();
}

// Online gradient tracking: s_t = W s_{t-1} + g_t - g_{t-1},  x+ = W x - alpha s_t.
// With adam = true this is GTAdam (Carnevale et al.): direction m / sqrt(v + eps) built from s_t.
inline RunStats runGT(const Instance& in, double alpha, bool adam, double beta1 = 0.9, double beta2 = 0.999, int burn = 0) {
    int n = in.n, d = in.d;
    size_t N = (size_t)n * d;
    Vec x(N, 0.0), g(N), gp(N, 0.0), s(N, 0.0), ws(N), wx(N), mom(N, 0.0), sec(N, 0.0);
    Accum acc(in, burn);
    for (int t = 0; t < in.T; t++) {
        if (!(acc.add(t, x) < 1e150)) { RunStats r; r.diverged = true; r.regret = r.track = r.latent = 1e300; return r; }
        gradAll(in, t, x, g);
        if (t == 0) s = g;
        else { mixMetropolis(in, s, ws); for (size_t k = 0; k < N; k++) s[k] = ws[k] + g[k] - gp[k]; }
        gp = g;
        mixMetropolis(in, x, wx);
        if (!adam) for (size_t k = 0; k < N; k++) x[k] = wx[k] - alpha * s[k];
        else
            for (size_t k = 0; k < N; k++) {
                mom[k] = beta1 * mom[k] + (1 - beta1) * s[k];
                sec[k] = beta2 * sec[k] + (1 - beta2) * s[k] * s[k];
                x[k] = wx[k] - alpha * mom[k] / std::sqrt(sec[k] + 1e-8);
            }
    }
    return acc.done();
}

// ---------------------------------------------------------------- preconditioned Exact Diffusion with a step rule
// Rule: proposes the normalized step theta in [thetaMin, 1] for each (node, coordinate) from local statistics.
struct Rule {
    int kind = 0;            // 0 constant, 1 hand-designed (innovation correlation), 2 learned MLP, 3 oracle (knows the bursts), 4 prescribed table
    double thetaBurst = 1.0; // oracle: step inside a burst (theta0 outside)
    Vec sched;               // kind 4: theta of slot t = sched[min(t / schedW, rows - 1) * schedCols + column]; schedCols = 1 (one value),
    int schedW = 1, schedCols = 1;   //         d (one per coordinate) or n*d (one per node and coordinate)
    double thetaMin = 0.05;  // box for the normalized step theta (p = theta / D)
    double thetaMax = 1.0;
    double dualGain = 1.0;   // dual weights = dualGain * c (must be <= 1 / thetaMax); 0 switches the dual variable off
    int mix = 1;             // 1: mixing weights c / max(theta_i, theta_j) (needs the step codes of the neighbours); 0: mixing weights = dual weights
    double theta0 = 1.0;     // initial / constant value
    double eta = -1;         // release limit per slot; < 0 = no limit
    double hA = 0.3, hB = 0.0;   // hand-designed: log step = hA * (corr - hB)
    Vec w;                   // MLP parameters
    int nf = 7;              // number of input features: 6 local statistics, the 7th is the largest step code of the neighbours
    static const int NFMAX = 7, NH = 8;
    static int numParams(int nf) { return nf * NH + NH + NH + 1; }
    double amax = 0.6931471805599453;
};

struct Feat {                // running statistics of one (node, coordinate)
    double a1 = 0, a2 = 0, v1 = 0, v2 = 0, v3 = 0, c1 = 0, k2 = 0, prev = 0;
};
inline void featUpdate(Feat& f, double s) {
    const double b1 = 0.6, b2 = 0.9, b3 = 0.98;
    f.a1 = b1 * f.a1 + (1 - b1) * s;
    f.a2 = b2 * f.a2 + (1 - b2) * s;
    f.v1 = b1 * f.v1 + (1 - b1) * s * s;
    f.v2 = b2 * f.v2 + (1 - b2) * s * s;
    f.v3 = b3 * f.v3 + (1 - b3) * s * s;
    f.c1 = b2 * f.c1 + (1 - b2) * s * f.prev;
    f.prev = s;
}
inline double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }
inline void featVector(const Feat& f, double theta, double nbCode, double thetaMin, double thetaMax, double* phi) {
    const double tiny = 1e-60;
    const double span = std::log(thetaMax / thetaMin);
    phi[0] = f.a1 * f.a1 / (f.v1 + tiny);
    phi[1] = f.a2 * f.a2 / (f.v2 + tiny);
    phi[2] = f.c1 / (f.v2 + tiny);
    phi[3] = clampd(0.5 * std::log((f.v1 + tiny) / (f.v3 + tiny)), -1.5, 1.5);
    phi[4] = clampd(0.25 * std::log((f.k2 + tiny) / (f.v2 + tiny)), -1.5, 1.5);
    phi[5] = 2 * std::log(theta / thetaMin) / span - 1;
    phi[6] = 2 * std::log(nbCode / thetaMin) / span - 1;
}
inline double mlpOut(const Vec& w, const double* phi, int NF) {
    const int NH = Rule::NH;
    const double* W1 = w.data();
    const double* b1 = W1 + NF * NH;
    const double* w2 = b1 + NH;
    double out = w2[NH];
    for (int h = 0; h < NH; h++) {
        double a = b1[h];
        for (int k = 0; k < NF; k++) a += W1[h * NF + k] * phi[k];
        out += w2[h] * std::tanh(a);
    }
    return out;
}

// Step code sent to the neighbours: theta rounded UP on a log grid with 255 levels over [thetaMin, thetaMax].
inline double quantizeUp(double theta, double thetaMin, double thetaMax) {
    double span = std::log(thetaMax / thetaMin);
    if (span <= 0) return thetaMax;
    double lev = std::ceil(std::log(theta / thetaMin) / span * 255.0 - 1e-9);
    return std::min(thetaMax, thetaMin * std::exp(span * lev / 255.0));
}

// One run of the preconditioned Exact Diffusion family:
//   z_i = x_i - p_i .* (grad_i + y_i)                         p_i = theta_i ./ D_i
//   y_i += dualGain * sum_j c_ij .* (z_i - z_j)               fixed dual weights
//   x_i  = z_i - p_i .* sum_j cx_ij .* (z_i - z_j)            mixing weights cx_ij = c_ij ./ max(code_i, code_j)
// theta comes from the rule followed by the safeguard (box + slow release).
inline RunStats runPED(const Instance& in, const Rule& rule, int burn = 0, Trace* tr = nullptr) {
    int n = in.n, d = in.d;
    size_t N = (size_t)n * d;
    Vec x(N, 0.0), y(N, 0.0), z(N), r(N), theta(N, clampd(rule.theta0, rule.thetaMin, rule.thetaMax)), kx(N), ky(N), code(N);
    Vec nbCode(N, clampd(rule.theta0, rule.thetaMin, rule.thetaMax));   // largest code received from the neighbours in the previous slot
    std::vector<Feat> ft(rule.kind == 0 ? 0 : N);
    Accum acc(in, burn);
    double thSum = 0;
    double phi[Rule::NFMAX];
    const double relLo = rule.eta >= 0 ? 1.0 / (1.0 + rule.eta) : 0.0;
    if (tr) { tr->regret.assign(in.T, 0.0); tr->theta.assign(in.T, 0.0); tr->err.assign(in.T, 0.0); }
    for (int t = 0; t < in.T; t++) {
        double slot = acc.add(t, x);
        if (!(slot < 1e150)) { RunStats s; s.diverged = true; s.regret = s.track = s.latent = 1e300; return s; }
        if (tr) {
            tr->regret[t] = slot;
            size_t k = (size_t)tr->node * d + tr->coord;
            tr->err[t] = (x[k] - in.xs(t)[tr->coord]) * in.scale[tr->coord];
        }
        gradAll(in, t, x, r);
        for (int i = 0; i < n; i++) {
            const double* Di = in.Di(i);
            for (int l = 0; l < d; l++) {
                size_t k = (size_t)i * d + l;
                r[k] += y[k];
                if (rule.kind != 0) {
                    Feat& f = ft[k];
                    featUpdate(f, r[k] / Di[l]);
                    double prop;
                    if (rule.kind == 1) prop = theta[k] * std::exp(rule.hA * (f.c1 / (f.v2 + 1e-60) - rule.hB));
                    else if (rule.kind == 3) prop = in.burst[(size_t)t * d + l] > 0 ? rule.thetaBurst : rule.theta0;
                    else if (rule.kind == 4) {
                        size_t rows = rule.sched.size() / (size_t)rule.schedCols;
                        size_t col = rule.schedCols == 1 ? 0 : (rule.schedCols == d ? (size_t)l : k);
                        prop = rule.sched[std::min((size_t)(t / rule.schedW), rows - 1) * rule.schedCols + col];
                    } else {
                        featVector(f, theta[k], nbCode[k], rule.thetaMin, rule.thetaMax, phi);
                        prop = theta[k] * std::exp(rule.amax * std::tanh(mlpOut(rule.w, phi, rule.nf)));
                    }
                    double lo = std::max(rule.thetaMin, theta[k] * relLo);   // safeguard: box and slow release
                    theta[k] = clampd(prop, lo, rule.thetaMax);
                }
                z[k] = x[k] - theta[k] / Di[l] * r[k];
            }
        }
        if (tr) tr->theta[t] = theta[(size_t)tr->node * d + tr->coord];
        for (size_t k = 0; k < N; k++) thSum += theta[k];
        if (rule.mix)
            for (size_t k = 0; k < N; k++) code[k] = (rule.kind == 0 || rule.kind == 4) ? theta[k] : quantizeUp(theta[k], rule.thetaMin, rule.thetaMax);
        for (int i = 0; i < n; i++) {
            double* kxi = &kx[(size_t)i * d];
            double* kyi = &ky[(size_t)i * d];
            for (int l = 0; l < d; l++) { kxi[l] = 0; kyi[l] = 0; }
            const double* zi = &z[(size_t)i * d];
            const double* ci = &code[(size_t)i * d];
            double* nbi = &nbCode[(size_t)i * d];
            if (rule.mix) for (int l = 0; l < d; l++) nbi[l] = 0;
            for (size_t e = 0; e < in.g.nb[i].size(); e++) {
                int j = in.g.nb[i][e];
                const double* zj = &z[(size_t)j * d];
                const double* cj = &code[(size_t)j * d];
                const double* c = in.cij(i, (int)e);
                for (int l = 0; l < d; l++) {
                    double dz = c[l] * (zi[l] - zj[l]);
                    kyi[l] += dz;
                    if (rule.mix) { kxi[l] += dz / std::max(ci[l], cj[l]); if (cj[l] > nbi[l]) nbi[l] = cj[l]; }
                }
            }
        }
        for (int i = 0; i < n; i++) {
            const double* Di = in.Di(i);
            for (int l = 0; l < d; l++) {
                size_t k = (size_t)i * d + l;
                double km = rule.mix ? kx[k] : rule.dualGain * ky[k];
                y[k] += rule.dualGain * ky[k];
                x[k] = z[k] - theta[k] / Di[l] * km;
                if (rule.kind != 0) { double kn = theta[k] * km / Di[l]; ft[k].k2 = 0.9 * ft[k].k2 + 0.1 * kn * kn; }
            }
        }
    }
    RunStats s = acc.done();
    s.thetaMean = thSum / ((double)N * in.T);
    return s;
}

// Exact Diffusion with one scalar step gamma for all nodes and coordinates (Metropolis weights).
inline RunStats runED(const Instance& in, double gamma, int burn = 0) {
    int n = in.n, d = in.d;
    size_t N = (size_t)n * d;
    Vec x(N, 0.0), y(N, 0.0), z(N), g(N), wz(N);
    Accum acc(in, burn);
    for (int t = 0; t < in.T; t++) {
        if (!(acc.add(t, x) < 1e150)) { RunStats s; s.diverged = true; s.regret = s.track = s.latent = 1e300; return s; }
        gradAll(in, t, x, g);
        for (size_t k = 0; k < N; k++) z[k] = x[k] - gamma * (g[k] + y[k]);
        mixMetropolis(in, z, wz);
        for (size_t k = 0; k < N; k++) {
            double half = 0.5 * (z[k] - wz[k]);     // 0.5 (I - W) z
            y[k] += half / gamma;
            x[k] = z[k] - half;
        }
    }
    return acc.done();
}

// Certificate of an instance (Theorem 1) for the box [thetaMin, thetaMax] and dual gain g:
//   primal contraction 1 - muRel*thetaMin, dual contraction 1 - thetaMin*g*sigmaL,
//   release limit eta = zeta * muRel*thetaMin / (1 - muRel*thetaMin).
inline double certEta(const Instance& in, double thetaMin, double zeta) {
    double a = in.muRel * thetaMin;
    return zeta * a / (1 - a);
}
inline double certRho2(const Instance& in, double thetaMin, double dualGain, double eta) {
    return std::max((1 + eta) * (1 - in.muRel * thetaMin), 1 - thetaMin * dualGain * in.sigmaL);
}

}  // namespace dol
