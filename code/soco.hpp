// Shared pieces for the smoothed-online-optimization experiments (one scalar action per agent).
//   cost = sum_t [ sum_i alpha_i/2 (x_i - v_i)^2  +  sum_i 1/2 (x_i - xprev_i)^2  +  beta/2 sum_edges (x_i - x_j)^2 ]
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL) {}
    uint64_t next() {
        uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    }
    double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
    double gauss() {
        double u1 = 1.0 - uniform(), u2 = uniform();
        return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
    }
};

struct Graph {
    int n = 0;
    std::vector<std::pair<int, int>> edges;
    std::vector<std::vector<int>> nbr;
    void addEdge(int a, int b) {
        edges.push_back({a, b});
        nbr[a].push_back(b);
        nbr[b].push_back(a);
    }
};

// hops = 1: ring (degree 2); hops = 2: each node also linked to its second neighbours (degree 4)
inline Graph ringGraph(int n, int hops = 1) {
    Graph g;
    g.n = n;
    g.nbr.resize(n);
    if (n > 1)
        for (int h = 1; h <= hops; ++h)
            for (int i = 0; i < n; ++i) g.addEdge(i, (i + h) % n);
    return g;
}

struct Instance {
    Graph g;
    int T = 0;
    double beta = 0;
    std::vector<double> alpha;  // [t*n + i]
    std::vector<double> v;      // [t*n + i], minimiser of agent i's hitting cost in round t
    std::vector<double> mu;     // [i] = min over t of alpha
    int n() const { return g.n; }
};

inline double totalCost(const Instance& in, const std::vector<double>& x) {
    int n = in.n();
    double c = 0;
    for (int t = 0; t < in.T; ++t) {
        const double* xt = &x[(size_t)t * n];
        const double* xp = t ? &x[(size_t)(t - 1) * n] : nullptr;
        for (int i = 0; i < n; ++i) {
            double dh = xt[i] - in.v[(size_t)t * n + i], ds = xt[i] - (xp ? xp[i] : 0.0);
            c += 0.5 * in.alpha[(size_t)t * n + i] * dh * dh + 0.5 * ds * ds;
        }
        for (auto& e : in.g.edges) {
            double d = xt[e.first] - xt[e.second];
            c += 0.5 * in.beta * d * d;
        }
    }
    return c;
}

// In-place Cholesky A = L L^T (lower triangle of the row-major n x n array).
inline bool cholesky(std::vector<double>& A, int n) {
    for (int j = 0; j < n; ++j) {
        double d = A[j * n + j];
        for (int k = 0; k < j; ++k) d -= A[j * n + k] * A[j * n + k];
        if (d <= 0) return false;
        d = std::sqrt(d);
        A[j * n + j] = d;
        for (int i = j + 1; i < n; ++i) {
            double s = A[i * n + j];
            for (int k = 0; k < j; ++k) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / d;
        }
    }
    return true;
}

inline void cholSolve(const std::vector<double>& L, int n, double* b) {
    for (int i = 0; i < n; ++i) {
        double s = b[i];
        for (int k = 0; k < i; ++k) s -= L[i * n + k] * b[k];
        b[i] = s / L[i * n + i];
    }
    for (int i = n - 1; i >= 0; --i) {
        double s = b[i];
        for (int k = i + 1; k < n; ++k) s -= L[k * n + i] * b[k];
        b[i] = s / L[i * n + i];
    }
}

// M = diag(dg) + beta * Laplacian
inline void assemble(const Graph& g, double beta, const double* dg, std::vector<double>& M) {
    int n = g.n;
    std::fill(M.begin(), M.end(), 0.0);
    for (int i = 0; i < n; ++i) M[i * n + i] = dg[i] + beta * (double)g.nbr[i].size();
    for (auto& e : g.edges) {
        M[e.first * n + e.second] -= beta;
        M[e.second * n + e.first] -= beta;
    }
}

// Hindsight optimum: block-tridiagonal system  -x_{t-1} + A_t x_t - x_{t+1} = alpha_t v_t  (block Thomas).
inline std::vector<double> offlineOpt(const Instance& in) {
    int n = in.n(), T = in.T;
    size_t nn = (size_t)n * n;
    std::vector<double> Sinv((size_t)T * nn), d((size_t)T * n), x((size_t)T * n);
    std::vector<double> S(nn), prevInv(nn, 0.0), col(n), dg(n);
    for (int t = 0; t < T; ++t) {
        for (int i = 0; i < n; ++i) dg[i] = in.alpha[(size_t)t * n + i] + (t < T - 1 ? 2.0 : 1.0);
        assemble(in.g, in.beta, dg.data(), S);
        if (t > 0)
            for (size_t k = 0; k < nn; ++k) S[k] -= prevInv[k];
        for (int i = 0; i < n; ++i) {
            double s = in.alpha[(size_t)t * n + i] * in.v[(size_t)t * n + i];
            if (t > 0)
                for (int k = 0; k < n; ++k) s += prevInv[(size_t)i * n + k] * d[(size_t)(t - 1) * n + k];
            d[(size_t)t * n + i] = s;
        }
        cholesky(S, n);
        for (int j = 0; j < n; ++j) {
            std::fill(col.begin(), col.end(), 0.0);
            col[j] = 1;
            cholSolve(S, n, col.data());
            for (int i = 0; i < n; ++i) prevInv[(size_t)i * n + j] = col[i];
        }
        std::copy(prevInv.begin(), prevInv.end(), Sinv.begin() + (size_t)t * nn);
    }
    for (int t = T - 1; t >= 0; --t)
        for (int i = 0; i < n; ++i) {
            double s = 0;
            for (int k = 0; k < n; ++k)
                s += Sinv[(size_t)t * nn + (size_t)i * n + k] * (d[(size_t)t * n + k] + (t < T - 1 ? x[(size_t)(t + 1) * n + k] : 0.0));
            x[(size_t)t * n + i] = s;
        }
    return x;
}

// Largest absolute entry of the gradient of the total cost (0 at the hindsight optimum).
inline double optResidual(const Instance& in, const std::vector<double>& x) {
    int n = in.n(), T = in.T;
    double worst = 0;
    for (int t = 0; t < T; ++t)
        for (int i = 0; i < n; ++i) {
            size_t id = (size_t)t * n + i;
            double gr = in.alpha[id] * (x[id] - in.v[id]) + (x[id] - (t ? x[id - n] : 0.0));
            if (t < T - 1) gr -= x[id + n] - x[id];
            for (int j : in.g.nbr[i]) gr += in.beta * (x[id] - x[(size_t)t * n + j]);
            worst = std::max(worst, std::fabs(gr));
        }
    return worst;
}

enum class Rule { Star, Global, Feature, MultiScale, PerAgent };

// Star: worst-case-optimal weight.  Global: lambda = exp(a).
// Feature: lambda_i = exp(a + b * rho_i), rho_i = lag-1 autocorrelation of agent i's own increments of v
//          (about -0.5 for pure noise, towards +1 for smooth trends).
// MultiScale: lambda_i = exp(a + b * f8 + b2 * f64), f_k = log(E[(v_t - v_{t-k})^2] / E[(v_t - v_{t-1})^2]) / log k
//          (0 for pure noise, 1 for a random walk, 2 for a smooth trend, measured over k rounds).
struct RuleParams {
    Rule rule = Rule::Star;
    double a = 0, b = 0, b2 = 0, gamma = 0.98, lamLo = 0.03, lamHi = 10.0;
    std::vector<double> perAgent;
};

inline double lambdaStar(double mu) { return 2.0 / (1.0 + std::sqrt(1.0 + 4.0 / mu)); }

struct RunOut {
    std::vector<double> x, lam;  // [t*n + i]
};

// Inner loop of one round.  K = 0: exact solve.  K > 0: K exchanges with the neighbours (ACORD-style alternating minimisation).
//   proposals = false: edge variables start from the neighbours' previous actions, moved forward by `extrap` times their last change
//   proposals = true : agents first exchange local proposals (their action if there were no coupling); this uses one of the K exchanges
//   omega            : over-relaxation of the edge variables (1 = plain)
//   omegaK           : if not empty, the factor of each exchange (replaces omega)
struct Inner {
    int K = 0;
    bool proposals = false;
    double extrap = 0.0, omega = 1.0;
    std::vector<double> omegaK;
};

inline RunOut runOnline(const Instance& in, const RuleParams& p, const Inner& inner) {
    int n = in.n(), T = in.T, K = inner.K;
    RunOut out;
    out.x.assign((size_t)T * n, 0.0);
    out.lam.assign((size_t)T * n, 0.0);
    std::vector<double> xprev(n, 0.0), xpp(n, 0.0), vprev(n, 0.0), dprev(n, 0.0), c0(n, 0.0), c1(n, 0.0), lamPrev(n, -1.0);
    std::vector<double> lam(n), dg(n), rhs(n), M((size_t)n * n), z(in.g.edges.size()), zsum(n);
    const int H = 64;  // history length for the multi-scale statistic
    std::vector<double> hist, s8, s64;
    if (p.rule == Rule::MultiScale) {
        hist.assign((size_t)H * n, 0.0);
        s8.assign(n, 0.0);
        s64.assign(n, 0.0);
    }
    for (int t = 0; t < T; ++t) {
        const double* al = &in.alpha[(size_t)t * n];
        const double* v = &in.v[(size_t)t * n];
        for (int i = 0; i < n; ++i) {
            double d = t ? v[i] - vprev[i] : 0.0;
            c0[i] = p.gamma * c0[i] + (1 - p.gamma) * d * d;
            c1[i] = p.gamma * c1[i] + (1 - p.gamma) * d * dprev[i];
            dprev[i] = d;
            vprev[i] = v[i];
            double l;
            if (p.rule == Rule::Star) l = lambdaStar(in.mu[i]);
            else if (p.rule == Rule::Global) l = std::exp(p.a);
            else if (p.rule == Rule::PerAgent) l = p.perAgent[i];
            else {
                double e;
                if (p.rule == Rule::Feature) e = p.a + p.b * c1[i] / (c0[i] + 1e-12);
                else {
                    if (t >= 8) { double d8 = v[i] - hist[(size_t)((t - 8) % H) * n + i]; s8[i] = p.gamma * s8[i] + (1 - p.gamma) * d8 * d8; }
                    if (t >= 64) { double d64 = v[i] - hist[(size_t)((t - 64) % H) * n + i]; s64[i] = p.gamma * s64[i] + (1 - p.gamma) * d64 * d64; }
                    hist[(size_t)(t % H) * n + i] = v[i];
                    double f8 = (t >= 8 && c0[i] > 0 && s8[i] > 0) ? std::log(s8[i] / c0[i]) / std::log(8.0) : 0.0;
                    double f64 = (t >= 64 && c0[i] > 0 && s64[i] > 0) ? std::log(s64[i] / c0[i]) / std::log(64.0) : f8;
                    e = p.a + p.b * f8 + p.b2 * f64;
                }
                l = std::min(p.lamHi, std::max(p.lamLo, std::exp(e)));
                if (lamPrev[i] > 0) l = std::min(l, lamPrev[i] + 0.9 * in.mu[i]);  // keeps lambda_t < mu + lambda_{t-1}
            }
            lam[i] = lamPrev[i] = l;
            out.lam[(size_t)t * n + i] = l;
        }
        double* x = &out.x[(size_t)t * n];
        if (K == 0) {
            for (int i = 0; i < n; ++i) {
                dg[i] = al[i] + lam[i];
                rhs[i] = al[i] * v[i] + lam[i] * xprev[i];
            }
            assemble(in.g, in.beta, dg.data(), M);
            cholesky(M, n);
            cholSolve(M, n, rhs.data());
            for (int i = 0; i < n; ++i) x[i] = rhs[i];
        } else {
            const auto& E = in.g.edges;
            if (inner.proposals) {
                for (int i = 0; i < n; ++i) x[i] = (al[i] * v[i] + lam[i] * xprev[i]) / (al[i] + lam[i]);
                for (size_t e = 0; e < z.size(); ++e) z[e] = 0.5 * (x[E[e].first] + x[E[e].second]);
            } else {
                for (size_t e = 0; e < z.size(); ++e) {
                    int a = E[e].first, b = E[e].second;
                    z[e] = 0.5 * (xprev[a] + xprev[b]) + inner.extrap * 0.5 * (xprev[a] - xpp[a] + xprev[b] - xpp[b]);
                }
            }
            for (int k = 0; k < K; ++k) {
                std::fill(zsum.begin(), zsum.end(), 0.0);
                for (size_t e = 0; e < z.size(); ++e) {
                    zsum[E[e].first] += z[e];
                    zsum[E[e].second] += z[e];
                }
                for (int i = 0; i < n; ++i)
                    x[i] = (al[i] * v[i] + lam[i] * xprev[i] + 2 * in.beta * zsum[i]) / (al[i] + lam[i] + 2 * in.beta * (double)in.g.nbr[i].size());
                if (inner.proposals && k == K - 1) break;  // the proposal exchange already used one of the K exchanges
                double w = inner.omegaK.empty() ? inner.omega : inner.omegaK[k];
                for (size_t e = 0; e < z.size(); ++e) z[e] += w * (0.5 * (x[E[e].first] + x[E[e].second]) - z[e]);
            }
        }
        for (int i = 0; i < n; ++i) {
            xpp[i] = xprev[i];
            xprev[i] = x[i];
        }
    }
    return out;
}

inline RunOut runOnline(const Instance& in, const RuleParams& p, int K = 0) {
    Inner inner;
    inner.K = K;
    return runOnline(in, p, inner);
}

struct BoundOut {
    bool ok;
    double bound, lhs, rhs;
};

// Draft inequality for any comparator xs:  sum_t [H_t + sum_i lam_t^i M_t^i]  <=  sum_t [H*_t + sum_i c_t^i M*_t^i],
// c_t^i = lam_t^i (mu_i + lam_{t-1}^i) / (mu_i + lam_{t-1}^i - lam_t^i), c_0^i = lam_0^i; then CR <= max(1, c_max) / min(1, lam_min).
inline BoundOut checkBound(const Instance& in, const RunOut& r, const std::vector<double>& xs) {
    int n = in.n(), T = in.T;
    double lhs = 0, rhs = 0, cmax = 0, lmin = 1e300;
    for (int t = 0; t < T; ++t) {
        for (int i = 0; i < n; ++i) {
            size_t id = (size_t)t * n + i;
            double al = in.alpha[id], v = in.v[id], l = r.lam[id];
            double x = r.x[id], xp = t ? r.x[id - n] : 0.0, s = xs[id], sp = t ? xs[id - n] : 0.0;
            double c = t ? l * (in.mu[i] + r.lam[id - n]) / (in.mu[i] + r.lam[id - n] - l) : l;
            lhs += 0.5 * al * (x - v) * (x - v) + l * 0.5 * (x - xp) * (x - xp);
            rhs += 0.5 * al * (s - v) * (s - v) + c * 0.5 * (s - sp) * (s - sp);
            cmax = std::max(cmax, c);
            lmin = std::min(lmin, l);
        }
        for (auto& e : in.g.edges) {
            double d1 = r.x[(size_t)t * n + e.first] - r.x[(size_t)t * n + e.second];
            double d2 = xs[(size_t)t * n + e.first] - xs[(size_t)t * n + e.second];
            lhs += 0.5 * in.beta * d1 * d1;
            rhs += 0.5 * in.beta * d2 * d2;
        }
    }
    BoundOut b;
    b.lhs = lhs;
    b.rhs = rhs;
    b.bound = std::max(1.0, cmax) / std::min(1.0, lmin);
    b.ok = lhs <= rhs * (1 + 1e-9) + 1e-9;
    return b;
}
