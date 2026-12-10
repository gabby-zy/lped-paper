// Shared helpers for the L-PED experiments: data sets of instances, parallel evaluation, tuning, CMA-ES.
#pragma once
#include "dol.hpp"
#include <omp.h>

namespace dol {

struct DataSet {
    std::vector<Instance> inst;
    Vec ref;   // regret of the reference run (PED with theta = 1) per instance
};

inline DataSet makeSet(const Family& fam, uint64_t seed0, int count) {
    DataSet ds;
    ds.inst.resize(count);
    ds.ref.resize(count);
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < count; k++) {
        ds.inst[k] = makeInstance(fam, seed0 + (uint64_t)k);
        Rule one; one.kind = 0; one.theta0 = 1.0;
        ds.ref[k] = runPED(ds.inst[k], one).regret;
    }
    return ds;
}

struct Summary {
    double ratio = 0, ratioSe = 0;   // mean and standard error of regret / reference regret
    double regret = 0, track = 0, latent = 0, theta = 0;
    int diverged = 0;
    Vec perInst;                     // regret ratio per instance
};

// Evaluates fn on every instance in parallel and summarizes the regret relative to the reference.
inline Summary evalSet(const DataSet& ds, const std::function<RunStats(const Instance&)>& fn) {
    int K = (int)ds.inst.size();
    std::vector<RunStats> rs(K);
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < K; k++) rs[k] = fn(ds.inst[k]);
    Summary s;
    s.perInst.resize(K);
    double sum = 0, sq = 0;
    for (int k = 0; k < K; k++) {
        double r = rs[k].diverged ? 1e6 : rs[k].regret / ds.ref[k];
        if (rs[k].diverged) s.diverged++;
        s.perInst[k] = r;
        sum += r; sq += r * r;
        s.regret += rs[k].regret / K; s.track += rs[k].track / K; s.latent += rs[k].latent / K; s.theta += rs[k].thetaMean / K;
    }
    s.ratio = sum / K;
    s.ratioSe = K > 1 ? std::sqrt(std::max(0.0, sq / K - s.ratio * s.ratio) / (K - 1)) : 0;
    return s;
}

// mean and standard error of the paired relative change (a - b) / b
inline void pairedChange(const Vec& a, const Vec& b, double& mean, double& se, int& wins) {
    int K = (int)a.size();
    double sum = 0, sq = 0;
    wins = 0;
    for (int k = 0; k < K; k++) {
        double c = (a[k] - b[k]) / b[k];
        sum += c; sq += c * c;
        if (a[k] < b[k]) wins++;
    }
    mean = sum / K;
    se = std::sqrt(std::max(0.0, sq / K - mean * mean) / std::max(1, K - 1));
}

// Golden-section style search of one positive scalar on a log grid followed by a local refinement.
inline double tuneLog(const std::function<double(double)>& obj, double lo, double hi, int gridPts, double* bestVal = nullptr) {
    double best = lo, bv = 1e300;
    for (int k = 0; k < gridPts; k++) {
        double v = lo * std::pow(hi / lo, k / (double)(gridPts - 1));
        double o = obj(v);
        if (o < bv) { bv = o; best = v; }
    }
    double step = std::pow(hi / lo, 1.0 / (gridPts - 1));
    for (int it = 0; it < 6; it++) {
        step = std::sqrt(step);
        for (double v : {best / step, best * step}) {
            double o = obj(v);
            if (o < bv) { bv = o; best = v; }
        }
    }
    if (bestVal) *bestVal = bv;
    return best;
}

// ---------------------------------------------------------------- CMA-ES (Hansen), minimization
struct CmaEs {
    int N, lambda, mu;
    Vec mean, weights, pc, ps, C, B, Dg, bestX;
    double sigma, mueff, cs, ds, cc, c1, cmu, chiN, bestF = 1e300;
    int gen = 0;
    Rng rng;
    CmaEs(const Vec& x0, double sigma0, int lam, uint64_t seed) : N((int)x0.size()), lambda(lam), mean(x0), sigma(sigma0), rng(seed) {
        mu = lambda / 2;
        weights.resize(mu);
        double sw = 0;
        for (int i = 0; i < mu; i++) { weights[i] = std::log(mu + 0.5) - std::log(i + 1.0); sw += weights[i]; }
        double sw2 = 0;
        for (auto& w : weights) { w /= sw; sw2 += w * w; }
        mueff = 1 / sw2;
        cs = (mueff + 2) / (N + mueff + 5);
        ds = 1 + 2 * std::max(0.0, std::sqrt((mueff - 1) / (N + 1)) - 1) + cs;
        cc = (4 + mueff / N) / (N + 4 + 2 * mueff / N);
        c1 = 2 / ((N + 1.3) * (N + 1.3) + mueff);
        cmu = std::min(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((N + 2.0) * (N + 2.0) + mueff));
        chiN = std::sqrt((double)N) * (1 - 1.0 / (4 * N) + 1.0 / (21.0 * N * N));
        pc.assign(N, 0.0); ps.assign(N, 0.0);
        C.assign((size_t)N * N, 0.0); B.assign((size_t)N * N, 0.0); Dg.assign(N, 1.0);
        for (int i = 0; i < N; i++) { C[(size_t)i * N + i] = 1; B[(size_t)i * N + i] = 1; }
        bestX = x0;
    }
    // one generation; obj evaluates a whole population (so the caller can parallelize)
    void step(const std::function<void(const std::vector<Vec>&, Vec&)>& obj) {
        std::vector<Vec> xs(lambda, Vec(N)), zs(lambda, Vec(N));
        for (int k = 0; k < lambda; k++) {
            for (int i = 0; i < N; i++) zs[k][i] = rng.normal();
            for (int i = 0; i < N; i++) {
                double s = 0;
                for (int j = 0; j < N; j++) s += B[(size_t)i * N + j] * Dg[j] * zs[k][j];
                xs[k][i] = mean[i] + sigma * s;
            }
        }
        Vec f(lambda);
        obj(xs, f);
        std::vector<int> idx(lambda);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](int a, int b) { return f[a] < f[b]; });
        if (f[idx[0]] < bestF) { bestF = f[idx[0]]; bestX = xs[idx[0]]; }
        Vec old = mean, zmean(N, 0.0);
        for (int i = 0; i < N; i++) {
            double s = 0;
            for (int k = 0; k < mu; k++) s += weights[k] * xs[idx[k]][i];
            mean[i] = s;
        }
        for (int i = 0; i < N; i++) for (int k = 0; k < mu; k++) zmean[i] += weights[k] * zs[idx[k]][i];
        // ps: C^{-1/2} (mean - old) / sigma = B zmean
        for (int i = 0; i < N; i++) {
            double s = 0;
            for (int j = 0; j < N; j++) s += B[(size_t)i * N + j] * zmean[j];
            ps[i] = (1 - cs) * ps[i] + std::sqrt(cs * (2 - cs) * mueff) * s;
        }
        double psn = 0;
        for (double v : ps) psn += v * v;
        psn = std::sqrt(psn);
        gen++;
        bool hsig = psn / std::sqrt(1 - std::pow(1 - cs, 2.0 * gen)) / chiN < 1.4 + 2.0 / (N + 1);
        for (int i = 0; i < N; i++) pc[i] = (1 - cc) * pc[i] + (hsig ? std::sqrt(cc * (2 - cc) * mueff) : 0.0) * (mean[i] - old[i]) / sigma;
        double a = 1 - c1 - cmu, bcorr = hsig ? 0.0 : c1 * cc * (2 - cc);
        for (int i = 0; i < N; i++)
            for (int j = 0; j <= i; j++) {
                double v = (a + bcorr) * C[(size_t)i * N + j] + c1 * pc[i] * pc[j];
                for (int k = 0; k < mu; k++)
                    v += cmu * weights[k] * (xs[idx[k]][i] - old[i]) * (xs[idx[k]][j] - old[j]) / (sigma * sigma);
                C[(size_t)i * N + j] = v; C[(size_t)j * N + i] = v;
            }
        sigma *= std::exp((cs / ds) * (psn / chiN - 1));
        Vec w;
        jacobiEig(C, N, w, &B);
        for (int i = 0; i < N; i++) Dg[i] = std::sqrt(std::max(w[i], 1e-20));
    }
};

inline void saveVec(const std::string& path, const Vec& v) {
    std::ofstream f(path);
    f.precision(17);
    for (double x : v) f << x << "\n";
}
inline Vec loadVec(const std::string& path) {
    std::ifstream f(path);
    Vec v;
    double x;
    while (f >> x) v.push_back(x);
    return v;
}

}  // namespace dol
