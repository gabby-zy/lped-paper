// Helpers shared by the experiment programs: data sets with cached hindsight optimum, tuning of the rules, bound statistics.
#pragma once
#include "soco.hpp"

struct CostParts {
    double hit = 0, sw = 0, dis = 0;
    double total() const { return hit + sw + dis; }
};

inline CostParts costParts(const Instance& in, const std::vector<double>& x) {
    int n = in.n();
    CostParts c;
    for (int t = 0; t < in.T; ++t) {
        for (int i = 0; i < n; ++i) {
            size_t id = (size_t)t * n + i;
            double dh = x[id] - in.v[id], ds = x[id] - (t ? x[id - n] : 0.0);
            c.hit += 0.5 * in.alpha[id] * dh * dh;
            c.sw += 0.5 * ds * ds;
        }
        for (auto& e : in.g.edges) {
            double d = x[(size_t)t * n + e.first] - x[(size_t)t * n + e.second];
            c.dis += 0.5 * in.beta * d * d;
        }
    }
    return c;
}

struct Dataset {
    std::vector<Instance> ins;
    std::vector<double> opt;  // hindsight-optimal cost of each instance
    CostParts optParts;       // summed over the instances

    void add(Instance&& in) {
        std::vector<double> xs = offlineOpt(in);
        CostParts p = costParts(in, xs);
        opt.push_back(p.total());
        optParts.hit += p.hit;
        optParts.sw += p.sw;
        optParts.dis += p.dis;
        ins.push_back(std::move(in));
    }
};

// total cost of the rule divided by the hindsight-optimal cost, summed over the (first `limit`) instances
inline double ratio(const Dataset& d, const RuleParams& p, int K = 0, int limit = -1) {
    double c = 0, o = 0;
    int m = limit < 0 ? (int)d.ins.size() : std::min(limit, (int)d.ins.size());
    for (int k = 0; k < m; ++k) {
        c += totalCost(d.ins[k], runOnline(d.ins[k], p, K).x);
        o += d.opt[k];
    }
    return c / o;
}

inline RuleParams starRule() { return RuleParams(); }
inline RuleParams tuneGlobal(const Dataset& d);

inline double ratio(const Dataset& d, const RuleParams& p, const Inner& inner) {
    double c = 0, o = 0;
    for (size_t k = 0; k < d.ins.size(); ++k) {
        c += totalCost(d.ins[k], runOnline(d.ins[k], p, inner).x);
        o += d.opt[k];
    }
    return c / o;
}

// cost / hindsight optimum for K = 1..: plain inner loop, three warm starts, and the best over-relaxation factor
inline void printInnerSweep(const Dataset& test, const RuleParams& p) {
    std::printf("%-6s | %-16s | %-18s | %-20s | %-22s | %s\n", "K", "previous actions", "+ over-relax (best)", "extrapolated actions", "local proposals first", "proposals + over-relax (best)");
    const double omegas[] = {1.3, 1.6, 1.9};
    for (int K : {1, 2, 3, 5, 10, 20, 50}) {
        Inner a;
        a.K = K;
        double plain = ratio(test, p, a), bestO = 1e300, bestPO = 1e300;
        for (double w : omegas) { Inner b = a; b.omega = w; bestO = std::min(bestO, ratio(test, p, b)); }
        Inner ext = a, prop = a;
        ext.extrap = 1.0;
        prop.proposals = true;
        for (double w : omegas) { Inner b = prop; b.omega = w; bestPO = std::min(bestPO, ratio(test, p, b)); }
        std::printf("%-6d | %-16.3f | %-18.3f | %-20.3f | %-22.3f | %.3f\n", K, plain, bestO, ratio(test, p, ext), ratio(test, p, prop), bestPO);
    }
    std::printf("%-6s | %.3f\n", "exact", ratio(test, p));
}

struct InnerTuned {
    RuleParams rule;
    Inner inner;
};

// Tuning for a budget of K exchanges per slot, on the data set d.
//   level 0: only the weight lambda
//   level 1: lambda, one over-relaxation factor and (without proposals) the extrapolation factor
//   level 2: as level 1, then a separate factor for every exchange (the simplest "unrolled" learned inner loop)
inline InnerTuned tuneInner(const Dataset& d, int K, bool proposals, int level) {
    InnerTuned best;
    best.rule.rule = Rule::Global;
    best.inner.K = K;
    best.inner.proposals = proposals;
    double bv = 1e300;
    auto eval = [&](const InnerTuned& c) { return ratio(d, c.rule, c.inner); };
    auto tryIt = [&](const InnerTuned& c) {
        double v = eval(c);
        if (v < bv) { bv = v; best = c; return true; }
        return false;
    };
    bool useExtrap = level >= 1 && !proposals;
    for (double lam : {0.03, 0.1, 0.3, 0.618, 1.3, 3.0, 8.0})
        for (double w : {1.0, 1.5, 1.9})
            for (double ex : {0.0, 0.5, 1.0}) {
                if (level == 0 && w != 1.0) continue;
                if (!useExtrap && ex > 0) continue;
                InnerTuned c = best;
                c.rule.a = std::log(lam);
                c.inner.omega = w;
                c.inner.extrap = ex;
                tryIt(c);
            }
    double da = 0.3, dw = 0.15, de = 0.2;
    for (int it = 0; it < 30; ++it) {
        bool improved = false;
        for (int dir = 0; dir < 6; ++dir) {
            InnerTuned c = best;
            if (dir == 0) c.rule.a += da;
            else if (dir == 1) c.rule.a -= da;
            else if (level == 0) continue;
            else if (dir == 2) c.inner.omega = std::min(1.98, c.inner.omega + dw);
            else if (dir == 3) c.inner.omega = std::max(0.3, c.inner.omega - dw);
            else if (!useExtrap) continue;
            else if (dir == 4) c.inner.extrap += de;
            else c.inner.extrap = std::max(0.0, c.inner.extrap - de);
            if (tryIt(c)) improved = true;
        }
        if (!improved) { da *= 0.6; dw *= 0.6; de *= 0.6; }
    }
    if (level < 2 || K < 2) return best;
    best.inner.omegaK.assign(K, best.inner.omega);
    da = 0.2, dw = 0.3, de = 0.2;
    for (int it = 0; it < 40; ++it) {
        bool improved = false;
        for (int dir = 0; dir < 4 + 2 * (K - 1); ++dir) {
            InnerTuned c = best;
            if (dir == 0) c.rule.a += da;
            else if (dir == 1) c.rule.a -= da;
            else if (dir == 2) { if (!useExtrap) continue; c.inner.extrap += de; }
            else if (dir == 3) { if (!useExtrap) continue; c.inner.extrap = std::max(0.0, c.inner.extrap - de); }
            else {
                double& w = c.inner.omegaK[(dir - 4) / 2];
                w = (dir % 2 == 0) ? std::min(6.0, w + dw) : std::max(0.0, w - dw);
            }
            if (tryIt(c)) improved = true;
        }
        if (!improved) { da *= 0.6; dw *= 0.6; de *= 0.6; }
    }
    return best;
}

// For each budget K (exchanges per slot): cost / hindsight optimum on `test`, parameters fitted on `train`.
inline void printBudgetTable(const Dataset& train, const Dataset& test) {
    std::printf("%-3s | %-7s | %-13s | %-40s | %-30s | %-22s | %s\n", "K", "lambda*", "tuned lambda", "tuned lambda, omega, extrapolation", "proposals first: lambda, omega",
                "factor per exchange", "proposals + factor per exchange");
    for (int K : {1, 2, 3, 5, 10}) {
        Inner plain;
        plain.K = K;
        InnerTuned l0 = tuneInner(train, K, false, 0), a = tuneInner(train, K, false, 1), b = tuneInner(train, K, true, 1);
        InnerTuned a2 = tuneInner(train, K, false, 2), b2 = tuneInner(train, K, true, 2);
        std::printf("%-3d | %-7.3f | %.3f (%5.2f) | %.3f (lambda=%5.2f, omega=%4.2f, ex=%4.2f) | %.3f (lambda=%5.2f, omega=%4.2f) | %-22.3f | %.3f\n", K, ratio(test, starRule(), plain),
                    ratio(test, l0.rule, l0.inner), std::exp(l0.rule.a), ratio(test, a.rule, a.inner), std::exp(a.rule.a), a.inner.omega, a.inner.extrap,
                    ratio(test, b.rule, b.inner), std::exp(b.rule.a), b.inner.omega, ratio(test, a2.rule, a2.inner), ratio(test, b2.rule, b2.inner));
    }
    RuleParams gl = tuneGlobal(train);
    std::printf("exact inner solve: lambda* %.3f, one tuned lambda %.3f (lambda=%.2f)\n", ratio(test, starRule()), ratio(test, gl), std::exp(gl.a));
}

inline RuleParams tuneGlobal(const Dataset& d) {
    RuleParams best;
    best.rule = Rule::Global;
    double bv = 1e300, lo = std::log(0.003), hi = std::log(10.0);
    for (int j = 0; j <= 48; ++j) {
        RuleParams p = best;
        p.a = lo + j * (hi - lo) / 48;
        double v = ratio(d, p);
        if (v < bv) { bv = v; best = p; }
    }
    return best;
}

inline RuleParams tuneFeature(const Dataset& d, double gamma) {
    RuleParams best;
    best.rule = Rule::Feature;
    best.gamma = gamma;
    best.lamLo = 0.003;
    double bv = 1e300, lo = std::log(0.003), hi = std::log(10.0);
    const double bs[] = {-5, -4, -3, -2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1, 2};
    for (int j = 0; j <= 24; ++j)
        for (double b : bs) {
            RuleParams p = best;
            p.a = lo + j * (hi - lo) / 24;
            p.b = b;
            double v = ratio(d, p);
            if (v < bv) { bv = v; best = p; }
        }
    double da = 0.15, db = 0.25;
    for (int it = 0; it < 24; ++it) {
        bool improved = false;
        for (int dir = 0; dir < 4; ++dir) {
            RuleParams p = best;
            if (dir == 0) p.a += da; else if (dir == 1) p.a -= da; else if (dir == 2) p.b += db; else p.b -= db;
            double v = ratio(d, p);
            if (v < bv) { bv = v; best = p; improved = true; }
        }
        if (!improved) { da *= 0.5; db *= 0.5; }
    }
    return best;
}

inline RuleParams tuneMultiScale(const Dataset& d, double gamma) {
    RuleParams best;
    best.rule = Rule::MultiScale;
    best.gamma = gamma;
    best.lamLo = 0.003;
    double bv = 1e300, lo = std::log(0.003), hi = std::log(10.0);
    const double bs[] = {-3, -1.5, 0, 1.5};
    const double cs[] = {-6, -4, -2.5, -1.5, -0.5, 0, 1};
    for (int j = 0; j <= 16; ++j)
        for (double b : bs)
            for (double c : cs) {
                RuleParams p = best;
                p.a = lo + j * (hi - lo) / 16;
                p.b = b;
                p.b2 = c;
                double v = ratio(d, p);
                if (v < bv) { bv = v; best = p; }
            }
    double da = 0.2, db = 0.4;
    for (int it = 0; it < 30; ++it) {
        bool improved = false;
        for (int dir = 0; dir < 6; ++dir) {
            RuleParams p = best;
            if (dir == 0) p.a += da; else if (dir == 1) p.a -= da; else if (dir == 2) p.b += db; else if (dir == 3) p.b -= db; else if (dir == 4) p.b2 += db; else p.b2 -= db;
            double v = ratio(d, p);
            if (v < bv) { bv = v; best = p; improved = true; }
        }
        if (!improved) { da *= 0.5; db *= 0.5; }
    }
    return best;
}

// Reference only: best fixed weight per agent, fitted on the evaluated instance itself.
inline double oraclePerAgentCost(const Instance& in, double startLam) {
    int n = in.n();
    RuleParams p;
    p.rule = Rule::PerAgent;
    p.perAgent.assign(n, startLam);
    double best = totalCost(in, runOnline(in, p).x);
    for (int sweep = 0; sweep < 2; ++sweep)
        for (int i = 0; i < n; ++i) {
            double keep = p.perAgent[i];
            for (int j = 0; j < 14; ++j) {
                p.perAgent[i] = 0.003 * std::pow(10.0 / 0.003, j / 13.0);
                double v = totalCost(in, runOnline(in, p).x);
                if (v < best) { best = v; keep = p.perAgent[i]; }
            }
            p.perAgent[i] = keep;
        }
    return best;
}

struct BoundStats {
    int violations = 0, runs = 0;
    double maxUse = 0, maxBound = 0, sumBound = 0;
};

inline void addBound(BoundStats& s, const Dataset& d, const RuleParams& p) {
    for (size_t k = 0; k < d.ins.size(); ++k) {
        RunOut r = runOnline(d.ins[k], p);
        BoundOut b = checkBound(d.ins[k], r, offlineOpt(d.ins[k]));
        s.runs++;
        if (!b.ok) s.violations++;
        s.maxUse = std::max(s.maxUse, totalCost(d.ins[k], r.x) / d.opt[k] / b.bound);
        s.maxBound = std::max(s.maxBound, b.bound);
        s.sumBound += b.bound;
    }
}
