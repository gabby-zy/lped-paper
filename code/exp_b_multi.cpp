// Synthetic multi-agent experiments on a ring. All numbers are total cost / hindsight-optimal cost.
//   exp_b_multi        direction B: each agent picks its own regularization weight lambda inside the ACORD-type round
//                      problem (worst-case-optimal lambda*, one tuned global lambda, shared rules driven by a local statistic)
//   exp_b_multi inner  direction A: the round problem is solved with only K exchanges between neighbours
#include "soco_exp.hpp"
#include <chrono>

// family 0: every agent has its own target (noisy agents: pure noise; the others: own smooth wave)
// family 1: all agents see the same signal plus private noise (noisy agents: large noise; the others: small)
// family 2: the signal is a wave travelling around the ring, plus private noise
struct TraceCfg {
    int family = 0;
    int T = 300;
    double fracNoisy = 0.5;   // share of noisy agents
    double switchProb = 0.0;  // per-round probability that an agent changes type
    double noisyStd = 2.0, cleanStd = 0.3, trendAmp = 5.0, trendPeriod = 80.0, trendNoise = 0.1, commonStd = 0.1;
    double alphaLo = 1.0, alphaHi = 1.0;
};

static Instance makeInstance(const Graph& g, double beta, const TraceCfg& c, uint64_t seed) {
    Rng r(seed);
    Instance in;
    in.g = g;
    in.T = c.T;
    in.beta = beta;
    int n = g.n;
    in.alpha.resize((size_t)c.T * n);
    in.v.resize((size_t)c.T * n);
    in.mu.resize(n);
    std::vector<char> noisy(n);
    std::vector<double> phase(n), base(n, 0.0), al(n);
    for (int i = 0; i < n; ++i) {
        noisy[i] = r.uniform() < c.fracNoisy;
        phase[i] = 6.283185307179586 * r.uniform();
        al[i] = c.alphaLo + (c.alphaHi - c.alphaLo) * r.uniform();
        in.mu[i] = al[i];
    }
    const double twoPi = 6.283185307179586;
    double common = 0, w = twoPi / c.trendPeriod, phase0 = twoPi * r.uniform();
    for (int t = 0; t < c.T; ++t) {
        common += c.commonStd * r.gauss();
        for (int i = 0; i < n; ++i) {
            if (c.switchProb > 0 && r.uniform() < c.switchProb) noisy[i] = !noisy[i];
            double target;
            if (c.family == 0) {
                if (noisy[i]) target = common + base[i] + c.noisyStd * r.gauss();
                else {
                    base[i] += c.trendAmp * (std::sin(w * (t + 1) + phase[i]) - std::sin(w * t + phase[i]));
                    target = common + base[i] + c.trendNoise * r.gauss();
                }
            } else {
                double shift = c.family == 2 ? twoPi * i / n : 0.0;
                double signal = common + c.trendAmp * (std::sin(w * t + phase0 - shift) - std::sin(phase0 - shift));
                target = signal + (noisy[i] ? c.noisyStd : c.cleanStd) * r.gauss();
            }
            in.alpha[(size_t)t * n + i] = al[i];
            in.v[(size_t)t * n + i] = target;
        }
    }
    return in;
}

static Dataset makeSet(const Graph& g, double beta, const TraceCfg& c, uint64_t seed0, int count) {
    Dataset d;
    for (int k = 0; k < count; ++k) d.add(makeInstance(g, beta, c, seed0 + k));
    return d;
}

static const char* familyName(int f) {
    return f == 0 ? "independent targets" : f == 1 ? "shared signal + private noise" : "travelling wave + private noise";
}

static void innerSection() {
    Graph ring20 = ringGraph(20);
    std::printf("\n== inner loop limited to K exchanges per slot (family 1, beta = 10, ring of 20; lambda*); numbers are cost / hindsight optimum\n");
    TraceCfg c;
    c.family = 1;
    printInnerSweep(makeSet(ring20, 10.0, c, 52000, 40), starRule());
    std::printf("-- same with a signal 4x slower\n");
    c.trendPeriod = 320;
    printInnerSweep(makeSet(ring20, 10.0, c, 53000, 40), starRule());
    std::printf("-- same with beta = 1\n");
    c.trendPeriod = 80;
    printInnerSweep(makeSet(ring20, 1.0, c, 54000, 40), starRule());

    std::printf("\n== budget of K exchanges per slot, parameters fitted on 16 training instances, tested on 40 others (family 1, ring of 20)\n");
    for (double beta : {10.0, 1.0}) {
        std::printf("-- beta = %.0f\n", beta);
        printBudgetTable(makeSet(ring20, beta, c, 2000, 16), makeSet(ring20, beta, c, 52000, 40));
    }
    std::printf("-- beta = 10, tested on a ring of 60 with the parameters fitted on the ring of 20\n");
    printBudgetTable(makeSet(ring20, 10.0, c, 2000, 16), makeSet(ringGraph(60), 10.0, c, 56000, 16));
    std::printf("-- beta = 10, every agent linked to its 4 nearest neighbours\n");
    printBudgetTable(makeSet(ringGraph(20, 2), 10.0, c, 2000, 16), makeSet(ringGraph(20, 2), 10.0, c, 52000, 40));
    std::printf("-- beta = 10, family 2 (travelling wave: neighbours' targets differ systematically)\n");
    c.family = 2;
    printBudgetTable(makeSet(ring20, 10.0, c, 2000, 16), makeSet(ring20, 10.0, c, 52000, 40));
    std::printf("-- beta = 10, family 0 (independent targets)\n");
    c.family = 0;
    printBudgetTable(makeSet(ring20, 10.0, c, 2000, 16), makeSet(ring20, 10.0, c, 52000, 40));
}

int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    if (argc > 1 && std::string(argv[1]) == "inner") {
        innerSection();
        std::printf("elapsed %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        return 0;
    }

    {   // self-test
        TraceCfg c;
        Instance in = makeInstance(ringGraph(20), 10.0, c, 42);
        std::printf("self-test: gradient residual at the hindsight optimum (ring 20, beta 10) = %.2e\n", optResidual(in, offlineOpt(in)));
        c.fracNoisy = 1.0; c.commonStd = 0; c.T = 4000;
        Dataset one = makeSet(ringGraph(1), 0.0, c, 7, 4);
        std::printf("self-test: single agent, white-noise target, lambda*: cost/OPT = %.4f (theory 1.3820)\n\n", ratio(one, starRule()));
    }

    RuleParams keepGlobal, keepSlow;  // tuned on family 1, fixed types, beta = 1, ring of 20; reused in the transfer test
    BoundStats bs;
    Graph ring20 = ringGraph(20);

    for (int family = 0; family < 3; ++family)
        for (int switching = 0; switching < 2; ++switching) {
            TraceCfg c;
            c.family = family;
            if (switching) { c.switchProb = 0.01; c.T = 600; }
            std::printf("== family %d (%s), %s: ring of 20, T = %d, 16 training / 40 test instances; numbers are cost / hindsight optimum\n",
                        family, familyName(family), switching ? "agents switch type about every 100 rounds" : "fixed agent types", c.T);
            std::printf("%-5s | %-26s | %-7s | %-20s | %-30s | %-30s | %-40s | %s\n", "beta", "OPT cost: hit/switch/dissim", "lambda*", "one tuned lambda",
                        "rule on rho, slow statistic", "rule on rho, fast statistic", "rule on multi-scale statistic", "per-agent oracle vs rho rule vs multi-scale (10 inst.)");
            for (double beta : {0.0, 1.0, 10.0}) {
                uint64_t seed = 1000 * (family + 1) + 100 * switching;
                Dataset train = makeSet(ring20, beta, c, seed, 16), test = makeSet(ring20, beta, c, seed + 50000, 40);
                RuleParams gl = tuneGlobal(train), slow = tuneFeature(train, 0.98), fast = tuneFeature(train, 0.8), ms = tuneMultiScale(train, 0.98);
                double tot = test.optParts.total(), oc = 0, oo = 0;
                for (int k = 0; k < 10; ++k) { oc += oraclePerAgentCost(test.ins[k], std::exp(gl.a)); oo += test.opt[k]; }
                std::printf("%-5.0f | %3.0f%% / %3.0f%% / %3.0f%%%*s | %-7.3f | %.3f (lambda=%5.3f) | %.3f (a=%+5.2f, b=%+5.2f)    | %.3f (a=%+5.2f, b=%+5.2f)    | %.3f (a=%+5.2f, b=%+5.2f, b2=%+5.2f)    | %.3f vs %.3f vs %.3f\n",
                            beta, 100 * test.optParts.hit / tot, 100 * test.optParts.sw / tot, 100 * test.optParts.dis / tot, 8, "",
                            ratio(test, starRule()), ratio(test, gl), std::exp(gl.a), ratio(test, slow), slow.a, slow.b, ratio(test, fast), fast.a, fast.b,
                            ratio(test, ms), ms.a, ms.b, ms.b2, oc / oo, ratio(test, slow, 0, 10), ratio(test, ms, 0, 10));
                addBound(bs, test, slow);
                addBound(bs, test, fast);
                addBound(bs, test, ms);
                if (family == 1 && !switching && beta == 1.0) { keepGlobal = gl; keepSlow = slow; }
            }
            std::printf("\n");
        }

    std::printf("== transfer without retuning (parameters from family 1, fixed types, beta = 1, ring of 20, half noisy)\n");
    std::printf("%-32s | %-7s | %-19s | %-15s | %-17s | %s\n", "target setting", "lambda*", "global, transferred", "global, retuned", "rule, transferred", "rule, retuned");
    struct Target { const char* name; Graph g; double fracNoisy; double period; };
    std::vector<Target> targets = {
        {"ring of 60", ringGraph(60), 0.5, 80},
        {"40 agents, degree 4", ringGraph(40, 2), 0.5, 80},
        {"ring of 20, 80% noisy agents", ringGraph(20), 0.8, 80},
        {"ring of 20, 20% noisy agents", ringGraph(20), 0.2, 80},
        {"ring of 20, signal 4x slower", ringGraph(20), 0.5, 320},
    };
    for (size_t k = 0; k < targets.size(); ++k) {
        TraceCfg c;
        c.family = 1;
        c.fracNoisy = targets[k].fracNoisy;
        c.trendPeriod = targets[k].period;
        Dataset train = makeSet(targets[k].g, 1.0, c, 20000 + 100 * k, 12), test = makeSet(targets[k].g, 1.0, c, 30000 + 100 * k, 24);
        RuleParams gl2 = tuneGlobal(train), slow2 = tuneFeature(train, 0.98);
        std::printf("%-32s | %-7.3f | %-19.3f | %-15.3f | %-17.3f | %.3f\n", targets[k].name,
                    ratio(test, starRule()), ratio(test, keepGlobal), ratio(test, gl2), ratio(test, keepSlow), ratio(test, slow2));
        addBound(bs, test, keepSlow);
    }

    std::printf("\n== bound check over %d runs of the shared rule: violations of the inequality = %d; largest (cost ratio / certified bound) = %.3f; certified bound: mean %.1f, max %.1f\n",
                bs.runs, bs.violations, bs.maxUse, bs.sumBound / bs.runs, bs.maxBound);
    std::printf("elapsed %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
}
