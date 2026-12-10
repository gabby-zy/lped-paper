// Experiments on the Azure LLM inference trace (2024): requests per minute of two services.
// All numbers are total cost / hindsight-optimal cost; the first 4 days are for tuning, the last 3 for testing.
//   exp_b_azure [csv]        direction B (choice of the weight lambda):
//                            part 1: a single agent tracks the normalised demand;
//                            part 2: 20 pools share one service's demand (random routing: 10 large pools, 10 small ones), coupled on a ring
//   exp_b_azure [csv] inner  direction A: the 20 pools solve each round with only K exchanges between neighbours
#include "soco_exp.hpp"
#include <chrono>
#include <cstdlib>
#include <fstream>

struct Series {
    const char* name;
    std::vector<double> y;
    size_t first = 0, last = 0;
};

static bool loadCsv(const char* path, Series& code, Series& conv) {
    std::ifstream f(path);
    if (!f) return false;
    std::string line;
    std::getline(f, line);
    while (std::getline(f, line)) {
        double col[7] = {0, 0, 0, 0, 0, 0, 0};
        size_t pos = 0;
        for (int k = 0; k < 7; ++k) {
            size_t nx = line.find(',', pos);
            col[k] = std::atof(line.substr(pos, nx == std::string::npos ? std::string::npos : nx - pos).c_str());
            if (nx == std::string::npos) break;
            pos = nx + 1;
        }
        code.y.push_back(col[1]);
        conv.y.push_back(col[4]);
    }
    for (Series* s : {&code, &conv}) {
        size_t n = s->y.size();
        s->first = 0;
        while (s->first < n && s->y[s->first] <= 0) ++s->first;
        s->last = n ? n - 1 : 0;
        while (s->last > s->first && s->y[s->last] <= 0) --s->last;
    }
    return true;
}

// one agent; demand divided by `scale` and shifted so that the segment starts at 0
static Instance singleInstance(const Series& s, size_t start, int T, double scale, double alpha) {
    Instance in;
    in.g = ringGraph(1);
    in.T = T;
    in.beta = 0;
    in.alpha.assign(T, alpha);
    in.mu.assign(1, alpha);
    in.v.resize(T);
    double base = s.y[start] / scale;
    for (int t = 0; t < T; ++t) in.v[t] = s.y[start + t] / scale - base;
    return in;
}

// each request goes to pool i with probability share[i]; a pool's target is its own load relative to its share
static Instance poolInstance(const Series& s, size_t start, int T, double scale, const Graph& g, double beta, double alpha,
                             const std::vector<double>& share, uint64_t seed) {
    Rng r(seed);
    int n = g.n;
    Instance in;
    in.g = g;
    in.T = T;
    in.beta = beta;
    in.alpha.assign((size_t)T * n, alpha);
    in.mu.assign(n, alpha);
    in.v.resize((size_t)T * n);
    double base = s.y[start] / scale;
    for (int t = 0; t < T; ++t) {
        double total = s.y[start + t];
        for (int i = 0; i < n; ++i) {
            double cnt = std::max(0.0, total * share[i] + std::sqrt(total * share[i] * (1 - share[i])) * r.gauss());
            in.v[(size_t)t * n + i] = cnt / (share[i] * scale) - base;
        }
    }
    return in;
}

int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    const char* path = argc > 1 ? argv[1] : "data\\azure_llm_2024_per_minute.csv";
    bool onlyInner = argc > 2 && std::string(argv[2]) == "inner";
    Series code, conv;
    code.name = "code";
    conv.name = "conversation";
    if (!loadCsv(path, code, conv)) {
        std::printf("cannot open %s\n", path);
        return 1;
    }
    const int day = 1440;
    BoundStats bs;

    for (Series* s : {&code, &conv}) {
        size_t first = s->first;
        int days = (int)((s->last - first + 1) / day);
        double meanTrain = 0, ch = 0;
        for (int t = 0; t < 4 * day; ++t) meanTrain += s->y[first + t] / (4.0 * day);
        Graph ring = ringGraph(20);
        std::vector<double> share(20);
        for (int i = 0; i < 20; ++i) share[i] = (i % 2 == 0) ? 0.09 : 0.01;
        if (onlyInner) {
            for (double beta : {1.0, 10.0}) {
                Dataset train, test;
                for (int d = 0; d < 4; ++d) train.add(poolInstance(*s, first + (size_t)d * day, day, meanTrain, ring, beta, 1.0, share, 100 + 10 * d));
                for (int d = 4; d < 7; ++d) test.add(poolInstance(*s, first + (size_t)d * day, day, meanTrain, ring, beta, 1.0, share, 100 + 10 * d));
                std::printf("== service '%s', 20 pools, beta = %.0f, lambda*: inner loop limited to K exchanges per slot; cost / hindsight optimum on 3 test days\n", s->name, beta);
                printInnerSweep(test, starRule());
                std::printf("-- budget of K exchanges per slot, parameters fitted on the 4 tuning days\n");
                printBudgetTable(train, test);
            }
            std::printf("\n");
            continue;
        }
        for (int t = 1; t < 4 * day; ++t) {
            double d = (s->y[first + t] - s->y[first + t - 1]) / meanTrain;
            ch += d * d / (4.0 * day - 1);
        }
        std::printf("== service '%s': %d days; first 4 days for tuning, last 3 for testing; mean %.0f requests/minute; minute-to-minute change (std) = %.1f%% of the mean\n",
                    s->name, days, meanTrain, 100 * std::sqrt(ch));

        std::printf("-- one agent; numbers are cost / hindsight optimum on the 3 test days\n");
        std::printf("%-6s | %-16s | %-22s | %-30s | %s\n", "alpha", "lambda*", "one tuned lambda", "rule on rho", "rule on multi-scale statistic");
        for (double alpha : {0.2, 1.0, 5.0}) {
            Dataset train, test;
            train.add(singleInstance(*s, first, 4 * day, meanTrain, alpha));
            test.add(singleInstance(*s, first + 4 * day, 3 * day, meanTrain, alpha));
            RuleParams gl = tuneGlobal(train), rho = tuneFeature(train, 0.98), ms = tuneMultiScale(train, 0.98);
            std::printf("%-6.1f | %.3f (%.3f)    | %.3f (lambda=%6.3f) | %.3f (a=%+5.2f, b=%+5.2f)    | %.3f (a=%+5.2f, b=%+5.2f, b2=%+5.2f)\n", alpha,
                        ratio(test, starRule()), lambdaStar(alpha), ratio(test, gl), std::exp(gl.a), ratio(test, rho), rho.a, rho.b, ratio(test, ms), ms.a, ms.b, ms.b2);
            addBound(bs, test, ms);
        }

        std::printf("-- 20 pools on a ring (10 with 9%% of the requests each, 10 with 1%% each), alpha = 1; 8 tuning and 6 test day-instances\n");
        std::printf("%-5s | %-26s | %-7s | %-22s | %-30s | %s\n", "beta", "OPT cost: hit/switch/dissim", "lambda*", "one tuned lambda", "rule on rho", "rule on multi-scale statistic");
        for (double beta : {0.0, 1.0, 10.0}) {
            Dataset train, test;
            for (int d = 0; d < 4; ++d)
                for (int rep = 0; rep < 2; ++rep) train.add(poolInstance(*s, first + (size_t)d * day, day, meanTrain, ring, beta, 1.0, share, 100 + 10 * d + rep));
            for (int d = 4; d < 7; ++d)
                for (int rep = 0; rep < 2; ++rep) test.add(poolInstance(*s, first + (size_t)d * day, day, meanTrain, ring, beta, 1.0, share, 100 + 10 * d + rep));
            RuleParams gl = tuneGlobal(train), rho = tuneFeature(train, 0.98), ms = tuneMultiScale(train, 0.98);
            double tot = test.optParts.total();
            std::printf("%-5.0f | %3.0f%% / %3.0f%% / %3.0f%%%*s | %-7.3f | %.3f (lambda=%6.3f) | %.3f (a=%+5.2f, b=%+5.2f)    | %.3f (a=%+5.2f, b=%+5.2f, b2=%+5.2f)\n",
                        beta, 100 * test.optParts.hit / tot, 100 * test.optParts.sw / tot, 100 * test.optParts.dis / tot, 8, "",
                        ratio(test, starRule()), ratio(test, gl), std::exp(gl.a), ratio(test, rho), rho.a, rho.b, ratio(test, ms), ms.a, ms.b, ms.b2);
            addBound(bs, test, ms);
        }
        std::printf("\n");
    }
    if (bs.runs)
        std::printf("== bound check over %d test runs of the multi-scale rule: violations = %d; largest (cost ratio / certified bound) = %.3f; certified bound: mean %.1f, max %.1f\n",
                    bs.runs, bs.violations, bs.maxUse, bs.sumBound / bs.runs, bs.maxBound);
    std::printf("elapsed %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    return 0;
}
