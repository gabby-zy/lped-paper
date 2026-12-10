// Experiments for the paper: learned preconditioned Exact Diffusion (L-PED) for distributed online optimization.
//
//   exp_dol train [quick] [which]   tune the hand-designed references and train the step rule with CMA-ES;
//                           which: 0 all, 1 certified (7 features), 2 free (7 features), 3 certified (6 features);
//                           writes results\lped_*.txt
//   exp_dol eval  [quick]   main comparison on fresh test instances (needs the files written by train)
//   exp_dol gen   [quick]   generalization scenarios
//   exp_dol trace           per-slot series of one test instance for the figures (results\fig_trace.csv)
//   exp_dol seeds [quick] [count]   repeats the training with other random seeds (weights in results\seeds)
//   exp_dol box   [quick]   box lower bound 0.05; rules trained on the families of two scenarios
//   exp_dol cond  [quick]   same instances with other coordinate scales (condition numbers)
//   exp_dol nq    [quick] [train]   non-quadratic (pseudo-Huber) costs
//   exp_dol factor [quick]  bursts on/off x level differences on/off, one rule trained per cell; all slots and slots >= 500
//   exp_dol factorseeds [extra]   the four factor cells trained with 1 + extra seeds (extra <= 2)
//   exp_dol oracle [sites.csv] [graphSeed] | oracle synth [count]   step tables chosen in hindsight (upper estimates of the gain of any adaptation)
//   (azure and oracle take a last argument spm: slots per minute of the site file; -M sums a one-minute file to slots of M minutes)
//   exp_dol late [B]        main test set without the first B slots (default 500)
//   exp_dol diag [cell] [count]   diagnostics of one factor cell: regret per time window, hindsight tables after the start-up
//   exp_dol gps [tracks.txt] [S] [quick]   real GPS tracks (file of tool_geolife) as the latent target, S metres per normalized unit
//
// Every number is deterministic given the seeds below.
#include "dol_exp.hpp"
#include <filesystem>
using namespace dol;

static const double THETA_MIN = 0.1;   // box for the normalized step
static const double ZETA = 0.5;        // safety factor of the certified release limit
static const uint64_t SEED_TRAIN = 100000, SEED_VAL = 200000, SEED_TEST = 300000, SEED_GEN = 400000;

static Family trainFamily() {
    Family f;
    f.n = 10; f.d = 10; f.m = 60; f.T = 1200;
    f.graph = 1; f.erp = 0.45;
    f.nodeSpread = 0.15; f.coordSpread = 1.0;
    f.noiseLo = 0.5; f.noiseHi = 2.0;
    f.quietLo = 0.004; f.quietHi = 0.03;
    f.burstLo = 0.15; f.burstHi = 0.5;
    f.burstStart = 1.0 / 250; f.burstStop = 1.0 / 25; f.burstFrac = 0.5;
    f.bias = 1.0;
    f.omega = 1.0; f.cleanComparator = true;
    return f;
}

// ---------------------------------------------------------------- tuned settings shared by the modes
struct Tuned {
    double dogd = 0, gt = 0, ed = 0, gtadam = 0, gtadamB1 = 0.9, gtadamB2 = 0.999;
    double tiedTheta = 0, constTheta = 0, hA = 0, hB = 0, oracleQuiet = 0, oracleBurst = 0;
    void save(const std::string& p) const { saveVec(p, {dogd, gt, ed, gtadam, gtadamB1, gtadamB2, tiedTheta, constTheta, hA, hB, oracleQuiet, oracleBurst}); }
    bool load(const std::string& p) {
        Vec v = loadVec(p);
        if (v.size() < 12) return false;
        dogd = v[0]; gt = v[1]; ed = v[2]; gtadam = v[3]; gtadamB1 = v[4]; gtadamB2 = v[5];
        tiedTheta = v[6]; constTheta = v[7]; hA = v[8]; hB = v[9]; oracleQuiet = v[10]; oracleBurst = v[11];
        return true;
    }
};

static Rule constRule(double theta, int mix = 1) {
    Rule r; r.kind = 0; r.theta0 = theta; r.thetaMin = 1e-4; r.mix = mix;
    return r;
}
static Rule heurRule(const Instance& in, const Tuned& tu, bool cert) {
    Rule r; r.kind = 1; r.hA = tu.hA; r.hB = tu.hB; r.thetaMin = THETA_MIN; r.theta0 = tu.constTheta;
    r.eta = cert ? certEta(in, THETA_MIN, ZETA) : -1;
    return r;
}
static Rule oracleRule(const Instance& in, const Tuned& tu, bool cert) {
    Rule r; r.kind = 3; r.theta0 = tu.oracleQuiet; r.thetaBurst = tu.oracleBurst; r.thetaMin = THETA_MIN;
    r.eta = cert ? certEta(in, THETA_MIN, ZETA) : -1;
    return r;
}
static Rule learnedRule(const Instance& in, const Vec& w, double theta0, bool cert, double etaMult = 1.0, double thetaMin = THETA_MIN) {
    Rule r; r.kind = 2; r.w = w; r.thetaMin = thetaMin; r.theta0 = theta0;
    r.nf = ((int)w.size() - 2 * Rule::NH - 1) / Rule::NH;
    r.eta = cert ? etaMult * certEta(in, thetaMin, ZETA) : -1;
    return r;
}

static Tuned tuneAll(const DataSet& tr) {
    Tuned tu;
    auto ratio = [&](const std::function<RunStats(const Instance&)>& fn) { return evalSet(tr, fn).ratio; };
    tu.dogd = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runDOGD(in, v / in.Lmax); }); }, 1e-3, 2.0, 25);
    tu.gt = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runGT(in, v / in.Lmax, false); }); }, 1e-3, 2.0, 25);
    tu.ed = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runED(in, v / in.Lmax); }); }, 1e-3, 2.0, 25);
    double best = 1e300;
    for (double b1 : {0.0, 0.5, 0.9})
        for (double b2 : {0.9, 0.99, 0.999}) {
            double bv;
            double a = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runGT(in, v, true, b1, b2); }); }, 1e-4, 1.0, 21, &bv);
            if (bv < best) { best = bv; tu.gtadam = a; tu.gtadamB1 = b1; tu.gtadamB2 = b2; }
        }
    tu.tiedTheta = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runPED(in, constRule(v, 0)); }); }, 0.02, 1.0, 25);
    tu.constTheta = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runPED(in, constRule(v)); }); }, 0.02, 1.0, 25);
    best = 1e300;
    for (double hA : {0.05, 0.1, 0.2, 0.4, 0.8})
        for (double hB : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6}) {
            Tuned c = tu; c.hA = hA; c.hB = hB;
            double v = ratio([&](const Instance& in) { return runPED(in, heurRule(in, c, true)); });
            if (v < best) { best = v; tu.hA = hA; tu.hB = hB; }
        }
    best = 1e300;
    for (double q : {0.1, 0.13, 0.17, 0.21, 0.27})
        for (double b : {0.27, 0.35, 0.45, 0.6, 0.8, 1.0}) {
            Tuned c = tu; c.oracleQuiet = q; c.oracleBurst = b;
            double v = ratio([&](const Instance& in) { return runPED(in, oracleRule(in, c, true)); });
            if (v < best) { best = v; tu.oracleQuiet = q; tu.oracleBurst = b; }
        }
    return tu;
}

// ---------------------------------------------------------------- training
static Vec trainRule(const DataSet& tr, const DataSet& va, double theta0, bool cert, int nf, int gens, int lambda, uint64_t seed, const char* tag, double thetaMin = THETA_MIN,
                     const Vec* start = nullptr) {
    int P = Rule::numParams(nf);
    Rng init(seed);
    Vec x0(P, 0.0);
    for (int k = 0; k < nf * Rule::NH; k++) x0[k] = 0.3 * init.normal();   // output weights start at 0: the rule starts as the constant step
    if (start) x0 = *start;                                               // fine-tuning of an existing rule
    CmaEs es(x0, start ? 0.1 : 0.3, lambda, seed + 1);
    int K = (int)tr.inst.size();
    auto popObj = [&](const std::vector<Vec>& xs, Vec& f) {
        int L = (int)xs.size();
        Vec acc((size_t)L * K);
#pragma omp parallel for schedule(dynamic)
        for (int job = 0; job < L * K; job++) {
            int c = job / K, k = job % K;
            RunStats s = runPED(tr.inst[k], learnedRule(tr.inst[k], xs[c], theta0, cert, 1.0, thetaMin));
            acc[job] = s.diverged ? 1e6 : s.regret / tr.ref[k];
        }
        for (int c = 0; c < L; c++) {
            double m = 0;
            for (int k = 0; k < K; k++) m += acc[(size_t)c * K + k];
            f[c] = m / K;
        }
    };
    auto valOf = [&](const Vec& w) { return evalSet(va, [&](const Instance& in) { return runPED(in, learnedRule(in, w, theta0, cert, 1.0, thetaMin)); }).ratio; };
    Vec bestW = x0;
    double bestVal = valOf(x0);
    std::printf("[%s] generation 0: validation ratio %.4f (%s)\n", tag, bestVal, start ? "starting rule" : "constant step");
    for (int g = 1; g <= gens; g++) {
        es.step(popObj);
        if (g % 20 == 0 || g == gens) {
            double vm = valOf(es.mean), vb = valOf(es.bestX);
            if (vm < bestVal) { bestVal = vm; bestW = es.mean; }
            if (vb < bestVal) { bestVal = vb; bestW = es.bestX; }
            std::printf("[%s] generation %d: train best %.4f, validation mean-point %.4f best-point %.4f, sigma %.3f\n", tag, g, es.bestF, vm, vb, es.sigma);
            std::fflush(stdout);
        }
    }
    std::printf("[%s] selected validation ratio %.4f\n", tag, bestVal);
    return bestW;
}

static int modeTrain(bool quick, int which) {
    Family fam = trainFamily();
    int K = quick ? 16 : 40, KV = quick ? 8 : 24, gens = quick ? 40 : 400, lambda = quick ? 16 : 24;
    DataSet tr = makeSet(fam, SEED_TRAIN, K), va = makeSet(fam, SEED_VAL, KV);
    double mu = 0, sg = 0, et = 0;
    for (auto& in : tr.inst) { mu += in.muRel / K; sg += in.sigmaL / K; et += certEta(in, THETA_MIN, ZETA) / K; }
    std::printf("training set: %d instances, T %d, n %d, d %d; mean muRel %.4f sigmaL %.4f certified eta %.4f\n", K, fam.T, fam.n, fam.d, mu, sg, et);
    Tuned tu = tuneAll(tr);
    tu.save("results\\lped_tuned.txt");
    std::printf("tuned on the training set: DOGD %.4g/L, GT %.4g/L, ED %.4g/L, GTAdam alpha %.4g beta1 %.1f beta2 %.3f\n", tu.dogd, tu.gt, tu.ed, tu.gtadam, tu.gtadamB1, tu.gtadamB2);
    std::printf("  PED tied constant %.3f, PED constant %.3f, hand-designed (hA %.2f, hB %.2f), oracle (quiet %.2f, burst %.2f)\n",
                tu.tiedTheta, tu.constTheta, tu.hA, tu.hB, tu.oracleQuiet, tu.oracleBurst);
    if (which == 0 || which == 1) saveVec("results\\lped_cert.txt", trainRule(tr, va, tu.constTheta, true, 7, gens, lambda, 7001, "certified, 7 features"));
    if (which == 0 || which == 2) saveVec("results\\lped_free.txt", trainRule(tr, va, tu.constTheta, false, 7, gens, lambda, 7002, "free, 7 features"));
    if (which == 0 || which == 3) saveVec("results\\lped_cert6.txt", trainRule(tr, va, tu.constTheta, true, 6, gens, lambda, 7001, "certified, 6 features"));
    return 0;
}

// ---------------------------------------------------------------- evaluation helpers
typedef std::vector<RunStats> Runs;

static Runs runAll(const DataSet& ds, const std::function<RunStats(const Instance&)>& fn) {
    int K = (int)ds.inst.size();
    Runs rs(K);
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < K; k++) rs[k] = fn(ds.inst[k]);
    return rs;
}
// hindsight tuning: the best step of every instance separately (the most favourable setting for a baseline)
static Runs runBestPerInstance(const DataSet& ds, const std::function<RunStats(const Instance&, double)>& fn, double lo, double hi, int grid) {
    int K = (int)ds.inst.size();
    Runs rs(K);
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < K; k++) {
        const Instance& in = ds.inst[k];
        double b = tuneLog([&](double v) { RunStats s = fn(in, v); return s.diverged ? 1e300 : s.regret; }, lo, hi, grid);
        rs[k] = fn(in, b);
    }
    return rs;
}

struct Row {
    std::string name;
    Runs runs;
};
struct Paired {
    double mean = 0, se = 0, track = 0, theta = 0;
    int wins = 0, diverged = 0;
};
// per-instance regret ratio to the base method: mean, standard error, number of instances with ratio < 1
static Paired paired(const Runs& a, const Runs& base) {
    Paired p;
    int K = (int)a.size(), cnt = 0;
    double sum = 0, sq = 0;
    for (int k = 0; k < K; k++) {
        if (a[k].diverged) { p.diverged++; continue; }
        double r = a[k].regret / base[k].regret;
        sum += r; sq += r * r; cnt++;
        if (r < 1) p.wins++;
        p.track += a[k].track / base[k].track;
        p.theta += a[k].thetaMean;
    }
    if (cnt > 0) {
        p.mean = sum / cnt; p.track /= cnt; p.theta /= cnt;
        p.se = cnt > 1 ? std::sqrt(std::max(0.0, sq / cnt - p.mean * p.mean) / (cnt - 1)) : 0;
    }
    return p;
}
static void printRows(const std::vector<Row>& rows, int base) {
    int K = (int)rows[base].runs.size();
    std::printf("  %-34s %9s %8s %9s %10s %8s\n", "method", "regret", "se", "wins", "track err", "theta");
    for (auto& r : rows) {
        Paired p = paired(r.runs, rows[base].runs);
        std::printf("  %-34s %9.4f %8.4f %5d/%-3d %10.4f %8.3f%s\n", r.name.c_str(), p.mean, p.se, p.wins, K, p.track, p.theta,
                    p.diverged ? ("   diverged " + std::to_string(p.diverged) + " (excluded)").c_str() : "");
    }
}

static bool loadAll(Tuned& tu, Vec& wc, Vec& wf) {
    wc = loadVec("results\\lped_cert.txt"); wf = loadVec("results\\lped_free.txt");
    if (!tu.load("results\\lped_tuned.txt") || (int)wc.size() != Rule::numParams(7) || (int)wf.size() != Rule::numParams(7)) {
        std::printf("run 'exp_dol train' first (results\\lped_*.txt missing)\n");
        return false;
    }
    return true;
}

static int modeEval(bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    Family fam = trainFamily();
    fam.T = quick ? 1200 : 3000;
    int K = quick ? 40 : 200;
    DataSet te = makeSet(fam, SEED_TEST, K);
    double cond = 0, mu = 0, sg = 0, et = 0, rho = 0;
    for (auto& in : te.inst) {
        cond += std::log10(in.condRaw) / K; mu += in.muRel / K; sg += in.sigmaL / K;
        double e = certEta(in, THETA_MIN, ZETA);
        et += e / K; rho += certRho2(in, THETA_MIN, 1.0, e) / K;
    }
    std::printf("test set: %d instances, T %d; mean log10(cond) %.2f, muRel %.3f, sigmaL %.3f, certified eta %.4f, certified rhoBar^2 %.4f\n", K, fam.T, cond, mu, sg, et, rho);

    std::vector<Row> rows;
    rows.push_back({"DOGD (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runDOGD(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
    rows.push_back({"GT (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runGT(in, v / in.Lmax, false); }, 1e-3, 2.0, 25)});
    rows.push_back({"ED (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runED(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
    rows.push_back({"GTAdam (best step per instance)", runBestPerInstance(te, [&](const Instance& in, double v) { return runGT(in, v, true, tu.gtadamB1, tu.gtadamB2); }, 1e-4, 1.0, 25)});
    rows.push_back({"PED-tied (constant from training)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.tiedTheta, 0)); })});
    int base = (int)rows.size();
    rows.push_back({"PED-C (constant from training)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); })});
    rows.push_back({"PED-C (best constant per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25)});
    rows.push_back({"PED-H (hand-designed, certified)", runAll(te, [&](const Instance& in) { return runPED(in, heurRule(in, tu, true)); })});
    Vec w6 = loadVec("results\\lped_cert6.txt");
    if ((int)w6.size() == Rule::numParams(6))
        rows.push_back({"L-PED without neighbour feature", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, w6, tu.constTheta, true)); })});
    rows.push_back({"L-PED (certified)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); })});
    rows.push_back({"L-PED-free (no release limit)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false)); })});
    rows.push_back({"Oracle two-level (certified)", runAll(te, [&](const Instance& in) { return runPED(in, oracleRule(in, tu, true)); })});
    rows.push_back({"Oracle two-level (no limit)", runAll(te, [&](const Instance& in) { return runPED(in, oracleRule(in, tu, false)); })});
    std::printf("\nTable 1: dynamic regret per instance relative to PED-C (mean of the per-instance ratios); track err = same for the tracking error\n");
    printRows(rows, base);
    double absReg = 0, absTrk = 0;
    for (auto& r : rows[base].runs) { absReg += r.regret / K; absTrk += r.track / K; }
    std::printf("  PED-C absolute values: mean regret per slot %.4g, mean squared tracking error (normalized units) %.4g\n", absReg, absTrk);
    {
        // L-PED against the other methods, paired per instance
        const Runs* lped = nullptr;
        for (auto& r : rows) if (r.name == "L-PED (certified)") lped = &r.runs;
        std::printf("  L-PED relative to other methods (mean per-instance regret ratio, standard error, instances with ratio < 1):\n");
        for (auto& r : rows) {
            if (&r.runs == lped || r.name.find("DOGD") == 0 || r.name.find("GT (") == 0 || r.name.find("ED (") == 0) continue;
            Paired p = paired(*lped, r.runs);
            std::printf("    vs %-34s %.4f +- %.4f, %d/%d\n", r.name.c_str(), p.mean, p.se, p.wins, K);
        }
    }
    {
        // sorted per-instance ratios to PED-C for the distribution figure
        const char* pick[4] = {"PED-C (best constant per instance)", "PED-H (hand-designed, certified)", "L-PED (certified)", "L-PED-free (no release limit)"};
        std::vector<Vec> cols;
        for (const char* nm : pick)
            for (auto& r : rows)
                if (r.name == nm) {
                    Vec v(K);
                    for (int k = 0; k < K; k++) v[k] = r.runs[k].regret / rows[base].runs[k].regret;
                    std::sort(v.begin(), v.end());
                    cols.push_back(v);
                }
        FILE* o = std::fopen("results\\fig_cdf.csv", "w");
        if (o && cols.size() == 4) {
            std::fprintf(o, "frac,bestc,pedh,lped,lfree\n");
            for (int k = 0; k < K; k++) std::fprintf(o, "%.4f,%.4f,%.4f,%.4f,%.4f\n", (k + 1.0) / K, cols[0][k], cols[1][k], cols[2][k], cols[3][k]);
            std::fclose(o);
            std::printf("  per-instance ratio range: PED-H %.3f..%.3f, L-PED %.3f..%.3f, L-PED-free %.3f..%.3f (results\\fig_cdf.csv)\n",
                        cols[1].front(), cols[1].back(), cols[2].front(), cols[2].back(), cols[3].front(), cols[3].back());
        }
    }

    std::printf("\nscalar-step baselines with ONE step for all instances, tuned on the training set (T = 1200):\n");
    std::vector<Row> common;
    common.push_back({"DOGD", runAll(te, [&](const Instance& in) { return runDOGD(in, tu.dogd / in.Lmax); })});
    common.push_back({"GT", runAll(te, [&](const Instance& in) { return runGT(in, tu.gt / in.Lmax, false); })});
    common.push_back({"ED", runAll(te, [&](const Instance& in) { return runED(in, tu.ed / in.Lmax); })});
    common.push_back({"GTAdam", runAll(te, [&](const Instance& in) { return runGT(in, tu.gtadam, true, tu.gtadamB1, tu.gtadamB2); })});
    for (auto& r : common) {
        int blow = 0;
        double sum = 0; int cnt = 0;
        for (int k = 0; k < K; k++) {
            double ratio = r.runs[k].regret / rows[base].runs[k].regret;
            if (r.runs[k].diverged || !(ratio < 1e6)) blow++; else { sum += ratio; cnt++; }
        }
        std::printf("  %-8s unstable (ratio > 1e6 or overflow) on %d/%d instances; mean ratio on the others %.3f\n", r.name.c_str(), blow, K, cnt ? sum / cnt : 0.0);
    }

    // sensitivity to the release limit: the certified rule run with other limits (not retrained)
    std::printf("\nrelease limit sensitivity (rule trained with the certified limit; mean per-instance ratio to PED-C)\n");
    for (double mult : {0.25, 0.5, 1.0, 2.0, 4.0, 16.0}) {
        Runs r = runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true, mult)); });
        Paired p = paired(r, rows[base].runs);
        std::printf("  eta = %5.2f x certified: %.4f +- %.4f (mean theta %.3f)\n", mult, p.mean, p.se, p.theta);
    }
    return 0;
}

// ---------------------------------------------------------------- generalization scenarios
static int modeGen(bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    struct Scen { const char* name; Family fam; int K; };
    std::vector<Scen> sc;
    Family b = trainFamily();
    b.T = quick ? 1200 : 3000;
    int K = quick ? 16 : 60;
    { Scen s{"in-distribution", b, K}; sc.push_back(s); }
    { Scen s{"horizon x50 (T=60000)", b, quick ? 2 : 12}; s.fam.T = quick ? 6000 : 60000; sc.push_back(s); }
    { Scen s{"n=50 random graph", b, K / 2}; s.fam.n = 50; s.fam.erp = 0.1; sc.push_back(s); }
    { Scen s{"n=20 ring", b, K}; s.fam.n = 20; s.fam.graph = 0; sc.push_back(s); }
    { Scen s{"n=36 grid", b, K / 2}; s.fam.n = 36; s.fam.graph = 3; sc.push_back(s); }
    { Scen s{"d=40", b, K / 2}; s.fam.d = 40; s.fam.m = 240; sc.push_back(s); }
    { Scen s{"drift: sinusoids + jumps", b, K}; s.fam.drift = 1; sc.push_back(s); }
    { Scen s{"drift: ramps", b, K}; s.fam.drift = 2; sc.push_back(s); }
    { Scen s{"noise x3", b, K}; s.fam.noiseLo *= 3; s.fam.noiseHi *= 3; sc.push_back(s); }
    { Scen s{"noise /3", b, K}; s.fam.noiseLo /= 3; s.fam.noiseHi /= 3; sc.push_back(s); }
    { Scen s{"bursts 3x more frequent", b, K}; s.fam.burstStart *= 3; sc.push_back(s); }
    { Scen s{"no bursts", b, K}; s.fam.burstStart = 0; sc.push_back(s); }
    { Scen s{"node heterogeneity x2.7", b, K}; s.fam.nodeSpread = 0.4; sc.push_back(s); }
    { Scen s{"partition noise, realized costs", b, K}; s.fam.omega = 0; s.fam.cleanComparator = false; sc.push_back(s); }

    std::printf("Table 2: mean normalized regret of each method divided by that of PED-C* (the constant step re-tuned on the scenario, i.e. the best constant\n");
    std::printf("         for this measure); normalization per instance = regret of theta = 1. PED-C, PED-H and the rules use the settings found on the training\n");
    std::printf("         family; GTAdam* is re-tuned on each scenario. wins = instances on which L-PED has lower regret than PED-C*.\n");
    std::printf("  %-32s %5s | %7s %7s | %7s %7s | %7s %7s %7s | %s\n", "scenario", "inst", "theta*", "PED-C", "GTAdam", "GTAdam*", "PED-H", "L-PED", "L-free", "wins");
    int idx = 0;
    for (auto& s : sc) {
        DataSet ds = makeSet(s.fam, SEED_GEN + 1000 * (uint64_t)idx++, s.K);
        int diverged = 0;
        auto meanOf = [&](const Runs& r) {
            double m = 0;
            for (int k = 0; k < s.K; k++) { if (r[k].diverged) diverged++; m += (r[k].diverged ? 1e6 : r[k].regret / ds.ref[k]) / s.K; }
            return m;
        };
        auto meanRegret = [&](const std::function<RunStats(const Instance&)>& fn) { return meanOf(runAll(ds, fn)); };
        double thStar = tuneLog([&](double v) { return meanRegret([&](const Instance& in) { return runPED(in, constRule(v)); }); }, 0.02, 1.0, 25);
        double aStar = tuneLog([&](double v) { return meanRegret([&](const Instance& in) { return runGT(in, v, true, tu.gtadamB1, tu.gtadamB2); }); }, 1e-4, 1.0, 21);
        diverged = 0;
        Runs cStar = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thStar)); });
        Runs lcRuns = runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); });
        double base = meanOf(cStar);
        double cTr = meanRegret([&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); }) / base;
        double ga = meanRegret([&](const Instance& in) { return runGT(in, tu.gtadam, true, tu.gtadamB1, tu.gtadamB2); }) / base;
        double gaStar = meanRegret([&](const Instance& in) { return runGT(in, aStar, true, tu.gtadamB1, tu.gtadamB2); }) / base;
        double he = meanRegret([&](const Instance& in) { return runPED(in, heurRule(in, tu, true)); }) / base;
        double lc = meanOf(lcRuns) / base;
        double lf = meanRegret([&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false)); }) / base;
        int wins = 0;
        for (int k = 0; k < s.K; k++) if (lcRuns[k].regret < cStar[k].regret) wins++;
        std::printf("  %-32s %5d | %7.3f %7.3f | %7.3f %7.3f | %7.3f %7.3f %7.3f | %d/%d%s\n", s.name, s.K, thStar, cTr, ga, gaStar, he, lc, lf, wins, s.K,
                    diverged ? "  (diverged runs!)" : "");
        std::fflush(stdout);
    }
    return 0;
}

// ---------------------------------------------------------------- per-slot series for the figures
static int modeTrace() {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    Family fam = trainFamily();
    fam.T = 3000;
    // pick the test instance and the (node, coordinate) with the longest single burst
    int bestInst = 0, bestCoord = 0, bestStart = 0, bestLen = 0;
    for (int k = 0; k < 20; k++) {
        Instance in = makeInstance(fam, SEED_TEST + (uint64_t)k);
        for (int l = 0; l < in.d; l++) {
            int run = 0;
            for (int t = 300; t < in.T - 500; t++) {
                run = in.burst[(size_t)t * in.d + l] > 0 ? run + 1 : 0;
                if (run > bestLen) { bestLen = run; bestInst = k; bestCoord = l; bestStart = t - run + 1; }
            }
        }
    }
    Instance in = makeInstance(fam, SEED_TEST + (uint64_t)bestInst);
    Trace a, b, c;
    a.node = b.node = c.node = 0;
    a.coord = b.coord = c.coord = bestCoord;
    RunStats sa = runPED(in, constRule(tu.constTheta), 0, &a);
    RunStats sb = runPED(in, learnedRule(in, wc, tu.constTheta, true), 0, &b);
    RunStats sc = runPED(in, learnedRule(in, wf, tu.constTheta, false), 0, &c);
    std::printf("trace: test instance %d, coordinate %d, burst at slots %d..%d; certified eta %.4f\n", bestInst, bestCoord, bestStart, bestStart + bestLen - 1, certEta(in, THETA_MIN, ZETA));
    std::printf("  regret: PED-C %.5g, L-PED %.5g, L-PED-free %.5g\n", sa.regret, sb.regret, sc.regret);
    FILE* o = std::fopen("results\\fig_trace.csv", "w");
    if (!o) return 1;
    std::fprintf(o, "t,burst,regC,regL,regF,thetaL,thetaF\n");
    int t0 = std::max(0, bestStart - 150), t1 = std::min(in.T, bestStart + bestLen + 350);
    const int HALF = 10;   // centred moving average over 21 slots
    auto smooth = [&](const Vec& v, int t) {
        double s = 0; int c = 0;
        for (int k = std::max(0, t - HALF); k <= std::min(in.T - 1, t + HALF); k++) { s += v[k]; c++; }
        return s / c;
    };
    for (int t = t0; t < t1; t++)
        std::fprintf(o, "%d,%d,%.6g,%.6g,%.6g,%.5f,%.5f\n", t - bestStart, in.burst[(size_t)t * in.d + bestCoord] > 0 ? 1 : 0,
                     smooth(a.regret, t), smooth(b.regret, t), smooth(c.regret, t), b.theta[t], c.theta[t]);
    std::fclose(o);
    std::printf("  wrote results\\fig_trace.csv (slots %d..%d relative to the burst start; regrets are 21-slot moving averages)\n", t0 - bestStart, t1 - 1 - bestStart);
    return 0;
}

// ---------------------------------------------------------------- Azure LLM trace: distributed load estimation over 10 sites
// agg > 1: sums agg consecutive slots of the file into one slot (one-minute file -> slots of agg minutes)
static bool loadAzure(const char* path, Instance& in, Vec& scaleOut, int tuneSlots, uint64_t graphSeed = 4242, int agg = 1) {
    std::ifstream f(path);
    if (!f) return false;
    std::string line;
    std::getline(f, line);
    std::vector<double> share;
    {
        std::istringstream ss(line.substr(line.find(':') + 1));
        double v;
        while (ss >> v) share.push_back(v);
    }
    std::getline(f, line);
    int n = (int)share.size(), d = 6;
    std::vector<double> raw;
    while (std::getline(f, line)) {
        size_t p = 0;
        int col = 0;
        while (p < line.size()) {
            size_t e = line.find(',', p);
            if (e == std::string::npos) e = line.size();
            if (col >= 2) raw.push_back(std::atof(line.c_str() + p));
            col++; p = e + 1;
        }
    }
    int T = (int)(raw.size() / ((size_t)n * d));
    if (agg > 1) {
        int Ta = T / agg;
        std::vector<double> sum((size_t)Ta * n * d, 0.0);
        for (int t = 0; t < Ta * agg; t++) for (int k = 0; k < n * d; k++) sum[(size_t)(t / agg) * n * d + k] += raw[(size_t)t * n * d + k];
        raw.swap(sum);
        T = Ta;
    }
    in.n = n; in.d = d; in.T = T;
    Rng rng(graphSeed);
    in.g = erGraph(n, 0.35, rng);
    // normalization: mean network total of each coordinate over the tuning window
    scaleOut.assign(d, 0.0);
    for (int t = 0; t < tuneSlots; t++) for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) scaleOut[l] += raw[((size_t)t * n + i) * d + l] / tuneSlots;
    in.H.assign((size_t)n * d * d, 0.0);
    for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) in.H[((size_t)i * d + l) * d + l] = share[i];
    in.q.resize(raw.size());
    for (int t = 0; t < T; t++) for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) in.q[((size_t)t * n + i) * d + l] = raw[((size_t)t * n + i) * d + l] / scaleOut[l];
    in.scale.assign(d, 1.0);
    buildMajorizer(in);
    buildEdgeWeights(in);
    computeConstants(in);
    computeMinimizers(in, in.q);
    return true;
}

// tag: suffix of the output files; graphSeed: seed of the communication graph (repetitions with other routings and graphs);
// spm: slots per minute of the site file (1 = one-minute slots)
static int modeAzure(const char* path, const std::string& tag = "", uint64_t graphSeed = 4242, int spm = 1) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    // spm < 0: the one-minute file is aggregated to slots of -spm minutes
    const int agg = spm < 0 ? -spm : 1;
    auto slotsOf = [&](int minutes) { return spm < 0 ? minutes / agg : minutes * spm; };
    const int TUNE = slotsOf(2880), BURN = slotsOf(120);
    Instance full; Vec scale;
    if (!loadAzure(path, full, scale, TUNE, graphSeed, agg)) { std::printf("cannot read %s (run tool_azure_sites first)\n", path); return 1; }
    Instance tune = full;
    tune.T = TUNE;
    std::printf("Azure LLM trace: %d sites, %d coordinates, %d slots (%s %d); tuning window 0..%d, test window %d..%d\n", full.n, full.d, full.T,
                spm < 0 ? "minutes per slot" : "slots per minute", spm < 0 ? agg : spm, TUNE - 1, TUNE, full.T - 1);
    std::printf("  graph edges %d, muRel %.3f, sigmaL %.4f, certified eta %.4f, certified rhoBar^2 %.4f\n", full.g.edges(), full.muRel, full.sigmaL,
                certEta(full, THETA_MIN, ZETA), certRho2(full, THETA_MIN, 1.0, certEta(full, THETA_MIN, ZETA)));
    auto onTune = [&](const std::function<RunStats(const Instance&)>& fn) { RunStats s = fn(tune); return s.diverged ? 1e300 : s.regret; };
    // every hand-designed method is tuned on the first two days of the trace itself
    Tuned az = tu;
    az.dogd = tuneLog([&](double v) { return onTune([&](const Instance& in) { return runDOGD(in, v / in.Lmax, BURN); }); }, 1e-3, 2.0, 25);
    az.gt = tuneLog([&](double v) { return onTune([&](const Instance& in) { return runGT(in, v / in.Lmax, false, 0.9, 0.999, BURN); }); }, 1e-3, 2.0, 25);
    az.ed = tuneLog([&](double v) { return onTune([&](const Instance& in) { return runED(in, v / in.Lmax, BURN); }); }, 1e-3, 2.0, 25);
    double best = 1e300;
    for (double b1 : {0.0, 0.5, 0.9})
        for (double b2 : {0.9, 0.99, 0.999}) {
            double bv;
            double a = tuneLog([&](double v) { return onTune([&](const Instance& in) { return runGT(in, v, true, b1, b2, BURN); }); }, 1e-4, 1.0, 21, &bv);
            if (bv < best) { best = bv; az.gtadam = a; az.gtadamB1 = b1; az.gtadamB2 = b2; }
        }
    az.constTheta = tuneLog([&](double v) { return onTune([&](const Instance& in) { return runPED(in, constRule(v), BURN); }); }, 0.02, 1.0, 25);
    best = 1e300;
    for (double hA : {0.05, 0.1, 0.2, 0.4, 0.8})
        for (double hB : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6}) {
            Tuned c = az; c.hA = hA; c.hB = hB;
            double v = onTune([&](const Instance& in) { return runPED(in, heurRule(in, c, true), BURN); });
            if (v < best) { best = v; az.hA = hA; az.hB = hB; }
        }
    std::printf("  tuned on the trace: DOGD %.3g/L, GT %.3g/L, ED %.3g/L, GTAdam %.3g (b1 %.1f, b2 %.3f), PED-C theta %.3f, PED-H (%.2f, %.2f)\n",
                az.dogd, az.gt, az.ed, az.gtadam, az.gtadamB1, az.gtadamB2, az.constTheta, az.hA, az.hB);
    struct AzRow { const char* name; RunStats s; };
    std::vector<AzRow> rows;
    Trace trC, trL;
    trC.node = trL.node = 0; trC.coord = trL.coord = 0;
    rows.push_back({"DOGD", runDOGD(full, az.dogd / full.Lmax, TUNE)});
    rows.push_back({"GT", runGT(full, az.gt / full.Lmax, false, 0.9, 0.999, TUNE)});
    rows.push_back({"ED", runED(full, az.ed / full.Lmax, TUNE)});
    rows.push_back({"GTAdam", runGT(full, az.gtadam, true, az.gtadamB1, az.gtadamB2, TUNE)});
    rows.push_back({"PED-C (tuned on trace)", runPED(full, constRule(az.constTheta), TUNE, &trC)});
    rows.push_back({"PED-C (synthetic theta)", runPED(full, constRule(tu.constTheta), TUNE)});
    rows.push_back({"PED-H (tuned on trace)", runPED(full, heurRule(full, az, true), TUNE)});
    rows.push_back({"L-PED (zero-shot)", runPED(full, learnedRule(full, wc, tu.constTheta, true), TUNE, &trL)});
    rows.push_back({"L-PED-free (zero-shot)", runPED(full, learnedRule(full, wf, tu.constTheta, false), TUNE)});
    {
        // fine-tuning of the certified rule on the tuning window: the first two thirds for the objective, the rest for model selection
        const int FT = slotsOf(1920);
        Instance ftTrain = full;
        ftTrain.T = FT;
        auto valOf = [&](const Vec& w) { RunStats s = runPED(tune, learnedRule(tune, w, tu.constTheta, true), FT); return s.diverged ? 1e300 : s.regret; };
        CmaEs es(wc, 0.1, 24, 9001);
        Vec bestW = wc;
        double bestVal = valOf(wc), startVal = bestVal;
        for (int g = 1; g <= 150; g++) {
            es.step([&](const std::vector<Vec>& xs, Vec& f) {
                int L = (int)xs.size();
#pragma omp parallel for schedule(dynamic)
                for (int c = 0; c < L; c++) {
                    RunStats s = runPED(ftTrain, learnedRule(ftTrain, xs[c], tu.constTheta, true), BURN);
                    f[c] = s.diverged ? 1e300 : s.regret;
                }
            });
            if (g % 10 == 0) {
                double vm = valOf(es.mean);
                if (vm < bestVal) { bestVal = vm; bestW = es.mean; }
            }
        }
        std::printf("  fine-tuning on the trace (150 generations): validation regret %.5g -> %.5g\n", startVal, bestVal);
        saveVec("results\\lped_cert_azure" + tag + ".txt", bestW);
        rows.push_back({"L-PED (fine-tuned on trace)", runPED(full, learnedRule(full, bestW, tu.constTheta, true), TUNE)});
    }
    double base = rows[4].s.regret;
    std::printf("\nTable 3: Azure trace, test window (3 days); regret per slot in normalized units, ratio to PED-C tuned on the trace\n");
    for (auto& r : rows) std::printf("  %-26s regret %.5g   ratio %.3f   mean theta %.3f\n", r.name, r.s.regret, r.s.regret / base, r.s.thetaMean);

    // centralized references (they see the exact network total of every past slot, no communication limits)
    {
        int d = full.d;
        auto ewma = [&](double alpha, int from, int to) {
            Vec s(full.xs(0), full.xs(0) + d), e(d);
            double acc = 0;
            for (int t = 1; t < to; t++) {
                for (int l = 0; l < d; l++) s[l] += alpha * (full.xs(t - 1)[l] - s[l]);   // uses totals up to slot t-1
                if (t >= from) {
                    for (int l = 0; l < d; l++) e[l] = s[l] - full.xs(t)[l];
                    acc += 0.5 * quadForm(full.Hbar.data(), e.data(), d);
                }
            }
            return acc / (to - from);
        };
        double aBest = tuneLog([&](double a) { return ewma(a, BURN, TUNE); }, 0.01, 1.0, 25);
        std::printf("  %-26s regret %.5g   ratio %.3f\n", "central: last total", ewma(1.0, TUNE, full.T), ewma(1.0, TUNE, full.T) / base);
        std::printf("  %-26s regret %.5g   ratio %.3f   (alpha %.3f tuned on the tuning window)\n", "central: EWMA of totals", ewma(aBest, TUNE, full.T), ewma(aBest, TUNE, full.T) / base, aBest);
        // size of the minute-to-minute change of the total relative to its level, per coordinate
        std::printf("  relative std of the one-minute change of the network total, per coordinate:");
        for (int l = 0; l < d; l++) {
            double m = 0, v = 0;
            for (int t = TUNE; t < full.T; t++) { m += full.xs(t)[l]; double dlt = full.xs(t)[l] - full.xs(t - 1)[l]; v += dlt * dlt; }
            m /= (full.T - TUNE); v /= (full.T - TUNE);
            std::printf(" %.3f", std::sqrt(v) / m);
        }
        std::printf("\n");
    }
    FILE* o = std::fopen(("results\\fig_azure" + tag + ".csv").c_str(), "w");
    if (!o) return 1;
    std::fprintf(o, "t,total0,regC,regL,thetaL\n");
    for (int t = TUNE; t < full.T; t++) std::fprintf(o, "%d,%.6g,%.6g,%.6g,%.5f\n", t - TUNE, full.xs(t)[0], trC.regret[t], trL.regret[t], trL.theta[t]);
    std::fclose(o);
    std::printf("  wrote results\\fig_azure%s.csv\n", tag.c_str());
    return 0;
}

// ---------------------------------------------------------------- additional experiments
static Vec trainOrLoad(const std::string& file, const DataSet& tr, const DataSet& va, double theta0, bool cert, int nf, int gens, int lambda, uint64_t seed,
                       const std::string& tag, double thetaMin, bool* trained = nullptr, const Vec* start = nullptr) {
    Vec w = loadVec(file);
    bool have = (int)w.size() == Rule::numParams(nf);
    if (trained) *trained = !have;
    if (have) return w;
    w = trainRule(tr, va, theta0, cert, nf, gens, lambda, seed, tag.c_str(), thetaMin, start);
    saveVec(file, w);
    return w;
}

// Training repeated with other seeds of the initial weights and of the evolution strategy (same training instances).
static int modeSeeds(bool quick, int count) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    std::filesystem::create_directories("results\\seeds");
    Family fam = trainFamily();
    int K = quick ? 16 : 40, KV = quick ? 8 : 24, gens = quick ? 40 : 400, lambda = quick ? 16 : 24;
    DataSet tr = makeSet(fam, SEED_TRAIN, K), va = makeSet(fam, SEED_VAL, KV);
    Family ft = fam;
    ft.T = quick ? 1200 : 3000;
    int KT = quick ? 40 : 200;
    DataSet te = makeSet(ft, SEED_TEST, KT);
    Runs base = runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); });
    struct Job { int group; uint64_t seed; std::string file; };
    const char* gname[3] = {"L-PED", "L-PED-free", "L-PED-6feat"};
    const char* gfile[3] = {"cert", "free", "cert6"};
    std::vector<Job> jobs;
    jobs.push_back({0, 7001, "results\\lped_cert.txt"});   // the three runs of 'train'
    jobs.push_back({1, 7002, "results\\lped_free.txt"});
    jobs.push_back({2, 7001, "results\\lped_cert6.txt"});
    const int extra[8][2] = {{0, 7101}, {1, 7102}, {2, 7103}, {0, 7201}, {1, 7202}, {2, 7203}, {0, 7301}, {0, 7401}};
    for (int e = 0; e < std::min(count, 8); e++)
        jobs.push_back({extra[e][0], (uint64_t)extra[e][1], std::string("results\\seeds\\") + (quick ? "q_" : "") + gfile[extra[e][0]] + "_" + std::to_string(extra[e][1]) + ".txt"});
    std::vector<Vec> ratios(3);
    std::vector<std::vector<Runs>> runsOf(3);
    for (auto& j : jobs) {
        bool cert = j.group != 1, trained = false;
        int nf = j.group == 2 ? 6 : 7;
        Vec w = trainOrLoad(j.file, tr, va, tu.constTheta, cert, nf, gens, lambda, j.seed, std::string(gname[j.group]) + ", seed " + std::to_string(j.seed), THETA_MIN, &trained);
        Runs r = runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, w, tu.constTheta, cert)); });
        Paired p = paired(r, base);
        std::printf("seeds: %-12s seed %llu (%s): test ratio to PED-C %.5f +- %.5f, wins %d/%d\n", gname[j.group], (unsigned long long)j.seed,
                    trained ? "trained now" : "loaded", p.mean, p.se, p.wins, KT);
        std::fflush(stdout);
        ratios[j.group].push_back(p.mean);
        runsOf[j.group].push_back(r);
    }
    std::printf("\ntest ratio to PED-C over the training runs (%d test instances, T %d)\n", KT, ft.T);
    for (int g = 0; g < 3; g++) {
        int n = (int)ratios[g].size();
        double m = 0, s = 0, lo = 1e300, hi = -1e300;
        for (double x : ratios[g]) { m += x / n; lo = std::min(lo, x); hi = std::max(hi, x); }
        for (double x : ratios[g]) s += (x - m) * (x - m);
        std::printf("  %-12s %d runs: mean %.5f, standard deviation %.5f, range %.5f..%.5f\n", gname[g], n, m, n > 1 ? std::sqrt(s / (n - 1)) : 0.0, lo, hi);
    }
    // paired per-instance ratios between the groups, averaged over all pairs of training runs
    for (int g = 1; g < 3; g++) {
        double m = 0; int c = 0;
        double lo = 1e300, hi = -1e300;
        for (auto& a : runsOf[0]) for (auto& b : runsOf[g]) { double v = paired(a, b).mean; m += v; c++; lo = std::min(lo, v); hi = std::max(hi, v); }
        std::printf("  L-PED relative to %-12s: mean per-instance ratio %.5f over %d pairs of runs (range %.5f..%.5f)\n", gname[g], m / c, c, lo, hi);
    }
    return 0;
}

// Box lower bound 0.05 instead of 0.1: rule trained on the main family and rules trained on the families of two scenarios.
static int modeBox(bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    std::filesystem::create_directories("results\\seeds");
    const double TM = 0.05;
    const std::string pre = quick ? "results\\seeds\\q_" : "results\\seeds\\";
    int K = quick ? 16 : 40, KV = quick ? 8 : 24, gens = quick ? 40 : 400, lambda = quick ? 16 : 24;
    Family fam = trainFamily();
    struct Sc { const char* name; Family f; int genIdx; const char* file; uint64_t off; };
    std::vector<Sc> sc;
    { Sc s{"in-distribution", fam, 0, "tm05_main.txt", 0}; sc.push_back(s); }
    { Sc s{"noise x3", fam, 8, "tm05_noise3.txt", 60000}; s.f.noiseLo *= 3; s.f.noiseHi *= 3; sc.push_back(s); }
    { Sc s{"no bursts", fam, 11, "tm05_nobursts.txt", 50000}; s.f.burstStart = 0; sc.push_back(s); }
    std::printf("mean normalized regret divided by that of PED-C* (constant re-tuned on the scenario); scenario sets as in 'gen'\n");
    Vec wMain;
    for (auto& s : sc) {
        DataSet tr = makeSet(s.f, SEED_TRAIN + s.off, K), va = makeSet(s.f, SEED_VAL + s.off, KV);
        double th0 = tu.constTheta;
        if (s.off) th0 = std::max(TM, tuneLog([&](double v) { return evalSet(tr, [&](const Instance& in) { return runPED(in, constRule(v)); }).ratio; }, 0.02, 1.0, 25));
        Vec wOwn = trainOrLoad(pre + s.file, tr, va, th0, true, 7, gens, lambda, 7001, std::string("box 0.05, ") + s.name, TM);
        if (!s.off) wMain = wOwn;
        Family ft = s.f;
        ft.T = quick ? 1200 : 3000;
        int KT = quick ? 16 : 60;
        DataSet ds = makeSet(ft, SEED_GEN + 1000 * (uint64_t)s.genIdx, KT);
        auto meanOf = [&](const Runs& r) { double m = 0; for (int k = 0; k < KT; k++) m += (r[k].diverged ? 1e6 : r[k].regret / ds.ref[k]) / KT; return m; };
        double thStar = tuneLog([&](double v) { return meanOf(runAll(ds, [&](const Instance& in) { return runPED(in, constRule(v)); })); }, 0.02, 1.0, 25);
        Runs cStar = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thStar)); });
        double b = meanOf(cStar), eta1 = 0, eta05 = 0;
        for (auto& in : ds.inst) { eta1 += certEta(in, THETA_MIN, ZETA) / KT; eta05 += certEta(in, TM, ZETA) / KT; }
        std::printf("\nscenario %s: best constant theta* %.3f; certified eta %.4f (box 0.1), %.4f (box 0.05)\n", s.name, thStar, eta1, eta05);
        auto line = [&](const char* nm, const Runs& r) {
            int wins = 0; double th = 0;
            for (int k = 0; k < KT; k++) { if (r[k].regret < cStar[k].regret) wins++; th += r[k].thetaMean / KT; }
            std::printf("  %-50s %.3f   wins %d/%d   mean theta %.3f\n", nm, meanOf(r) / b, wins, KT, th);
        };
        line("PED-C (constant of the main training set)", runAll(ds, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); }));
        line("L-PED, box 0.1, trained on the main family", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); }));
        line("L-PED, box 0.05, trained on the main family", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wMain, tu.constTheta, true, 1.0, TM)); }));
        // control: the same rule with the release limit that is certified for the box 0.1 (about twice as fast; not certified for the box 0.05)
        line("  same rule, release limit of the box 0.1", runAll(ds, [&](const Instance& in) {
            return runPED(in, learnedRule(in, wMain, tu.constTheta, true, certEta(in, THETA_MIN, ZETA) / certEta(in, TM, ZETA), TM)); }));
        line("  same rule, no release limit", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wMain, tu.constTheta, false, 1.0, TM)); }));
        if (s.off) {
            std::printf("  (rule of this family: training started from the constant %.3f tuned on its training set)\n", th0);
            line("L-PED, box 0.05, trained on this family", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wOwn, th0, true, 1.0, TM)); }));
        }
        std::fflush(stdout);
    }
    return 0;
}

// The same instances with other coordinate scales: only the conditioning of the Hessians changes.
static int modeCond(bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    int K = quick ? 16 : 100;
    for (double cs : {1.0, 0.5, 0.0}) {
        Family f = trainFamily();
        f.T = quick ? 1200 : 3000;
        f.coordSpread = cs;
        DataSet ds = makeSet(f, SEED_GEN + 20000, K);
        double cond = 0, mu = 0;
        for (auto& in : ds.inst) { cond += std::log10(in.condRaw) / K; mu += in.muRel / K; }
        std::printf("\ncoordinate scales in 10^[-%.1f, %.1f], all other random numbers unchanged: %d instances, T %d, mean log10(cond) %.2f, muRel %.3f\n", cs, cs, K, f.T, cond, mu);
        std::vector<Row> rows;
        rows.push_back({"DOGD (best step per instance)", runBestPerInstance(ds, [](const Instance& in, double v) { return runDOGD(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
        rows.push_back({"GT (best step per instance)", runBestPerInstance(ds, [](const Instance& in, double v) { return runGT(in, v / in.Lmax, false); }, 1e-3, 2.0, 25)});
        rows.push_back({"ED (best step per instance)", runBestPerInstance(ds, [](const Instance& in, double v) { return runED(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
        rows.push_back({"GTAdam (best step per instance)", runBestPerInstance(ds, [&](const Instance& in, double v) { return runGT(in, v, true, tu.gtadamB1, tu.gtadamB2); }, 1e-4, 1.0, 25)});
        int base = (int)rows.size();
        rows.push_back({"PED-C (constant from training)", runAll(ds, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); })});
        rows.push_back({"PED-C (best constant per instance)", runBestPerInstance(ds, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25)});
        rows.push_back({"PED-H (hand-designed, certified)", runAll(ds, [&](const Instance& in) { return runPED(in, heurRule(in, tu, true)); })});
        rows.push_back({"L-PED (certified)", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); })});
        rows.push_back({"L-PED-free (no release limit)", runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false)); })});
        printRows(rows, base);
        std::fflush(stdout);
    }
    return 0;
}

// ---------------------------------------------------------------- non-quadratic costs
// Robust regression with a pseudo-Huber-type loss: same matrices, targets, graph and noise as the main family, plus 5% outliers.
static Family nqFamily() {
    Family f = trainFamily();
    f.nq = true; f.nqDelta = 0.3; f.nqC = 1.5;
    f.outlierProb = 0.05; f.outlierScale = 8.0;
    return f;
}

static int modeNq(bool quick, bool train) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    std::filesystem::create_directories("results\\seeds");
    Family fam = nqFamily();
    int K = quick ? 12 : 40, KV = quick ? 6 : 24, gens = quick ? 20 : 150, lambda = quick ? 16 : 24;
    DataSet tr = makeSet(fam, SEED_TRAIN + 70000, K);
    auto ratio = [&](const std::function<RunStats(const Instance&)>& fn) { return evalSet(tr, fn).ratio; };
    Tuned nq = tu;
    nq.constTheta = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runPED(in, constRule(v)); }); }, 0.02, 1.0, 25);
    double best = 1e300;
    for (double hA : {0.05, 0.1, 0.2, 0.4, 0.8})
        for (double hB : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6}) {
            Tuned c = nq; c.hA = hA; c.hB = hB;
            double v = ratio([&](const Instance& in) { return runPED(in, heurRule(in, c, true)); });
            if (v < best) { best = v; nq.hA = hA; nq.hB = hB; }
        }
    std::printf("non-quadratic costs: pseudo-Huber-type loss with curvature in (%.2f, 1], scale %.1f x noise level, %.0f%% of the noise samples x%.0f\n",
                fam.nqDelta, fam.nqC, 100 * fam.outlierProb, fam.outlierScale);
    std::printf("  tuned on %d instances (T %d): PED-C theta %.3f (quadratic problems: %.3f), PED-H (%.2f, %.2f)\n", K, fam.T, nq.constTheta, tu.constTheta, nq.hA, nq.hB);
    std::fflush(stdout);
    Vec wn;
    const std::string file = std::string("results\\seeds\\") + (quick ? "q_" : "") + "nq_cert.txt";
    if (train) {
        // the rule trained on the quadratic problems is fine-tuned with the release limit certified for these costs
        DataSet va = makeSet(fam, SEED_VAL + 70000, KV);
        wn = trainOrLoad(file, tr, va, nq.constTheta, true, 7, gens, lambda, 9002, "non-quadratic, fine-tuned", THETA_MIN, nullptr, &wc);
    } else wn = loadVec(file);
    Family ft = fam;
    ft.T = quick ? 1200 : 3000;
    int KT = quick ? 12 : 100;
    DataSet te = makeSet(ft, SEED_GEN + 30000, KT);
    double mu = 0, et = 0, rho = 0;
    for (auto& in : te.inst) { double e = certEta(in, THETA_MIN, ZETA); mu += in.muRel / KT; et += e / KT; rho += certRho2(in, THETA_MIN, 1.0, e) / KT; }
    std::printf("  test set: %d instances, T %d; mu %.4f, certified eta %.5f, certified rhoBar^2 %.5f\n", KT, ft.T, mu, et, rho);
    std::vector<Row> rows;
    rows.push_back({"ED (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runED(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
    rows.push_back({"GTAdam (best step per instance)", runBestPerInstance(te, [&](const Instance& in, double v) { return runGT(in, v, true, tu.gtadamB1, tu.gtadamB2); }, 1e-4, 1.0, 25)});
    int base = (int)rows.size();
    rows.push_back({"PED-C (tuned on these costs)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(nq.constTheta)); })});
    rows.push_back({"PED-C (constant of quadratic set)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); })});
    rows.push_back({"PED-C (best constant per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25)});
    rows.push_back({"PED-H (tuned on these costs)", runAll(te, [&](const Instance& in) { return runPED(in, heurRule(in, nq, true)); })});
    rows.push_back({"L-PED zero-shot (certified)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); })});
    rows.push_back({"L-PED zero-shot, eta of quadratic", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true, 1.0 / fam.nqDelta)); })});
    rows.push_back({"L-PED-free zero-shot", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false)); })});
    if ((int)wn.size() == Rule::numParams(7))
        rows.push_back({"L-PED fine-tuned on these costs", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wn, nq.constTheta, true)); })});
    std::printf("\ndynamic regret per instance relative to PED-C tuned on these costs (mean of the per-instance ratios)\n");
    printRows(rows, base);
    return 0;
}

// Where does the gain of the learned step come from? Bursts on/off x heterogeneous/homogeneous drift-to-noise ratio
// (homogeneous: the same quiet drift, noise level and coordinate factor in all instances and coordinates). A rule is
// trained on every family with the box lower bound 0.05 and compared with the constant re-tuned on the test set.
static int modeFactor(bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    std::filesystem::create_directories("results\\seeds");
    const double TM = 0.05;
    const std::string pre = quick ? "results\\seeds\\q_" : "results\\seeds\\";
    int K = quick ? 16 : 40, KV = quick ? 8 : 24, gens = quick ? 40 : 400, lambda = quick ? 16 : 24;
    struct Cell { const char* name; bool bursts, hetero; const char* file; uint64_t off, testSeed; };
    const Cell cells[4] = {
        {"bursts, heterogeneous (main family)", true, true, "tm05_main.txt", 0, SEED_GEN},
        {"no bursts, heterogeneous", false, true, "tm05_nobursts.txt", 50000, SEED_GEN + 11000},
        {"bursts, homogeneous", true, false, "tm05_homo_bursts.txt", 80000, SEED_GEN + 41000},
        {"no bursts, homogeneous", false, false, "tm05_homo_nobursts.txt", 90000, SEED_GEN + 42000}};
    std::printf("mean normalized regret divided by that of PED-C* (constant re-tuned on the test set of the family); rules trained per family, box 0.05\n");
    for (auto& c : cells) {
        Family f = trainFamily();
        if (!c.bursts) f.burstStart = 0;
        if (!c.hetero) { f.quietLo = f.quietHi = std::sqrt(0.004 * 0.03); f.noiseLo = f.noiseHi = 1.0; f.hetLo = f.hetHi = 1.0; }
        DataSet tr = makeSet(f, SEED_TRAIN + c.off, K), va = makeSet(f, SEED_VAL + c.off, KV);
        double th0 = tu.constTheta;
        if (c.off) th0 = std::max(TM, tuneLog([&](double v) { return evalSet(tr, [&](const Instance& in) { return runPED(in, constRule(v)); }).ratio; }, 0.02, 1.0, 25));
        Vec w = trainOrLoad(pre + c.file, tr, va, th0, true, 7, gens, lambda, 7001, std::string("factor: ") + c.name, TM);
        Family ft = f;
        ft.T = quick ? 1200 : 3000;
        int KT = quick ? 16 : 60;
        DataSet ds = makeSet(ft, c.testSeed, KT);
        auto meanOf = [&](const Runs& r) { double m = 0; for (int k = 0; k < KT; k++) m += (r[k].diverged ? 1e6 : r[k].regret / ds.ref[k]) / KT; return m; };
        double thStar = tuneLog([&](double v) { return meanOf(runAll(ds, [&](const Instance& in) { return runPED(in, constRule(v)); })); }, 0.02, 1.0, 25);
        Runs cStar = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thStar)); });
        double b = meanOf(cStar);
        Runs perInst = runBestPerInstance(ds, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25);
        Runs lp = runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, TM)); });
        int wins = 0;
        for (int k = 0; k < KT; k++) if (lp[k].regret < cStar[k].regret) wins++;
        double lo = 1e300, hi = 0;
        for (auto& r : perInst) { lo = std::min(lo, r.thetaMean); hi = std::max(hi, r.thetaMean); }
        std::printf("\n%s: best common constant theta* %.3f; best constant of the single instances %.3f..%.3f\n", c.name, thStar, lo, hi);
        std::printf("  PED-C, best constant per instance   %.3f\n", meanOf(perInst) / b);
        std::printf("  L-PED trained on this family        %.3f   wins %d/%d\n", meanOf(lp) / b, wins, KT);
        {
            // the same comparison without the start-up transient: regret of the slots from B on, constants re-tuned for these slots
            const int B = 500;
            double thB = tuneLog([&](double v) { return meanOf(runAll(ds, [&](const Instance& in) { return runPED(in, constRule(v), B); })); }, 0.02, 1.0, 25);
            Runs cB = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thB), B); });
            Runs pB = runBestPerInstance(ds, [B](const Instance& in, double v) { return runPED(in, constRule(v), B); }, 0.02, 1.0, 25);
            Runs lB = runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, TM), B); });
            int wB = 0;
            for (int k = 0; k < KT; k++) if (lB[k].regret < cB[k].regret) wB++;
            std::printf("  slots from %d on: theta* %.3f; best constant per instance %.3f; L-PED %.3f   wins %d/%d\n", B, thB, meanOf(pB) / meanOf(cB), meanOf(lB) / meanOf(cB), wB, KT);
            // share of the first B slots in the regret of PED-C*
            double share = 0;
            for (int k = 0; k < KT; k++) {
                RunStats late = runPED(ds.inst[k], constRule(thStar), B);
                share += (1.0 - late.regret * (ft.T - B) / (cStar[k].regret * ft.T)) / KT;
            }
            std::printf("  share of the first %d slots in the regret of PED-C*: %.1f%%\n", B, 100 * share);
        }
        std::fflush(stdout);
    }
    return 0;
}

// ---------------------------------------------------------------- how much could ANY adaptation of the step gain?
// PED with step tables chosen in hindsight on the evaluated slots themselves: one constant, one constant per coordinate
// (or per node and coordinate), one constant per window of W slots, one per window and coordinate. The windows are
// optimized greedily in time: the step of a window minimizes the regret up to the end of that window, the earlier
// windows being fixed. These are upper estimates of what a causal rule of the same granularity can gain.
static Rule tableRule(const Vec& sched, int W, int cols) {
    Rule r; r.kind = 4; r.sched = sched; r.schedW = W; r.schedCols = cols; r.thetaMin = 1e-4; r.theta0 = sched[0];
    return r;
}
struct Hind { double regret = 0, lo = 0, hi = 0; Vec first; };
// from: first evaluated slot (a multiple of W; the slots before it keep the entries of 'init', which has cols entries)
static Hind hindsight(const Instance& in, int from, int W, int cols, const Vec& init, bool parallel) {
    const int G = 21;
    const double LO = 0.02, HI = 1.0;
    int T = in.T, rows = (T + W - 1) / W;
    Vec sched((size_t)rows * cols);
    for (int r = 0; r < rows; r++) for (int c = 0; c < cols; c++) sched[(size_t)r * cols + c] = init[c];
    Instance work = in;
    int sweeps = cols == 1 ? 1 : (rows == 1 ? 3 : 2);
    for (int r = from / W; r < rows; r++) {
        work.T = std::min(T, (r + 1) * W);
        for (int sweep = 0; sweep < sweeps; sweep++)
            for (int c = 0; c < cols; c++) {
                Vec cand(G + 1), val(G + 1);
                cand[0] = sched[(size_t)r * cols + c];   // the current value stays unless another one is strictly better
                for (int g = 0; g < G; g++) cand[g + 1] = LO * std::pow(HI / LO, g / (double)(G - 1));
#pragma omp parallel for if (parallel)
                for (int g = 0; g <= G; g++) {
                    Rule rule = tableRule(sched, W, cols);
                    rule.sched[(size_t)r * cols + c] = cand[g];
                    RunStats s = runPED(work, rule, from);
                    val[g] = s.diverged ? 1e300 : s.regret;
                }
                int gb = 0;
                for (int g = 1; g <= G; g++) if (val[g] < val[gb]) gb = g;
                sched[(size_t)r * cols + c] = cand[gb];
            }
    }
    Hind h;
    h.regret = runPED(in, tableRule(sched, W, cols), from).regret;
    h.lo = 1e300; h.hi = 0;
    for (size_t k = (size_t)(from / W) * cols; k < sched.size(); k++) { h.lo = std::min(h.lo, sched[k]); h.hi = std::max(h.hi, sched[k]); }
    h.first.assign(sched.begin() + (size_t)(from / W) * cols, sched.begin() + (size_t)(from / W + 1) * cols);
    return h;
}

// Azure trace: hindsight step tables on the test window, relative to PED-C tuned on the first two days.
static int modeOracleAzure(const char* path, uint64_t graphSeed, int spm = 1) {
    const int agg = spm < 0 ? -spm : 1;
    auto slotsOf = [&](int minutes) { return spm < 0 ? minutes / agg : minutes * spm; };
    const int TUNE = slotsOf(2880), BURN = slotsOf(120);
    Instance full; Vec scale;
    if (!loadAzure(path, full, scale, TUNE, graphSeed, agg)) { std::printf("cannot read %s\n", path); return 1; }
    Instance tune = full;
    tune.T = TUNE;
    int n = full.n, d = full.d, T = full.T;
    double thTune = tuneLog([&](double v) { RunStats s = runPED(tune, constRule(v), BURN); return s.diverged ? 1e300 : s.regret; }, 0.02, 1.0, 25);
    double base = runPED(full, constRule(thTune), TUNE).regret;
    double same = runPED(full, tableRule(Vec(1, thTune), T, 1), TUNE).regret;
    std::printf("Azure trace %s (graph seed %llu, %s %d): PED-C tuned on the first two days, theta %.3f, regret per slot on the test window %.5g (as a table: %.5g)\n",
                path, (unsigned long long)graphSeed, spm < 0 ? "minutes per slot" : "slots per minute", spm < 0 ? agg : spm, thTune, base, same);
    std::printf("hindsight step tables on the test window, regret relative to that PED-C:\n");
    Hind h1 = hindsight(full, TUNE, T, 1, Vec(1, thTune), true);
    std::printf("  %-52s %.4f   (theta %.3f)\n", "one constant", h1.regret / base, h1.first[0]);
    Hind hd = hindsight(full, TUNE, T, d, Vec(d, h1.first[0]), true);
    std::printf("  %-52s %.4f   (theta %.3f..%.3f)\n", "one constant per coordinate", hd.regret / base, hd.lo, hd.hi);
    Vec initN((size_t)n * d);
    for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) initN[(size_t)i * d + l] = hd.first[l];
    Hind hn = hindsight(full, TUNE, T, n * d, initN, true);
    std::printf("  %-52s %.4f   (theta %.3f..%.3f)\n", "one constant per node and coordinate", hn.regret / base, hn.lo, hn.hi);
    std::fflush(stdout);
    for (int Wm : {1440, 240, 60, 15}) {
        int W = slotsOf(Wm);
        if ((Wm == 1440 && spm > 0) || W < 3 || TUNE % W != 0) continue;
        Hind h = hindsight(full, TUNE, W, 1, Vec(1, h1.first[0]), true);
        std::printf("  one constant per %3d min%-29s %.4f   (theta %.3f..%.3f)\n", Wm, "", h.regret / base, h.lo, h.hi);
        std::fflush(stdout);
    }
    for (int Wm : {1440, 240, 60}) {
        int W = slotsOf(Wm);
        if ((Wm == 1440 && spm > 0) || W < 3 || TUNE % W != 0) continue;
        Hind h = hindsight(full, TUNE, W, d, hd.first, true);
        std::printf("  one constant per %3d min and coordinate%-14s %.4f   (theta %.3f..%.3f)\n", Wm, "", h.regret / base, h.lo, h.hi);
        std::fflush(stdout);
    }
    return 0;
}

// The same tables on test instances of the synthetic family, relative to PED-C with the constant tuned on the training set.
static int modeOracleSynth(int count) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    Family fam = trainFamily();
    fam.T = 3000;
    DataSet te = makeSet(fam, SEED_TEST, count);
    int d = fam.d, T = fam.T;
    const int NR = 7;
    const char* names[NR] = {"one constant per instance", "one constant per instance and coordinate", "one constant per 240 slots", "one constant per 60 slots",
                             "one constant per 15 slots", "one constant per 240 slots and coordinate", "one constant per 60 slots and coordinate"};
    std::vector<Vec> ratio(NR + 3, Vec(count));
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < count; k++) {
        const Instance& in = te.inst[k];
        double base = runPED(in, constRule(tu.constTheta)).regret;
        Hind h1 = hindsight(in, 0, T, 1, Vec(1, tu.constTheta), false);
        Hind hd = hindsight(in, 0, T, d, Vec(d, h1.first[0]), false);
        ratio[0][k] = h1.regret / base;
        ratio[1][k] = hd.regret / base;
        ratio[2][k] = hindsight(in, 0, 240, 1, Vec(1, h1.first[0]), false).regret / base;
        ratio[3][k] = hindsight(in, 0, 60, 1, Vec(1, h1.first[0]), false).regret / base;
        ratio[4][k] = hindsight(in, 0, 15, 1, Vec(1, h1.first[0]), false).regret / base;
        ratio[5][k] = hindsight(in, 0, 240, d, hd.first, false).regret / base;
        ratio[6][k] = hindsight(in, 0, 60, d, hd.first, false).regret / base;
        ratio[7][k] = runPED(in, learnedRule(in, wc, tu.constTheta, true)).regret / base;
        ratio[8][k] = runPED(in, learnedRule(in, wf, tu.constTheta, false)).regret / base;
        ratio[9][k] = runPED(in, oracleRule(in, tu, false)).regret / base;
    }
    std::printf("synthetic family: %d test instances, T %d; mean per-instance regret ratio to PED-C (constant %.3f from the training set)\n", count, T, tu.constTheta);
    auto meanOf = [&](const Vec& v) { double m = 0; for (double x : v) m += x / v.size(); return m; };
    for (int r = 0; r < NR; r++) std::printf("  hindsight, %-45s %.4f\n", names[r], meanOf(ratio[r]));
    std::printf("  %-56s %.4f\n", "L-PED (certified)", meanOf(ratio[7]));
    std::printf("  %-56s %.4f\n", "L-PED-free", meanOf(ratio[8]));
    std::printf("  %-56s %.4f\n", "two-level step that knows the bursts (no limit)", meanOf(ratio[9]));
    return 0;
}

// Diagnostics for one cell of 'factor' (cell 0..3): where could a step rule gain on this family? Share of the start-up
// transient in the regret of the best constant, best constants for the time after the transient, hindsight tables.
static Family factorFamily(int cell) {
    Family f = trainFamily();
    if (cell == 1 || cell == 3) f.burstStart = 0;
    if (cell >= 2) { f.quietLo = f.quietHi = std::sqrt(0.004 * 0.03); f.noiseLo = f.noiseHi = 1.0; f.hetLo = f.hetHi = 1.0; }
    return f;
}
static int modeDiag(int cell, int count) {
    const uint64_t testSeed[4] = {SEED_GEN, SEED_GEN + 11000, SEED_GEN + 41000, SEED_GEN + 42000};
    const char* wfile[4] = {"tm05_main.txt", "tm05_nobursts.txt", "tm05_homo_bursts.txt", "tm05_homo_nobursts.txt"};
    const uint64_t off[4] = {0, 50000, 80000, 90000};
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    Family f = factorFamily(cell);
    f.T = 3000;
    int T = f.T, d = f.d, n = f.n;
    DataSet ds = makeSet(f, testSeed[cell], count);
    auto meanReg = [&](const std::function<RunStats(const Instance&)>& fn) {
        Runs r = runAll(ds, fn);
        double m = 0;
        for (int k = 0; k < count; k++) m += (r[k].diverged ? 1e6 : r[k].regret / ds.ref[k]) / count;
        return m;
    };
    // sum of the normalized regret over the slots [a, b) for a rule, mean over the instances, per slot
    auto window = [&](const std::function<Rule(const Instance&)>& mk, int a, int b) {
        double m = 0;
        Runs ra = runAll(ds, [&](const Instance& in) { return runPED(in, mk(in), a); });
        Runs rb = b < T ? runAll(ds, [&](const Instance& in) { return runPED(in, mk(in), b); }) : Runs();
        for (int k = 0; k < count; k++) {
            double s = ra[k].regret * (T - a) - (b < T ? rb[k].regret * (T - b) : 0.0);
            m += s / (b - a) / ds.ref[k] / count;
        }
        return m;
    };
    double thAll = tuneLog([&](double v) { return meanReg([&](const Instance& in) { return runPED(in, constRule(v)); }); }, 0.02, 1.0, 25);
    double thLate = tuneLog([&](double v) { return meanReg([&](const Instance& in) { return runPED(in, constRule(v), 500); }); }, 0.02, 1.0, 25);
    std::printf("cell %d: %d test instances, T %d. Best common constant: all slots %.3f, slots from 500 on %.3f\n", cell, count, T, thAll, thLate);
    const int edges[6] = {0, 50, 200, 500, 1500, 3000};
    // learned rule of this cell (box 0.05), started from the constant tuned on its training set (as in 'factor')
    Vec w = loadVec(std::string("results\\seeds\\") + wfile[cell]);
    double th0 = tu.constTheta;
    if (off[cell]) {
        DataSet tr = makeSet(factorFamily(cell), SEED_TRAIN + off[cell], 40);
        th0 = std::max(0.05, tuneLog([&](double v) { return evalSet(tr, [&](const Instance& in) { return runPED(in, constRule(v)); }).ratio; }, 0.02, 1.0, 25));
    }
    bool haveW = (int)w.size() == Rule::numParams(7);
    std::printf("  normalized regret per slot (reference: theta = 1 over all slots) in time windows; training-set constant %.3f\n", th0);
    std::printf("  %-12s %12s %12s %12s %12s\n", "slots", "const all", "const late", "L-PED", "L-PED/const all");
    for (int e = 0; e < 5; e++) {
        double a = window([&](const Instance&) { return constRule(thAll); }, edges[e], edges[e + 1]);
        double b = window([&](const Instance&) { return constRule(thLate); }, edges[e], edges[e + 1]);
        double c = haveW ? window([&](const Instance& in) { return learnedRule(in, w, th0, true, 1.0, 0.05); }, edges[e], edges[e + 1]) : 0.0;
        std::printf("  %4d..%-6d %12.5f %12.5f %12.5f %12.3f\n", edges[e], edges[e + 1] - 1, a, b, c, c / a);
    }
    double base = meanReg([&](const Instance& in) { return runPED(in, constRule(thAll)); });
    double baseLate = meanReg([&](const Instance& in) { return runPED(in, constRule(thLate), 500); });
    if (haveW) {
        std::printf("  L-PED / PED-C*: all slots %.3f; slots from 500 on (constant re-tuned for these slots) %.3f\n",
                    meanReg([&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, 0.05)); }) / base,
                    meanReg([&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, 0.05), 500); }) / baseLate);
    }
    // hindsight tables for the slots from 500 on (ratio of the mean normalized regrets to the best common constant for these slots)
    std::vector<Vec> acc(6, Vec(count));
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < count; k++) {
        const Instance& in = ds.inst[k];
        Hind h1 = hindsight(in, 500, 100000, 1, Vec(1, thLate), false);
        Hind hd = hindsight(in, 500, 100000, d, Vec(d, h1.first[0]), false);
        Vec initN((size_t)n * d);
        for (int i = 0; i < n; i++) for (int l = 0; l < d; l++) initN[(size_t)i * d + l] = hd.first[l];
        Hind hn = hindsight(in, 500, 100000, n * d, initN, false);
        acc[0][k] = h1.regret / ds.ref[k];
        acc[1][k] = hd.regret / ds.ref[k];
        acc[2][k] = hn.regret / ds.ref[k];
        acc[3][k] = hindsight(in, 500, 250, 1, Vec(1, h1.first[0]), false).regret / ds.ref[k];
        acc[4][k] = hindsight(in, 500, 50, 1, Vec(1, h1.first[0]), false).regret / ds.ref[k];
        acc[5][k] = hindsight(in, 500, 250, d, hd.first, false).regret / ds.ref[k];
    }
    const char* nm[6] = {"one constant per instance", "per instance and coordinate", "per instance, node and coordinate", "per instance and 250 slots", "per instance and 50 slots",
                         "per instance, 250 slots and coordinate"};
    std::printf("  hindsight step tables, slots from 500 on, relative to the best common constant for these slots:\n");
    for (int r = 0; r < 6; r++) { double m = 0; for (double v : acc[r]) m += v / count; std::printf("    %-40s %.3f\n", nm[r], m / baseLate); }
    return 0;
}

// Main test set without the start-up transient: regret of the slots from B on (per-instance ratios to PED-C as in Table 1).
static int modeLate(int B) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    Family fam = trainFamily();
    fam.T = 3000;
    int K = 200;
    DataSet te = makeSet(fam, SEED_TEST, K);
    Runs full = runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); });
    Runs base = runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta), B); });
    double share = 0;
    for (int k = 0; k < K; k++) share += (1.0 - base[k].regret * (fam.T - B) / (full[k].regret * fam.T)) / K;
    std::printf("main test set (%d instances, T %d): the first %d slots carry %.1f%% of the regret of PED-C (mean over the instances)\n", K, fam.T, B, 100 * share);
    std::printf("regret of the slots from %d on, per-instance ratio to PED-C (constant %.3f from the training set):\n", B, tu.constTheta);
    std::vector<Row> rows;
    rows.push_back({"PED-C (constant from training)", base});
    rows.push_back({"PED-C (best constant per instance)", runBestPerInstance(te, [B](const Instance& in, double v) { return runPED(in, constRule(v), B); }, 0.02, 1.0, 25)});
    rows.push_back({"PED-H (hand-designed, certified)", runAll(te, [&](const Instance& in) { return runPED(in, heurRule(in, tu, true), B); })});
    rows.push_back({"L-PED (certified)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true), B); })});
    rows.push_back({"L-PED-free (no release limit)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false), B); })});
    rows.push_back({"Oracle two-level (certified)", runAll(te, [&](const Instance& in) { return runPED(in, oracleRule(in, tu, true), B); })});
    rows.push_back({"Oracle two-level (no limit)", runAll(te, [&](const Instance& in) { return runPED(in, oracleRule(in, tu, false), B); })});
    printRows(rows, 0);
    // the same with the common constant re-tuned on these slots of the test set
    auto meanOf = [&](const Runs& r) { double m = 0; for (int k = 0; k < K; k++) m += (r[k].diverged ? 1e6 : r[k].regret / te.ref[k]) / K; return m; };
    double thB = tuneLog([&](double v) { return meanOf(runAll(te, [&](const Instance& in) { return runPED(in, constRule(v), B); })); }, 0.02, 1.0, 25);
    Runs cB = runAll(te, [&](const Instance& in) { return runPED(in, constRule(thB), B); });
    std::printf("common constant re-tuned on these slots: %.3f; ratio of the mean normalized regrets to it: PED-C %.3f, L-PED %.3f, L-PED-free %.3f\n", thB,
                meanOf(base) / meanOf(cB), meanOf(rows[3].runs) / meanOf(cB), meanOf(rows[4].runs) / meanOf(cB));
    return 0;
}

// Training of the four factor cells repeated with other seeds (weights results\seeds\tm05_<cell>_<seed>.txt); every run
// is compared with the constants re-tuned on the test set of its cell, on all slots and on the slots from 500 on.
static int modeFactorSeeds(int extra) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    std::filesystem::create_directories("results\\seeds");
    const double TM = 0.05;
    const int B = 500, K = 40, KV = 24, gens = 400, lambda = 24, KT = 60;
    struct Cell { const char* name; const char* key; uint64_t off, testSeed; };
    const Cell cells[4] = {
        {"bursts, level differences (main family)", "main", 0, SEED_GEN},
        {"no bursts, level differences", "nobursts", 50000, SEED_GEN + 11000},
        {"bursts, no level differences", "homo_bursts", 80000, SEED_GEN + 41000},
        {"no bursts, no level differences", "homo_nobursts", 90000, SEED_GEN + 42000}};
    const uint64_t seeds[3] = {7001, 7101, 7201};
    int runs = 1 + std::max(0, std::min(extra, 2));
    std::printf("mean normalized regret divided by that of the constant re-tuned on the test set of the cell (all slots / slots from %d on); box 0.05, %d training runs per cell\n", B, runs);
    for (int ci = 0; ci < 4; ci++) {
        const Cell& c = cells[ci];
        Family f = factorFamily(ci);
        DataSet tr = makeSet(f, SEED_TRAIN + c.off, K), va = makeSet(f, SEED_VAL + c.off, KV);
        double th0 = tu.constTheta;
        if (c.off) th0 = std::max(TM, tuneLog([&](double v) { return evalSet(tr, [&](const Instance& in) { return runPED(in, constRule(v)); }).ratio; }, 0.02, 1.0, 25));
        Family ft = f;
        ft.T = 3000;
        DataSet ds = makeSet(ft, c.testSeed, KT);
        auto meanOf = [&](const Runs& r) { double m = 0; for (int k = 0; k < KT; k++) m += (r[k].diverged ? 1e6 : r[k].regret / ds.ref[k]) / KT; return m; };
        double thStar = tuneLog([&](double v) { return meanOf(runAll(ds, [&](const Instance& in) { return runPED(in, constRule(v)); })); }, 0.02, 1.0, 25);
        double thB = tuneLog([&](double v) { return meanOf(runAll(ds, [&](const Instance& in) { return runPED(in, constRule(v), B); })); }, 0.02, 1.0, 25);
        Runs cStar = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thStar)); });
        Runs cB = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(thB), B); });
        Runs pA = runBestPerInstance(ds, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25);
        Runs pB = runBestPerInstance(ds, [B](const Instance& in, double v) { return runPED(in, constRule(v), B); }, 0.02, 1.0, 25);
        std::printf("\n%s: re-tuned constant %.3f (all slots), %.3f (slots from %d on); best constant per instance %.3f / %.3f\n", c.name, thStar, thB, B,
                    meanOf(pA) / meanOf(cStar), meanOf(pB) / meanOf(cB));
        Vec all, late;
        for (int r = 0; r < runs; r++) {
            std::string file = std::string("results\\seeds\\tm05_") + c.key + (r == 0 ? "" : "_" + std::to_string(seeds[r])) + ".txt";
            Vec w = trainOrLoad(file, tr, va, th0, true, 7, gens, lambda, seeds[r], std::string("factor ") + c.key + ", seed " + std::to_string(seeds[r]), TM);
            Runs lp = runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, TM)); });
            Runs lB = runAll(ds, [&](const Instance& in) { return runPED(in, learnedRule(in, w, th0, true, 1.0, TM), B); });
            int wa = 0, wl = 0;
            for (int k = 0; k < KT; k++) { if (lp[k].regret < cStar[k].regret) wa++; if (lB[k].regret < cB[k].regret) wl++; }
            all.push_back(meanOf(lp) / meanOf(cStar));
            late.push_back(meanOf(lB) / meanOf(cB));
            std::printf("  L-PED, seed %llu: all slots %.5f (wins %d/%d), slots from %d on %.5f (wins %d/%d)\n", (unsigned long long)seeds[r], all.back(), wa, KT, B, late.back(), wl, KT);
            std::fflush(stdout);
        }
        auto stat = [](const Vec& v, double& m, double& lo, double& hi) { m = 0; lo = 1e300; hi = -1e300; for (double x : v) { m += x / v.size(); lo = std::min(lo, x); hi = std::max(hi, x); } };
        double m, lo, hi, m2, lo2, hi2;
        stat(all, m, lo, hi);
        stat(late, m2, lo2, hi2);
        std::printf("  %d runs: all slots mean %.5f (%.5f..%.5f); slots from %d on mean %.5f (%.5f..%.5f)\n", runs, m, lo, hi, B, m2, lo2, hi2);
        // reference: the constant equal to the box lower bound (what a rule that rests on the bound after the start-up achieves)
        Runs kB = runAll(ds, [&](const Instance& in) { return runPED(in, constRule(TM), B); });
        std::printf("  constant at the box lower bound %.2f: slots from %d on %.5f\n", TM, B, meanOf(kB) / meanOf(cB));
        std::fflush(stdout);
    }
    return 0;
}

// ---------------------------------------------------------------- real GPS tracks as the latent target
// File written by tool_geolife (protocol in its header): the main synthetic family with d = 2 whose latent path is the
// real position divided by S metres per normalized unit. Real motion, simulated sensing.
struct GpsData { int T = 0; std::vector<Vec> path; std::vector<int> set; };
static bool loadGps(const char* file, GpsData& g) {
    std::ifstream f(file);
    std::string w;
    double slot;
    int count = 0;
    if (!(f >> w >> g.T >> w >> slot >> w >> count)) return false;
    for (int k = 0; k < count; k++) {
        int s;
        std::string user, name;
        if (!(f >> s >> user >> name)) return false;
        Vec p((size_t)g.T * 2);
        for (auto& v : p) if (!(f >> v)) return false;
        g.set.push_back(s); g.path.push_back(std::move(p));
    }
    return true;
}
// which: 0 test, 1 fine-tuning, 2 validation
static DataSet gpsSet(const GpsData& g, int which, double S, const Family& fam, uint64_t seed0, int limit) {
    std::vector<int> idx;
    for (size_t k = 0; k < g.set.size(); k++) if (g.set[k] == which && (int)idx.size() < limit) idx.push_back((int)k);
    int K = (int)idx.size();
    DataSet ds;
    ds.inst.resize(K); ds.ref.resize(K);
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < K; k++) {
        Vec u = g.path[idx[k]];
        for (auto& v : u) v /= S;
        ds.inst[k] = makeInstance(fam, seed0 + (uint64_t)k, &u);
        Rule one; one.kind = 0; one.theta0 = 1.0;
        ds.ref[k] = runPED(ds.inst[k], one).regret;
    }
    return ds;
}

static int modeGps(const char* file, double S, bool quick) {
    Tuned tu; Vec wc, wf;
    if (!loadAll(tu, wc, wf)) return 1;
    GpsData g;
    if (!loadGps(file, g)) { std::printf("cannot read %s\n", file); return 1; }
    std::filesystem::create_directories("results\\seeds");
    Family fam = trainFamily();
    fam.d = 2; fam.m = 12; fam.T = g.T;
    int lim = quick ? 12 : 1 << 30, gens = quick ? 20 : 150, lambda = quick ? 16 : 24;
    DataSet te = gpsSet(g, 0, S, fam, 500000, lim), tr = gpsSet(g, 1, S, fam, 510000, lim), va = gpsSet(g, 2, S, fam, 520000, lim);
    int KT = (int)te.inst.size();
    Vec speed;
    for (size_t k = 0; k < g.set.size(); k++) {
        if (g.set[k] != 0) continue;
        double s = 0;
        for (int t = 1; t < g.T; t++) s += std::hypot(g.path[k][(size_t)2 * t] - g.path[k][(size_t)2 * t - 2], g.path[k][(size_t)2 * t + 1] - g.path[k][(size_t)2 * t - 1]);
        speed.push_back(s / (g.T - 1) / S);
    }
    std::sort(speed.begin(), speed.end());
    double mu = 0, et = 0;
    for (auto& in : te.inst) { mu += in.muRel / KT; et += certEta(in, THETA_MIN, ZETA) / KT; }
    std::printf("GPS tracks %s: %d slots, %g m per normalized unit; test %d, fine-tuning %d, validation %d instances (n %d, d %d, %d rows per node)\n",
                file, g.T, S, KT, (int)tr.inst.size(), (int)va.inst.size(), fam.n, fam.d, fam.m);
    std::printf("  mean displacement per slot in normalized units over the test tracks: 10%% %.3f, median %.3f, 90%% %.3f; mu %.3f, certified eta %.4f\n",
                speed[speed.size() / 10], speed[speed.size() / 2], speed[speed.size() * 9 / 10], mu, et);
    auto ratio = [&](const std::function<RunStats(const Instance&)>& fn) { return evalSet(tr, fn).ratio; };
    Tuned gp = tu;
    gp.constTheta = tuneLog([&](double v) { return ratio([&](const Instance& in) { return runPED(in, constRule(v)); }); }, 0.02, 1.0, 25);
    double best = 1e300;
    for (double hA : {0.05, 0.1, 0.2, 0.4, 0.8})
        for (double hB : {0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6}) {
            Tuned c = gp; c.hA = hA; c.hB = hB;
            double v = ratio([&](const Instance& in) { return runPED(in, heurRule(in, c, true)); });
            if (v < best) { best = v; gp.hA = hA; gp.hB = hB; }
        }
    double th0 = std::max(THETA_MIN, gp.constTheta);
    std::printf("  tuned on the fine-tuning set: PED-C theta %.3f (synthetic problems: %.3f), PED-H (%.2f, %.2f)\n", gp.constTheta, tu.constTheta, gp.hA, gp.hB);
    std::fflush(stdout);
    char name[64];
    std::snprintf(name, sizeof name, "%sgps_S%g_cert.txt", quick ? "q_" : "", S);
    Vec wg = trainOrLoad(std::string("results\\seeds\\") + name, tr, va, th0, true, 7, gens, lambda, 9003, "GPS tracks, fine-tuned", THETA_MIN, nullptr, &wc);

    std::vector<Row> rows;
    rows.push_back({"GT (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runGT(in, v / in.Lmax, false); }, 1e-3, 2.0, 25)});
    rows.push_back({"ED (best step per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runED(in, v / in.Lmax); }, 1e-3, 2.0, 25)});
    // GTAdam's step is the displacement per slot in raw units, so the range must cover the speed of the fastest tracks
    rows.push_back({"GTAdam (best step per instance)", runBestPerInstance(te, [&](const Instance& in, double v) { return runGT(in, v, true, tu.gtadamB1, tu.gtadamB2); }, 1e-4, 1e4, 41)});
    int base = (int)rows.size();
    rows.push_back({"PED-C (tuned on these tracks)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(gp.constTheta)); })});
    rows.push_back({"PED-C (constant of synthetic set)", runAll(te, [&](const Instance& in) { return runPED(in, constRule(tu.constTheta)); })});
    rows.push_back({"PED-C (best constant per instance)", runBestPerInstance(te, [](const Instance& in, double v) { return runPED(in, constRule(v)); }, 0.02, 1.0, 25)});
    rows.push_back({"PED-H (tuned on these tracks)", runAll(te, [&](const Instance& in) { return runPED(in, heurRule(in, gp, true)); })});
    rows.push_back({"L-PED zero-shot (certified)", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wc, tu.constTheta, true)); })});
    rows.push_back({"L-PED-free zero-shot", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wf, tu.constTheta, false)); })});
    rows.push_back({"L-PED fine-tuned on these tracks", runAll(te, [&](const Instance& in) { return runPED(in, learnedRule(in, wg, th0, true)); })});
    std::printf("\ndynamic regret per test instance relative to PED-C tuned on the fine-tuning tracks (mean of the per-instance ratios)\n");
    printRows(rows, base);
    for (const char* a : {"L-PED zero-shot (certified)", "L-PED fine-tuned on these tracks"})
        for (const char* b : {"PED-C (best constant per instance)", "PED-H (tuned on these tracks)"}) {
            const Runs *ra = nullptr, *rb = nullptr;
            for (auto& r : rows) { if (r.name == a) ra = &r.runs; if (r.name == b) rb = &r.runs; }
            Paired p = paired(*ra, *rb);
            std::printf("  %-34s vs %-36s %.4f +- %.4f, %d/%d\n", a, b, p.mean, p.se, p.wins, KT);
        }
    std::fflush(stdout);

    const int NR = 5;
    const char* names[NR] = {"one constant per instance", "one constant per 240 slots", "one constant per 60 slots", "one constant per 15 slots", "one constant per 60 slots and coordinate"};
    std::vector<Vec> hr(NR, Vec(KT));
#pragma omp parallel for schedule(dynamic)
    for (int k = 0; k < KT; k++) {
        const Instance& in = te.inst[k];
        double b = rows[base].runs[k].regret;
        Hind h1 = hindsight(in, 0, in.T, 1, Vec(1, gp.constTheta), false);
        hr[0][k] = h1.regret / b;
        hr[1][k] = hindsight(in, 0, 240, 1, Vec(1, h1.first[0]), false).regret / b;
        hr[2][k] = hindsight(in, 0, 60, 1, Vec(1, h1.first[0]), false).regret / b;
        hr[3][k] = hindsight(in, 0, 15, 1, Vec(1, h1.first[0]), false).regret / b;
        hr[4][k] = hindsight(in, 0, 60, in.d, Vec(in.d, h1.first[0]), false).regret / b;
    }
    std::printf("hindsight step tables on the test tracks (upper estimates of the gain of any adaptation), same reference:\n");
    for (int r = 0; r < NR; r++) {
        double m = 0;
        for (double v : hr[r]) m += v / KT;
        std::printf("  %-45s %.4f\n", names[r], m);
    }
    return 0;
}

int main(int argc, char** argv) {
    std::string mode = argc > 1 ? argv[1] : "";
    bool quick = argc > 2 && std::string(argv[2]) == "quick";
    if (mode == "gps") return modeGps(argc > 2 ? argv[2] : "data\\geolife_tracks.txt", argc > 3 ? std::atof(argv[3]) : 10.0, argc > 4 && std::string(argv[4]) == "quick");
    if (mode == "factorseeds") return modeFactorSeeds(argc > 2 ? std::atoi(argv[2]) : 2);
    if (mode == "late") return modeLate(argc > 2 ? std::atoi(argv[2]) : 500);
    if (mode == "diag") return modeDiag(argc > 2 ? std::atoi(argv[2]) : 3, argc > 3 ? std::atoi(argv[3]) : 16);
    if (mode == "oracle") {
        if (argc > 2 && std::string(argv[2]) == "synth") return modeOracleSynth(argc > 3 ? std::atoi(argv[3]) : 16);
        return modeOracleAzure(argc > 2 ? argv[2] : "data\\azure_llm_2024_sites.csv", argc > 3 ? (uint64_t)std::atoll(argv[3]) : 4242, argc > 4 ? std::atoi(argv[4]) : 1);
    }
    if (mode == "factor") return modeFactor(quick);
    if (mode == "nq") { int a = quick ? 3 : 2; return modeNq(quick, argc > a && std::string(argv[a]) == "train"); }
    if (mode == "seeds") { int a = quick ? 3 : 2; return modeSeeds(quick, argc > a ? std::atoi(argv[a]) : 8); }
    if (mode == "box") return modeBox(quick);
    if (mode == "cond") return modeCond(quick);
    if (mode == "train") return modeTrain(quick, argc > 3 ? std::atoi(argv[3]) : (argc > 2 && !quick ? std::atoi(argv[2]) : 0));
    if (mode == "eval") return modeEval(quick);
    if (mode == "gen") return modeGen(quick);
    if (mode == "trace") return modeTrace();
    if (mode == "azure") return modeAzure(argc > 2 ? argv[2] : "data\\azure_llm_2024_sites.csv", argc > 3 ? argv[3] : "", argc > 4 ? (uint64_t)std::atoll(argv[4]) : 4242, argc > 5 ? std::atoi(argv[5]) : 1);
    std::printf("usage: exp_dol train|eval|gen|seeds|box|cond|nq|factor [quick] | trace | late [B] | azure [sites.csv] [tag] [graphSeed]\n"
                "       exp_dol oracle [sites.csv] [graphSeed] | oracle synth [count] | diag [cell] [count] | factorseeds [extra] | gps [tracks.txt] [S] [quick]\n");
    return 1;
}
