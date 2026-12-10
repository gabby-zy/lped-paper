// Numerical check of Theorem 1 of the paper on random problems that are independent of the experiment
// families: time-varying Hessians with mu*D_i <= H_{i,t} <= D_i, drifting linear terms, gradient errors,
// and step sequences that only obey the safeguard (box + slow release).
//
// Algorithm (stacked form):
//   z  = x - P_t (grad + xi + y)                 P_t = diag(theta_t / D), xi = gradient error
//   y+ = y + L z                                  L   = Laplacian of the fixed dual weights g * c_ij
//   x+ = z - P_t Lt_t z                           Lt_t = Laplacian of the mixing weights c_ij / max(code_i, code_j)
// with 2 sum_j c_ij <= D_i, 0 < g <= 1 and code >= theta, so that L <= Lt_t <= P_t^-1.
// Lyapunov function  V_t(ex, ey) = ||ex||^2_{P_t^-1} + (1 + eta) ||ey||^2_{L^+}.
// Claims checked at every step:
//   (S) noise-free step: ||ex+||^2_{P_t^-1} + ||ey+||^2_{L^+} <= (1 - mu thetaMin) ||ex||^2_{P_t^-1} + ||ey||^2_{L^+} - ||ey||^2_{P_t}
//   (C) noise-free step: V_{t+1}(e+) <= rhoBar^2 V_t(e),  rhoBar^2 = max{(1 + eta)(1 - mu thetaMin), 1 - thetaMin sigma_L}
//   (T) actual step:     sqrt V_{t+1}(e_{t+1}) <= rhoBar sqrt V_t(e_t) + sqrt V_{t+1}(drift) + sqrt(1 + eta) ||xi_t||_{D^-1}
// Usage: exp_dol_verify [instances=300] [slots=400] [nq]
//   nq: non-quadratic local costs f_{i,t}(x) = sum_r rho(a_ir^T x - b_ir,t) with the pseudo-Huber-type rho of dol.hpp
//       (curvature in (delta, 1], A_i^T A_i <= D_i, drifting b); the Hessian then depends on the current point.
#include "dol.hpp"
using namespace dol;

static void randomOrthogonal(Rng& rng, int d, Vec& Q) {
    Q.assign((size_t)d * d, 0.0);
    for (int c = 0; c < d; c++) {
        Vec v(d);
        for (int k = 0; k < d; k++) v[k] = rng.normal();
        for (int p = 0; p < c; p++) {
            double dot = 0;
            for (int k = 0; k < d; k++) dot += v[k] * Q[(size_t)k * d + p];
            for (int k = 0; k < d; k++) v[k] -= dot * Q[(size_t)k * d + p];
        }
        double nrm = 0;
        for (int k = 0; k < d; k++) nrm += v[k] * v[k];
        nrm = std::sqrt(nrm);
        for (int k = 0; k < d; k++) Q[(size_t)k * d + c] = v[k] / nrm;
    }
}

int main(int argc, char** argv) {
    int instances = argc > 1 ? std::atoi(argv[1]) : 300;
    int T = argc > 2 ? std::atoi(argv[2]) : 400;
    bool nonquad = argc > 3 && std::string(argv[3]) == "nq";
    double worstStep = -1e300, worstRatio = 0, worstSum = 0, tightSum = 0, minRho = 1, maxRho = 0, maxEta = 0;
    long steps = 0, violS = 0, violC = 0, violT = 0;
    for (int inst = 0; inst < instances; inst++) {
        Rng rng(1000 + inst);
        int n = 4 + rng.below(9), d = 2 + rng.below(5);
        Graph g = inst % 3 == 0 ? ringGraph(n) : erGraph(n, rng.uni(0.25, 0.6), rng);
        double mu = rng.logUni(0.02, 0.5), thetaMin = rng.uni(0.05, 0.6);
        double zeta = inst % 4 == 0 ? 0.5 : rng.uni(0.2, 0.95);
        double dualGain = inst % 2 == 0 ? 1.0 : rng.logUni(0.03, 1.0);
        double noiseLevel = inst % 3 == 1 ? 0.0 : rng.logUni(0.01, 1.0);
        int pattern = inst % 5;

        Instance in;   // only D, the graph and the edge weights are used from this struct
        in.n = n; in.d = d; in.g = g;
        in.D.resize((size_t)n * d);
        for (auto& v : in.D) v = rng.logUni(0.1, 10.0);
        buildEdgeWeights(in, rng.uni(0.3, 1.0));

        int m = 0;
        double delta = 1, cs = 1;
        Vec Anq, bq, bqn;
        if (nonquad) {
            m = 2 * d + rng.below(2 * d + 1);
            delta = rng.uni(0.2, 0.8); cs = rng.logUni(0.3, 3.0);
            Anq.assign((size_t)n * m * d, 0.0);
            double kmin = 1e300;
            for (int i = 0; i < n; i++) {
                Vec G((size_t)m * d), M((size_t)d * d, 0.0), w;
                for (auto& v : G) v = rng.normal();
                for (int r = 0; r < m; r++) for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) M[(size_t)a * d + b] += G[(size_t)r * d + a] * G[(size_t)r * d + b];
                jacobiEig(M, d, w);
                double lmax = *std::max_element(w.begin(), w.end()), lmin = *std::min_element(w.begin(), w.end());
                kmin = std::min(kmin, lmin / lmax);
                for (int r = 0; r < m; r++) for (int l = 0; l < d; l++) Anq[((size_t)i * m + r) * d + l] = G[(size_t)r * d + l] * std::sqrt(in.Di(i)[l] / lmax);
            }
            mu = delta * kmin * (1 - 1e-12);   // delta * lambda_min(D^-1/2 A^T A D^-1/2): Assumption 1 holds with this mu
            bq.resize((size_t)n * m);
            for (auto& v : bq) v = rng.normal();
        }
        auto gradNq = [&](const Vec& bb, int i, const double* xv, double* out) {
            for (int l = 0; l < d; l++) out[l] = 0;
            for (int r = 0; r < m; r++) {
                const double* a = &Anq[((size_t)i * m + r) * d];
                double u = -bb[(size_t)i * m + r];
                for (int l = 0; l < d; l++) u += a[l] * xv[l];
                double p = nqPsi(u, delta, cs);
                for (int l = 0; l < d; l++) out[l] += a[l] * p;
            }
        };

        double sigmaL = 1e300, cbar = 0;
        for (double c : in.cw) cbar += c;
        cbar *= dualGain / (double)in.cw.size();
        std::vector<Vec> Lfac(d);   // Cholesky factors of L_l + (cbar/n) 11^T, used for ||.||_{L^+}
        for (int l = 0; l < d; l++) {
            Vec Lm((size_t)n * n, 0.0), Lh((size_t)n * n, 0.0), w;
            for (int i = 0; i < n; i++)
                for (size_t k = 0; k < g.nb[i].size(); k++) {
                    int j = g.nb[i][k];
                    double c = dualGain * in.cij(i, (int)k)[l];
                    Lm[(size_t)i * n + i] += c; Lm[(size_t)i * n + j] -= c;
                    Lh[(size_t)i * n + i] += c / in.Di(i)[l];
                    Lh[(size_t)i * n + j] -= c / std::sqrt(in.Di(i)[l] * in.Di(j)[l]);
                }
            jacobiEig(Lh, n, w);
            std::sort(w.begin(), w.end());
            sigmaL = std::min(sigmaL, w[1]);
            for (int a = 0; a < n * n; a++) Lm[a] += cbar / n;
            if (!cholesky(Lm, n)) { std::printf("Laplacian factorization failed\n"); return 1; }
            Lfac[l] = Lm;
        }
        double eta = zeta * mu * thetaMin / (1 - mu * thetaMin);
        double rho2 = std::max((1 + eta) * (1 - mu * thetaMin), 1 - thetaMin * sigmaL);
        double rhoBar = std::sqrt(rho2);
        minRho = std::min(minRho, rho2); maxRho = std::max(maxRho, rho2); maxEta = std::max(maxEta, eta);

        size_t N = (size_t)n * d;
        auto dualNorm = [&](const Vec& yv) {
            double s = 0;
            Vec col(n), sol(n);
            for (int l = 0; l < d; l++) {
                for (int i = 0; i < n; i++) col[i] = yv[(size_t)i * d + l];
                cholSolve(Lfac[l], n, col.data(), sol.data());
                for (int i = 0; i < n; i++) s += col[i] * sol[i];
            }
            return s;
        };
        auto primalNorm = [&](const Vec& ex, const Vec& th) {
            double s = 0;
            for (size_t k = 0; k < N; k++) s += ex[k] * ex[k] * in.D[k] / th[k];
            return s;
        };
        auto lyap = [&](const Vec& ex, const Vec& ey, const Vec& th) { return primalNorm(ex, th) + (1 + eta) * dualNorm(ey); };

        Vec x(N), y(N, 0.0), theta(N), thetaNext(N), q(N), H((size_t)n * d * d), Hn((size_t)n * d * d), qn(N);
        for (auto& v : x) v = rng.normal();
        for (auto& v : q) v = rng.normal();
        for (auto& v : theta) v = rng.uni(thetaMin, 1.0);
        auto drawH = [&](Vec& Hout) {
            Vec Q, lam(d);
            for (int i = 0; i < n; i++) {
                randomOrthogonal(rng, d, Q);
                for (int k = 0; k < d; k++) lam[k] = rng.uni(mu, 1.0);
                lam[0] = mu; lam[d - 1] = 1.0;
                for (int a = 0; a < d; a++) for (int b = 0; b < d; b++) {
                    double s = 0;
                    for (int k = 0; k < d; k++) s += Q[(size_t)a * d + k] * lam[k] * Q[(size_t)b * d + k];
                    Hout[((size_t)i * d + a) * d + b] = s * std::sqrt(in.Di(i)[a] * in.Di(i)[b]);
                }
            }
        };
        auto optimum = [&](const Vec& Hc, const Vec& qc, Vec& xs, Vec& ys) {
            Vec Hb((size_t)d * d, 0.0), rhs(d, 0.0), sol(d);
            for (int i = 0; i < n; i++) {
                for (int k = 0; k < d * d; k++) Hb[k] += Hc[(size_t)i * d * d + k];
                for (int l = 0; l < d; l++) rhs[l] += qc[(size_t)i * d + l];
            }
            cholesky(Hb, d);
            cholSolve(Hb, d, rhs.data(), sol.data());
            xs.resize(N); ys.resize(N);
            Vec gi(d);
            for (int i = 0; i < n; i++) {
                matVec(&Hc[(size_t)i * d * d], sol.data(), gi.data(), d);
                for (int l = 0; l < d; l++) { xs[(size_t)i * d + l] = sol[l]; ys[(size_t)i * d + l] = -(gi[l] - qc[(size_t)i * d + l]); }
            }
        };
        // one step from (x, y) with gradient errors xi; result in (xo, yo)
        Vec code(N), z(N), gr(d);
        auto stepAlg = [&](const Vec& xi, Vec& xo, Vec& yo) {
            for (size_t k = 0; k < N; k++) code[k] = quantizeUp(theta[k], thetaMin, 1.0);
            for (int i = 0; i < n; i++) {
                if (nonquad) gradNq(bq, i, &x[(size_t)i * d], gr.data());
                else {
                    matVec(&H[(size_t)i * d * d], &x[(size_t)i * d], gr.data(), d);
                    for (int l = 0; l < d; l++) gr[l] -= q[(size_t)i * d + l];
                }
                for (int l = 0; l < d; l++) {
                    size_t k = (size_t)i * d + l;
                    z[k] = x[k] - theta[k] / in.D[k] * (gr[l] + xi[k] + y[k]);
                }
            }
            for (int i = 0; i < n; i++)
                for (int l = 0; l < d; l++) {
                    double sx = 0, sy = 0;
                    size_t k = (size_t)i * d + l;
                    for (size_t e = 0; e < g.nb[i].size(); e++) {
                        size_t kj = (size_t)g.nb[i][e] * d + l;
                        double dz = in.cij(i, (int)e)[l] * (z[k] - z[kj]);
                        sy += dz;
                        sx += dz / std::max(code[k], code[kj]);
                    }
                    yo[k] = y[k] + dualGain * sy;
                    xo[k] = z[k] - theta[k] / in.D[k] * sx;
                }
        };
        // non-quadratic costs: global minimizer by Newton's method (damped, then pure steps), started from sol
        auto optimumNq = [&](const Vec& bb, Vec& xo, Vec& yo, Vec& sol) {
            Vec gs(d), Hm((size_t)d * d), stp(d), trial(d), gi(d);
            auto value = [&](const Vec& p) {
                double s = 0;
                for (int i = 0; i < n; i++) for (int r = 0; r < m; r++) {
                    const double* a = &Anq[((size_t)i * m + r) * d];
                    double u = -bb[(size_t)i * m + r];
                    for (int l = 0; l < d; l++) u += a[l] * p[l];
                    s += nqRho(u, delta, cs);
                }
                return s;
            };
            double val = value(sol);
            int pure = 0;
            for (int it = 0; it < 80 && pure < 4; it++) {
                std::fill(gs.begin(), gs.end(), 0.0);
                std::fill(Hm.begin(), Hm.end(), 0.0);
                for (int i = 0; i < n; i++) for (int r = 0; r < m; r++) {
                    const double* a = &Anq[((size_t)i * m + r) * d];
                    double u = -bb[(size_t)i * m + r];
                    for (int l = 0; l < d; l++) u += a[l] * sol[l];
                    double p = nqPsi(u, delta, cs), c2 = nqCurv(u, delta, cs);
                    for (int l = 0; l < d; l++) { gs[l] += a[l] * p; for (int k = 0; k < d; k++) Hm[(size_t)l * d + k] += c2 * a[l] * a[k]; }
                }
                if (!cholesky(Hm, d)) break;
                cholSolve(Hm, d, gs.data(), stp.data());
                double dec = 0;
                for (int l = 0; l < d; l++) dec += gs[l] * stp[l];
                if (dec < 1e-12 * (1 + std::fabs(val))) {   // close to the minimizer: pure Newton steps
                    for (int l = 0; l < d; l++) sol[l] -= stp[l];
                    pure++;
                    continue;
                }
                double s = 1;
                bool moved = false;
                for (int bt = 0; bt < 40 && !moved; bt++, s *= 0.5) {
                    for (int l = 0; l < d; l++) trial[l] = sol[l] - s * stp[l];
                    double v = value(trial);
                    if (v < val - 1e-4 * s * dec) { sol = trial; val = v; moved = true; }
                }
                if (!moved) break;
            }
            xo.resize(N); yo.resize(N);
            for (int i = 0; i < n; i++) {
                gradNq(bb, i, sol.data(), gi.data());
                for (int l = 0; l < d; l++) { xo[(size_t)i * d + l] = sol[l]; yo[(size_t)i * d + l] = -gi[l]; }
            }
        };
        drawH(H);
        Vec xs, ys, xsn, ysn, ex(N), ey(N), exc(N), eyc(N), xc(N), yc(N), xn(N), yn(N), xi(N), zero(N, 0.0), dx(N), dy(N), enx(N), eny(N), sol(d, 0.0);
        if (nonquad) optimumNq(bq, xs, ys, sol); else optimum(H, q, xs, ys);
        for (int t = 0; t < T; t++) {
            for (size_t k = 0; k < N; k++) { ex[k] = x[k] - xs[k]; ey[k] = y[k] - ys[k]; }
            double vT = lyap(ex, ey, theta), xP = primalNorm(ex, theta), dn = dualNorm(ey), yP = 0, xiNorm = 0;
            for (size_t k = 0; k < N; k++) yP += ey[k] * ey[k] * theta[k] / in.D[k];
            double lev = (t % 37 < 3) ? 5 * noiseLevel : noiseLevel;
            for (size_t k = 0; k < N; k++) { xi[k] = lev * std::sqrt(in.D[k]) * rng.normal(); xiNorm += xi[k] * xi[k] / in.D[k]; }
            stepAlg(zero, xc, yc);    // noise-free step for (S) and (C)
            stepAlg(xi, xn, yn);      // actual step
            for (size_t k = 0; k < N; k++) { exc[k] = xc[k] - xs[k]; eyc[k] = yc[k] - ys[k]; }
            double lhs = primalNorm(exc, theta) + dualNorm(eyc);
            double rhsS = (1 - mu * thetaMin) * xP + dn - yP;
            worstStep = std::max(worstStep, (lhs - rhsS) / (rhsS + 1e-300));
            if (lhs > rhsS * (1 + 1e-9)) violS++;

            for (size_t k = 0; k < N; k++) {   // next step sizes: any sequence allowed by the safeguard
                double lo = std::max(thetaMin, theta[k] / (1 + eta)), v = theta[k];
                double u = rng.uni();
                if (pattern == 0) v = lo;
                else if (pattern == 1) v = u < 0.02 ? 1.0 : lo;
                else if (pattern == 2) v = u < 0.3 ? rng.uni(lo, 1.0) : (u < 0.8 ? lo : v);
                else if (pattern == 3) v = rng.uni(lo, 1.0);
                else v = (t / 20) % 2 == 0 ? 1.0 : lo;
                thetaNext[k] = clampd(v, lo, 1.0);
            }
            double vNext = lyap(exc, eyc, thetaNext);
            if (vNext > rho2 * vT * (1 + 1e-9)) violC++;
            worstRatio = std::max(worstRatio, vNext / (rho2 * vT + 1e-300));

            x = xn; y = yn;
            for (int l = 0; l < d; l++) { double s = 0; for (int i = 0; i < n; i++) s += y[(size_t)i * d + l]; worstSum = std::max(worstSum, std::fabs(s)); }
            qn = q;
            double drift = (t % 50 < 5) ? 1.0 : 0.05;
            for (auto& v : qn) v += drift * rng.normal();
            if (rng.uni() < 0.3) drawH(Hn); else Hn = H;
            if (nonquad) {
                bqn = bq;
                for (auto& v : bqn) v += 0.3 * drift * rng.normal();
                optimumNq(bqn, xsn, ysn, sol);
            } else optimum(Hn, qn, xsn, ysn);
            for (size_t k = 0; k < N; k++) { dx[k] = xsn[k] - xs[k]; dy[k] = ysn[k] - ys[k]; enx[k] = x[k] - xsn[k]; eny[k] = y[k] - ysn[k]; }
            double aNext = std::sqrt(lyap(enx, eny, thetaNext));
            double rhs = rhoBar * std::sqrt(vT) + std::sqrt(lyap(dx, dy, thetaNext)) + std::sqrt((1 + eta) * xiNorm);
            if (aNext > rhs * (1 + 1e-9)) violT++;
            tightSum += aNext / rhs;
            steps++;
            H = Hn; q = qn; xs = xsn; ys = ysn; theta = thetaNext;
            if (nonquad) bq = bqn;
        }
    }
    std::printf("%s costs: instances %d, slots per instance %d, steps checked %ld\n", nonquad ? "non-quadratic" : "quadratic", instances, T, steps);
    std::printf("rhoBar^2 range over instances: %.5f .. %.5f, largest release limit eta %.4f\n", minRho, maxRho, maxEta);
    std::printf("(S) one-step inequality:   violations %ld, worst (lhs-rhs)/rhs %.3e\n", violS, worstStep);
    std::printf("(C) contraction of V:      violations %ld, worst V_{t+1}/(rhoBar^2 V_t) %.6f\n", violC, worstRatio);
    std::printf("(T) tracking recursion:    violations %ld, mean lhs/rhs %.4f\n", violT, tightSum / steps);
    std::printf("largest |sum_i y_i| seen (conservation law): %.3e\n", worstSum);
    return 0;
}
