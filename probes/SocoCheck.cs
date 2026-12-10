using System;
using System.Text;

// Feasibility probes for the SOCO line (directions A and B). 1-D actions, quadratic hitting costs.
public static class SocoCheck
{
    static double Gauss(Random r)
    {
        double u1 = 1.0 - r.NextDouble(), u2 = r.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }

    static readonly string[] FamilyName = { "noisy walk", "smooth trend", "level jumps", "iid uniform", "ramps+noisy plateaus" };

    static double[] MakeTrace(int family, int T, Random r)
    {
        var v = new double[T];
        if (family == 0) { double th = 0; for (int t = 0; t < T; t++) { th += 0.05 * Gauss(r); v[t] = th + Gauss(r); } }
        else if (family == 1) { double ph = 2 * Math.PI * r.NextDouble(); for (int t = 0; t < T; t++) v[t] = 10 * Math.Sin(2 * Math.PI * t / 100.0 + ph) - 10 * Math.Sin(ph) + 0.1 * Gauss(r); }
        else if (family == 2) { double lev = 0; for (int t = 0; t < T; t++) { if (r.NextDouble() < 0.02) lev += 5 * Gauss(r); v[t] = lev + 0.3 * Gauss(r); } }
        else if (family == 3) { for (int t = 0; t < T; t++) v[t] = -10 + 20 * r.NextDouble(); }
        else
        {
            double lev = 0; int t = 0; bool ramp = r.NextDouble() < 0.5;
            while (t < T)
            {
                int len = 60 + r.Next(80); double slope = (r.NextDouble() < 0.5 ? -1 : 1) * 0.3;
                for (int j = 0; j < len && t < T; j++, t++) { if (ramp) { lev += slope; v[t] = lev + 0.1 * Gauss(r); } else { v[t] = lev + 2.0 * Gauss(r); } }
                ramp = !ramp;
            }
        }
        return v;
    }

    // Offline optimum of sum_t a/2 (x_t - v_t)^2 + 1/2 (x_t - x_{t-1})^2 with x_{-1} = 0 (tridiagonal solve).
    static double[] Opt(double a, double[] v)
    {
        int T = v.Length; var cp = new double[T]; var dp = new double[T]; var x = new double[T];
        for (int t = 0; t < T; t++)
        {
            double b = (t < T - 1) ? a + 2 : a + 1, rhs = a * v[t];
            if (t == 0) { cp[t] = -1 / b; dp[t] = rhs / b; }
            else { double den = b + cp[t - 1]; cp[t] = -1 / den; dp[t] = (rhs + dp[t - 1]) / den; }
        }
        x[T - 1] = dp[T - 1];
        for (int t = T - 2; t >= 0; t--) x[t] = dp[t] - cp[t] * x[t + 1];
        return x;
    }

    static double Cost(double a, double[] v, double[] x)
    {
        double c = 0, xp = 0;
        for (int t = 0; t < v.Length; t++) { c += 0.5 * a * (x[t] - v[t]) * (x[t] - v[t]) + 0.5 * (x[t] - xp) * (x[t] - xp); xp = x[t]; }
        return c;
    }

    // mode 0: fixed lambda = p0. mode 1: lambda_t = p0 * exp(-p1 * consistency of recent innovations), kept below mu + lambda_{t-1}.
    static double[] Robd(double a, double[] v, int mode, double p0, double p1, double[] lamOut)
    {
        int T = v.Length; var x = new double[T]; double xp = 0, m1 = 0, m2 = 0, lamPrev = -1;
        for (int t = 0; t < T; t++)
        {
            double lam = p0;
            if (mode == 1)
            {
                double e = v[t] - xp; m1 = 0.7 * m1 + 0.3 * e; m2 = 0.7 * m2 + 0.3 * e * e;
                double cons = m2 > 1e-12 ? m1 * m1 / m2 : 0;
                lam = p0 * Math.Exp(-p1 * cons);
                if (lam < 0.02) lam = 0.02;
                if (lam > 10) lam = 10;
                if (lamPrev > 0 && lam > lamPrev + 0.9 * a) lam = lamPrev + 0.9 * a;
            }
            x[t] = (a * v[t] + lam * xp) / (a + lam);
            if (lamOut != null) lamOut[t] = lam;
            lamPrev = lam; xp = x[t];
        }
        return x;
    }

    // Draft inequality: sum(H + lam_t M) <= sum(H* + c_t M*), c_t = lam_t (a + lam_{t-1}) / (a + lam_{t-1} - lam_t), c_0 = lam_0.
    static bool CheckIneq(double a, double[] v, double[] x, double[] xs, double[] lam, out double bound)
    {
        double lhs = 0, rhs = 0, cmax = 0, lmin = 1e300, xp = 0, xsp = 0;
        for (int t = 0; t < v.Length; t++)
        {
            double H = 0.5 * a * (x[t] - v[t]) * (x[t] - v[t]), M = 0.5 * (x[t] - xp) * (x[t] - xp);
            double Hs = 0.5 * a * (xs[t] - v[t]) * (xs[t] - v[t]), Ms = 0.5 * (xs[t] - xsp) * (xs[t] - xsp);
            double c = (t == 0) ? lam[0] : lam[t] * (a + lam[t - 1]) / (a + lam[t - 1] - lam[t]);
            lhs += H + lam[t] * M; rhs += Hs + c * Ms;
            if (c > cmax) cmax = c;
            if (lam[t] < lmin) lmin = lam[t];
            xp = x[t]; xsp = xs[t];
        }
        bound = Math.Max(1, cmax) / Math.Min(1, lmin);
        return lhs <= rhs * (1 + 1e-9) + 1e-9;
    }

    public static string RunB(int seed)
    {
        var sb = new StringBuilder();
        int T = 500, nTrain = 20, nTest = 100;
        var grid = new double[60];
        for (int j = 0; j < 60; j++) grid[j] = 0.02 * Math.Pow(10 / 0.02, j / 59.0);
        double[] p1s = { -3, -2, -1, -0.5, 0.5, 1, 2, 3, 4, 6 };
        foreach (double a in new double[] { 1.0, 0.2 })
        {
            double lamStar = 2 / (1 + Math.Sqrt(1 + 4 / a));
            sb.AppendLine(string.Format("== mu = {0}: worst-case-optimal lambda* = {1:F3}, optimal CR = {2:F3}", a, lamStar, 1 / lamStar));
            for (int fam = 0; fam < 5; fam++)
            {
                var r = new Random(seed + 100 * fam);
                var train = new double[nTrain][]; var test = new double[nTest][];
                for (int i = 0; i < nTrain; i++) train[i] = MakeTrace(fam, T, r);
                for (int i = 0; i < nTest; i++) test[i] = MakeTrace(fam, T, r);
                double bestFix = lamStar, bestFixCost = double.MaxValue;
                foreach (double lam in grid)
                {
                    double c = 0; foreach (var v in train) c += Cost(a, v, Robd(a, v, 0, lam, 0, null));
                    if (c < bestFixCost) { bestFixCost = c; bestFix = lam; }
                }
                double bp0 = bestFix, bp1 = 0, bestAd = bestFixCost;
                for (int j = 0; j < 60; j += 2)
                    foreach (double p1 in p1s)
                    {
                        double c = 0; foreach (var v in train) c += Cost(a, v, Robd(a, v, 1, grid[j], p1, null));
                        if (c < bestAd) { bestAd = c; bp0 = grid[j]; bp1 = p1; }
                    }
                double cOpt = 0, cStar = 0, cFix = 0, cAd = 0, worstStar = 0, worstFix = 0, worstAd = 0, maxBoundUse = 0, lamLo = 1e300, lamHi = 0; int viol = 0;
                var lamSeq = new double[T];
                foreach (var v in test)
                {
                    var xs = Opt(a, v); double o = Cost(a, v, xs); cOpt += o;
                    double c1 = Cost(a, v, Robd(a, v, 0, lamStar, 0, null)); cStar += c1; worstStar = Math.Max(worstStar, c1 / o);
                    double c2 = Cost(a, v, Robd(a, v, 0, bestFix, 0, null)); cFix += c2; worstFix = Math.Max(worstFix, c2 / o);
                    var xa = Robd(a, v, 1, bp0, bp1, lamSeq); double c3 = Cost(a, v, xa); cAd += c3; worstAd = Math.Max(worstAd, c3 / o);
                    double bound; if (!CheckIneq(a, v, xa, xs, lamSeq, out bound)) viol++;
                    maxBoundUse = Math.Max(maxBoundUse, (c3 / o) / bound);
                    foreach (double l in lamSeq) { if (l < lamLo) lamLo = l; if (l > lamHi) lamHi = l; }
                }
                double fixBound = Math.Max(1, bestFix * (1 + bestFix / a)) / Math.Min(1, bestFix);
                sb.AppendLine(string.Format("{0,-22} cost/OPT: lambda* {1:F3} (worst {2:F2}) | best fixed lambda={3:F3}: {4:F3} (worst {5:F2}, certified CR {6:F2}), gain {7:F1}% | adaptive p0={8:F3} p1={9}: {10:F3} (worst {11:F2}), gain {12:F1}%, lambda range [{13:F3},{14:F3}], ineq violations {15}/{16}, max (ratio/bound) {17:F3}",
                    FamilyName[fam], cStar / cOpt, worstStar, bestFix, cFix / cOpt, worstFix, fixBound, 100 * (cStar - cFix) / cStar, bp0, bp1, cAd / cOpt, worstAd, 100 * (cStar - cAd) / cStar, lamLo, lamHi, viol, nTest, maxBoundUse));
            }
        }

        // Stress test of the draft inequality with random lambda sequences and two comparators (OPT, perturbed OPT).
        var rr = new Random(seed + 999); int bad = 0, total = 0; double worstUse = 0;
        for (int rep = 0; rep < 3000; rep++)
        {
            double a = Math.Exp(Math.Log(0.05) + rr.NextDouble() * Math.Log(100)); // mu in [0.05, 5]
            var v = MakeTrace(rr.Next(5), 200, rr);
            var lam = new double[200]; var x = new double[200]; double xp = 0, lp = 0.05 + 3 * rr.NextDouble();
            for (int t = 0; t < 200; t++)
            {
                double l = lp * Math.Exp(0.6 * Gauss(rr));
                if (l < 0.02) l = 0.02;
                if (l > 8) l = 8;
                if (t > 0 && l > lp + 0.95 * a) l = lp + 0.95 * a;
                if (t == 0) l = lp;
                lam[t] = l; x[t] = (a * v[t] + l * xp) / (a + l); xp = x[t]; lp = l;
            }
            var xs = Opt(a, v); double bound;
            total++; if (!CheckIneq(a, v, x, xs, lam, out bound)) bad++;
            worstUse = Math.Max(worstUse, Cost(a, v, x) / Cost(a, v, xs) / bound);
            var xs2 = (double[])xs.Clone(); double drift = 0;
            for (int t = 0; t < 200; t++) { drift += 0.3 * Gauss(rr); xs2[t] += drift; }
            total++; if (!CheckIneq(a, v, x, xs2, lam, out bound)) bad++;
        }
        sb.AppendLine(string.Format("stress test of the time-varying-lambda inequality: violations {0}/{1}; max (cost ratio / bound) vs OPT = {2:F3}", bad, total, worstUse));
        return sb.ToString();
    }

    // ACORD-style inner loop on a ring: cost versus number of per-slot communication rounds K.
    public static string RunA(int seed)
    {
        var sb = new StringBuilder();
        int N = 20, T = 100, inst = 20; double mu = 0.5, lam = 2 / (1 + Math.Sqrt(1 + 4 / mu));
        int[] Ks = { 1, 2, 3, 5, 8, 12, 20, 50 };
        double[] omegas = { 1.0, 1.3, 1.6, 1.9 };
        foreach (double beta in new double[] { 1, 10, 50 })
        {
            var cost = new double[Ks.Length, omegas.Length]; double cInf = 0; var costCold = new double[Ks.Length];
            for (int q = 0; q < inst; q++)
            {
                var r = new Random(seed + q);
                var al = new double[T, N]; var v = new double[T, N]; double com = 0;
                for (int t = 0; t < T; t++) { com += Gauss(r); for (int i = 0; i < N; i++) { al[t, i] = 0.5 + r.NextDouble(); v[t, i] = com + 2 * Gauss(r); } }
                cInf += Acord(al, v, beta, lam, 3000, 1.0, false);
                for (int a = 0; a < Ks.Length; a++)
                {
                    for (int b = 0; b < omegas.Length; b++) cost[a, b] += Acord(al, v, beta, lam, Ks[a], omegas[b], false);
                    costCold[a] += Acord(al, v, beta, lam, Ks[a], 1.0, true);
                }
            }
            sb.AppendLine(string.Format("== beta = {0} (ring N={1}, T={2}, {3} instances): extra online cost versus the converged inner loop", beta, N, T, inst));
            for (int a = 0; a < Ks.Length; a++)
            {
                var line = new StringBuilder(string.Format("K={0,-3}", Ks[a]));
                for (int b = 0; b < omegas.Length; b++) line.Append(string.Format(" | omega {0:F1}: {1,7:F2}%", omegas[b], 100 * (cost[a, b] / cInf - 1)));
                line.Append(string.Format(" | z start at 0: {0,7:F2}%", 100 * (costCold[a] / cInf - 1)));
                sb.AppendLine(line.ToString());
            }
        }
        return sb.ToString();
    }

    static double Acord(double[,] al, double[,] v, double beta, double lam, int K, double omega, bool zeroStart)
    {
        int T = al.GetLength(0), N = al.GetLength(1);
        var x = new double[N]; var xp = new double[N]; var z = new double[N]; // z[i] = edge (i, i+1)
        double total = 0;
        for (int t = 0; t < T; t++)
        {
            Array.Copy(x, xp, N);
            for (int i = 0; i < N; i++) z[i] = zeroStart ? 0 : 0.5 * (xp[i] + xp[(i + 1) % N]);
            for (int k = 0; k < K; k++)
            {
                for (int i = 0; i < N; i++)
                    x[i] = (al[t, i] * v[t, i] + lam * xp[i] + 2 * beta * (z[i] + z[(i + N - 1) % N])) / (al[t, i] + lam + 4 * beta);
                for (int i = 0; i < N; i++) { double avg = 0.5 * (x[i] + x[(i + 1) % N]); z[i] = z[i] + omega * (avg - z[i]); }
            }
            for (int i = 0; i < N; i++)
            {
                double dx = x[i] - v[t, i], ds = x[i] - xp[i], dn = x[i] - x[(i + 1) % N];
                total += 0.5 * al[t, i] * dx * dx + 0.5 * ds * ds + 0.5 * beta * dn * dn;
            }
        }
        return total;
    }
}
