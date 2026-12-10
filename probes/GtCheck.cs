using System;
using System.Text;

// Independent sanity check of the draft "Learned Step Sizes for Distributed Online Gradient Tracking".
public static class GtCheck
{
    static double[,] Ring(int n)
    {
        var W = new double[n, n];
        for (int i = 0; i < n; i++)
        {
            W[i, i] = 1.0 / 3; W[i, (i + 1) % n] = 1.0 / 3; W[i, (i + n - 1) % n] = 1.0 / 3;
        }
        return W;
    }

    static double[,] Mul(double[,] A, double[,] B)
    {
        int n = A.GetLength(0), k = A.GetLength(1), m = B.GetLength(1);
        var C = new double[n, m];
        for (int i = 0; i < n; i++)
            for (int l = 0; l < k; l++)
            {
                double a = A[i, l];
                if (a == 0) continue;
                for (int j = 0; j < m; j++) C[i, j] += a * B[l, j];
            }
        return C;
    }

    static double[] MulVec(double[,] A, double[] v)
    {
        int n = A.GetLength(0), m = A.GetLength(1);
        var r = new double[n];
        for (int i = 0; i < n; i++) { double s = 0; for (int j = 0; j < m; j++) s += A[i, j] * v[j]; r[i] = s; }
        return r;
    }

    static double Fro(double[,] M)
    {
        double s = 0;
        foreach (double v in M) s += v * v;
        return Math.Sqrt(s);
    }

    static void Scale(double[,] M, double a)
    {
        int n = M.GetLength(0), m = M.GetLength(1);
        for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) M[i, j] *= a;
    }

    // A(D) of Lemma 1 for one coordinate.
    static double[,] BuildA(double[,] W, double[] s, double[] eta)
    {
        int n = s.Length;
        var WS = new double[n, n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) WS[i, j] = W[i, j] * s[j];
        var WSW = Mul(WS, W);
        var A = new double[2 * n, 2 * n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
            {
                A[i, j] = W[i, j];
                A[i, n + j] = -W[i, j] * eta[j];
                A[n + i, j] = WSW[i, j] - WS[i, j];
                A[n + i, n + j] = W[i, j] - WSW[i, j] * eta[j];
            }
        return A;
    }

    // Spectral radius of A restricted to the orthogonal complement of nu = (-s; 1), by repeated squaring.
    static double RhoProj(double[,] A, double[] s)
    {
        int n = s.Length, m = 2 * n;
        var nu = new double[m];
        for (int i = 0; i < n; i++) { nu[i] = -s[i]; nu[n + i] = 1; }
        double nn = 0; for (int i = 0; i < m; i++) nn += nu[i] * nu[i];
        var M = new double[m, m];
        for (int i = 0; i < m; i++)
        {
            double an = 0; for (int j = 0; j < m; j++) an += A[i, j] * nu[j];
            for (int j = 0; j < m; j++) M[i, j] = A[i, j] - an * nu[j] / nn;
        }
        double f = Fro(M);
        if (f == 0) return 0;
        Scale(M, 1 / f);
        double L = Math.Log(f), pow = 1;
        for (int k = 0; k < 34; k++)
        {
            M = Mul(M, M);
            f = Fro(M);
            if (f == 0 || double.IsNaN(f) || double.IsInfinity(f)) return double.NaN;
            Scale(M, 1 / f);
            L = 2 * L + Math.Log(f);
            pow *= 2;
        }
        return Math.Exp(L / pow);
    }

    static double RhoConst(double[,] W, double[] s, double c)
    {
        var eta = new double[s.Length];
        for (int i = 0; i < eta.Length; i++) eta[i] = c;
        return RhoProj(BuildA(W, s, eta), s);
    }

    // First constant step at which the projected iteration stops being stable.
    static double StabLimit(double[,] W, double[] s, double step, double cMax)
    {
        double prev = step;
        for (double c = step; c <= cMax; c += step)
        {
            if (RhoConst(W, s, c) >= 1.0)
            {
                double lo = prev, hi = c;
                for (int it = 0; it < 18; it++)
                {
                    double mid = 0.5 * (lo + hi);
                    if (RhoConst(W, s, mid) >= 1.0) hi = mid; else lo = mid;
                }
                return 0.5 * (lo + hi);
            }
            prev = c;
        }
        return double.PositiveInfinity;
    }

    // Max over the 2^n vertices of the box of the projected spectral radius.
    static double VertexMax(double[,] W, double[] s, double lo, double hi, bool stopIfUnstable, out int argMask)
    {
        int n = s.Length;
        double best = 0; argMask = 0;
        var eta = new double[n];
        for (int mask = 0; mask < (1 << n); mask++)
        {
            for (int i = 0; i < n; i++) eta[i] = ((mask >> i) & 1) == 1 ? hi : lo;
            double r = RhoProj(BuildA(W, s, eta), s);
            if (r > best) { best = r; argMask = mask; }
            if (stopIfUnstable && r >= 1.0) return r;
        }
        return best;
    }

    static double Gauss(Random r)
    {
        double u1 = 1.0 - r.NextDouble(), u2 = r.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }

    static double[] DrawS(Random r, int n)
    {
        var s = new double[n];
        for (int i = 0; i < n; i++) s[i] = 0.01 * Math.Pow(100.0, r.NextDouble());
        return s;
    }

    // Lemma 1: simulate algorithm (3) and compare with z_{t+1} = A(D_t) z_t + b_t + w_t.
    static string CheckLemma1(Random r)
    {
        int n = 8, T = 200;
        var W = Ring(n);
        var s = DrawS(r, n);
        var delta = new double[n];
        double ssum = 0, sd = 0;
        for (int i = 0; i < n; i++) { delta[i] = Gauss(r); ssum += s[i]; sd += s[i] * delta[i]; }
        double dbar = sd / ssum;
        var theta = new double[T + 2];
        for (int t = 1; t < T + 2; t++) theta[t] = theta[t - 1] + 0.3 * Gauss(r);
        var zeta = new double[T + 2][];
        for (int t = 0; t < T + 2; t++) { zeta[t] = new double[n]; for (int i = 0; i < n; i++) zeta[t][i] = Gauss(r); }

        var x = new double[n]; var yPrev = new double[n]; var gPrev = new double[n];
        double[] zPred = null;
        double maxRecErr = 0, maxNuErr = 0, maxLeftErr = 0;
        var Ws1 = MulVec(W, s); // W S 1
        for (int t = 0; t < T; t++)
        {
            var g = new double[n]; var tmp = new double[n];
            for (int i = 0; i < n; i++) { g[i] = s[i] * (x[i] - theta[t] - delta[i]) + zeta[t][i]; tmp[i] = yPrev[i] + g[i] - gPrev[i]; }
            var y = MulVec(W, tmp);
            var z = new double[2 * n];
            double xstar = theta[t] + dbar, nuz = 0, sumz = 0;
            for (int i = 0; i < n; i++) { z[i] = x[i] - xstar; z[n + i] = y[i]; nuz += -s[i] * z[i] + y[i]; sumz += zeta[t][i]; }
            maxNuErr = Math.Max(maxNuErr, Math.Abs(nuz - sumz));
            if (zPred != null) for (int i = 0; i < 2 * n; i++) maxRecErr = Math.Max(maxRecErr, Math.Abs(z[i] - zPred[i]));

            var eta = new double[n];
            for (int i = 0; i < n; i++) eta[i] = 0.2385 + (0.954 - 0.2385) * r.NextDouble();
            var A = BuildA(W, s, eta);
            // nu^T A = nu^T for this D
            for (int j = 0; j < 2 * n; j++)
            {
                double acc = 0;
                for (int i = 0; i < n; i++) acc += -s[i] * A[i, j] + A[n + i, j];
                double nuj = j < n ? -s[j] : 1.0;
                maxLeftErr = Math.Max(maxLeftErr, Math.Abs(acc - nuj));
            }
            var Az = MulVec(A, z);
            double dlt = theta[t + 1] - theta[t];
            var dz = new double[n];
            for (int i = 0; i < n; i++) dz[i] = zeta[t + 1][i] - zeta[t][i];
            var Wdz = MulVec(W, dz);
            zPred = new double[2 * n];
            for (int i = 0; i < n; i++) { zPred[i] = Az[i] - dlt; zPred[n + i] = Az[n + i] - dlt * Ws1[i] + Wdz[i]; }

            for (int i = 0; i < n; i++) tmp[i] = x[i] - eta[i] * y[i];
            x = MulVec(W, tmp); yPrev = y; gPrev = g;
        }
        return string.Format("Lemma1: max|sim - recursion| = {0:E2}; max|nu^T A - nu^T| = {1:E2}; max|nu^T z_t - 1^T zeta_t| = {2:E2}", maxRecErr, maxLeftErr, maxNuErr);
    }

    public static string Run(int seed, int wideInstances)
    {
        var sb = new StringBuilder();
        var r = new Random(seed);
        sb.AppendLine(CheckLemma1(r));

        int n = 8; var W = Ring(n);
        double c = 0.477, lo = c / 2, hi = Math.Min(2 * c, 1.0);
        double minLim = double.PositiveInfinity, maxLim = 0, maxVertex = 0, sumLim = 0;
        int unstableBox = 0, argAllLo = 0, coords = 0;
        var lims = new double[80];
        for (int inst = 0; inst < 8; inst++)
            for (int k = 0; k < 10; k++)
            {
                var s = DrawS(r, n);
                double lim = StabLimit(W, s, 0.02, 15.0);
                lims[coords] = lim; sumLim += lim;
                minLim = Math.Min(minLim, lim); maxLim = Math.Max(maxLim, lim);
                int arg; double vm = VertexMax(W, s, lo, hi, false, out arg);
                if (vm >= 1.0) unstableBox++;
                if (arg == 0) argAllLo++;
                maxVertex = Math.Max(maxVertex, vm);
                coords++;
            }
        Array.Sort(lims);
        sb.AppendLine(string.Format("ring n=8, 80 coords: constant-step stability limit min = {0:F3}, median = {1:F3}, max = {2:F3}", minLim, lims[40], maxLim));
        sb.AppendLine(string.Format("box [{0:F4}, {1:F4}]: max over coords of max-vertex spectral radius = {2:F5}; coords with an unstable vertex = {3}/80; worst vertex is all-eta_lo in {4}/80", lo, hi, maxVertex, unstableBox, argAllLo));

        // wide box [c/2, 6c]
        double hiW = 6 * c; int badInst = 0;
        for (int inst = 0; inst < wideInstances; inst++)
        {
            bool bad = false;
            for (int k = 0; k < 10; k++)
            {
                var s = DrawS(r, n);
                if (bad) continue;
                int arg; double vm = VertexMax(W, s, lo, hiW, true, out arg);
                if (vm >= 1.0) bad = true;
            }
            if (bad) badInst++;
        }
        sb.AppendLine(string.Format("wide box [{0:F4}, {1:F4}]: instances (10 coords each) with an unstable vertex = {2}/{3}", lo, hiW, badInst, wideInstances));

        // ring n=16 constant-step limit
        int n2 = 16; var W2 = Ring(n2); double min16 = double.PositiveInfinity;
        for (int q = 0; q < 30; q++) { var s = DrawS(r, n2); min16 = Math.Min(min16, StabLimit(W2, s, 0.1, 15.0)); }
        sb.AppendLine(string.Format("ring n=16, 30 coords: constant-step stability limit min = {0:F3}", min16));
        return sb.ToString();
    }
}
