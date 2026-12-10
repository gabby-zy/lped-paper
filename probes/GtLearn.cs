using System;
using System.Text;

// Independent, simplified replication of the draft's Section 5.2 (learned feedback rules for ATC gradient tracking).
public static class GtLearn
{
    const int N = 8, D = 10, T = 200;

    sealed class Stream
    {
        public double[][] s = new double[N][];
        public double[][] delta = new double[N][];
        public double[][] logS = new double[N][];
        public double[][] theta = new double[T + 1][];
        public double[] sbar = new double[D];
        public double[] logSbar = new double[D];
        public double[] xoff = new double[D];
        public int seed;
    }

    static double Gauss(Random r)
    {
        double u1 = 1.0 - r.NextDouble(), u2 = r.NextDouble();
        return Math.Sqrt(-2.0 * Math.Log(u1)) * Math.Cos(2.0 * Math.PI * u2);
    }

    static double[][] New2()
    {
        var a = new double[N][];
        for (int i = 0; i < N; i++) a[i] = new double[D];
        return a;
    }

    static Stream MakeStream(int seed)
    {
        var r = new Random(seed); var st = new Stream(); st.seed = seed;
        for (int i = 0; i < N; i++)
        {
            st.s[i] = new double[D]; st.delta[i] = new double[D]; st.logS[i] = new double[D];
            for (int k = 0; k < D; k++)
            {
                st.s[i][k] = 0.01 * Math.Pow(100.0, r.NextDouble());
                st.delta[i][k] = Gauss(r);
                st.logS[i][k] = Math.Log(st.s[i][k]);
            }
        }
        for (int k = 0; k < D; k++)
        {
            double ss = 0, sd = 0;
            for (int i = 0; i < N; i++) { ss += st.s[i][k]; sd += st.s[i][k] * st.delta[i][k]; }
            st.sbar[k] = ss / N; st.logSbar[k] = Math.Log(st.sbar[k]); st.xoff[k] = sd / ss;
        }
        bool calm = true; st.theta[0] = new double[D];
        for (int t = 0; t < T; t++)
        {
            if (r.NextDouble() < 0.05) calm = !calm;
            double sd = calm ? 0.01 : 0.3;
            st.theta[t + 1] = new double[D];
            for (int k = 0; k < D; k++) st.theta[t + 1][k] = st.theta[t][k] + sd * Gauss(r);
        }
        return st;
    }

    // mode 0: constant p[0]; 1: p[0]*(1+p[1]*consistency); 2: linear rule with 7 parameters; 3: AdaGrad p[0]/sqrt(sum y^2)
    static double Simulate(Stream st, int noiseSeed, int mode, double[] p, double lo, double hi)
    {
        var r = new Random(noiseSeed);
        var x = New2(); var xn = New2(); var yPrev = New2(); var gPrev = New2(); var g = New2(); var y = New2(); var tmp = New2();
        var m1a = New2(); var m2a = New2(); var m1b = New2(); var m2b = New2(); var acc = New2();
        double reg = 0, logRatio = Math.Log(hi / lo);
        for (int t = 0; t < T; t++)
        {
            var th = st.theta[t];
            for (int i = 0; i < N; i++)
            {
                var si = st.s[i]; var di = st.delta[i]; var xi = x[i]; var gi = g[i]; var ti = tmp[i]; var ypi = yPrev[i]; var gpi = gPrev[i];
                for (int k = 0; k < D; k++)
                {
                    double gv = si[k] * (xi[k] - th[k] - di[k]) + Gauss(r);
                    gi[k] = gv; ti[k] = ypi[k] + gv - gpi[k];
                }
            }
            for (int i = 0; i < N; i++)
            {
                var a = tmp[(i + N - 1) % N]; var b = tmp[i]; var c = tmp[(i + 1) % N]; var yi = y[i];
                for (int k = 0; k < D; k++) yi[k] = (a[k] + b[k] + c[k]) / 3.0;
            }
            for (int k = 0; k < D; k++)
            {
                double xs = th[k] + st.xoff[k], q = 0;
                for (int i = 0; i < N; i++) { double e = x[i][k] - xs; q += e * e; }
                reg += st.sbar[k] * q / (2.0 * N);
            }
            for (int i = 0; i < N; i++)
            {
                var yi = y[i]; var a1 = m1a[i]; var a2 = m2a[i]; var b1 = m1b[i]; var b2 = m2b[i]; var ac = acc[i]; var ti = tmp[i]; var xi = x[i];
                double consMean = 0;
                for (int k = 0; k < D; k++)
                {
                    double yy = yi[k];
                    a1[k] = 0.5 * a1[k] + 0.5 * yy; a2[k] = 0.5 * a2[k] + 0.5 * yy * yy;
                    b1[k] = 0.9 * b1[k] + 0.1 * yy; b2[k] = 0.9 * b2[k] + 0.1 * yy * yy;
                    ac[k] += yy * yy;
                    consMean += a1[k] * a1[k] / (a2[k] + 1e-12);
                }
                consMean /= D;
                for (int k = 0; k < D; k++)
                {
                    double eta;
                    if (mode == 0) eta = p[0];
                    else
                    {
                        double consA = a1[k] * a1[k] / (a2[k] + 1e-12);
                        if (mode == 1) eta = p[0] * (1 + p[1] * consA);
                        else if (mode == 2)
                        {
                            double consB = b1[k] * b1[k] / (b2[k] + 1e-12);
                            double h = p[0] + p[1] * st.logS[i][k] + p[2] * st.logSbar[k] + p[3] * consA + p[4] * consB + p[5] * consMean + p[6] * Math.Log(b2[k] + 1e-12);
                            eta = lo * Math.Exp(logRatio / (1 + Math.Exp(-h)));
                        }
                        else eta = p[0] / Math.Sqrt(ac[k] + 1e-12);
                        if (eta < lo) eta = lo;
                        if (eta > hi) eta = hi;
                    }
                    ti[k] = xi[k] - eta * yi[k];
                }
            }
            for (int i = 0; i < N; i++)
            {
                var a = tmp[(i + N - 1) % N]; var b = tmp[i]; var c = tmp[(i + 1) % N]; var xi = xn[i];
                for (int k = 0; k < D; k++) xi[k] = (a[k] + b[k] + c[k]) / 3.0;
            }
            var sw = x; x = xn; xn = sw;
            sw = yPrev; yPrev = y; y = sw;
            sw = gPrev; gPrev = g; g = sw;
        }
        return reg;
    }

    static double Obj(Stream[] ss, int draws, int noiseBase, int mode, double[] p, double lo, double hi)
    {
        double tot = 0;
        for (int a = 0; a < ss.Length; a++)
            for (int q = 0; q < draws; q++) tot += Simulate(ss[a], noiseBase + 97 * ss[a].seed + q, mode, p, lo, hi);
        return tot / (ss.Length * draws);
    }

    static Stream[] Streams(int first, int count)
    {
        var a = new Stream[count];
        for (int i = 0; i < count; i++) a[i] = MakeStream(first + i);
        return a;
    }

    public static string Run(int esIters)
    {
        var sb = new StringBuilder();
        var train = Streams(1000, 8); var valid = Streams(2000, 8); var test = Streams(3000, 64);

        // 1. tuned constant
        double bestC = 0, bestV = double.MaxValue;
        for (double c = 0.10; c <= 1.2001; c += 0.05) { double v = Obj(train, 8, 500000, 0, new double[] { c }, 0, 0); if (v < bestV) { bestV = v; bestC = c; } }
        double c0 = bestC;
        for (double c = c0 - 0.04; c <= c0 + 0.0401; c += 0.01) { double v = Obj(train, 8, 500000, 0, new double[] { c }, 0, 0); if (v < bestV) { bestV = v; bestC = c; } }
        double lo = bestC / 2, hi = Math.Min(2 * bestC, 1.0);
        sb.AppendLine(string.Format("tuned constant c = {0:F3} (draft: 0.477); box [{1:F3}, {2:F3}]; mean training regret {3:F3}", bestC, lo, hi, bestV));

        // 2. consistency rule (2 constants)
        double[] pCons = { bestC, 0 }; double vCons = double.MaxValue;
        for (double f = 0.4; f <= 1.3001; f += 0.1)
            foreach (double kap in new double[] { 0.25, 0.5, 1, 1.5, 2, 3, 4 })
            {
                var p = new double[] { bestC * f, kap }; double v = Obj(train, 4, 600000, 1, p, lo, hi);
                if (v < vCons) { vCons = v; pCons = p; }
            }

        // 3. AdaGrad
        double[] pAda = { 1 }; double vAda = double.MaxValue;
        for (int j = 0; j < 40; j++)
        {
            var p = new double[] { 0.05 * Math.Pow(1000, j / 39.0) }; double v = Obj(train, 4, 600000, 3, p, lo, hi);
            if (v < vAda) { vAda = v; pAda = p; }
        }

        // 4. linear rule, (1+1)-ES from the tuned constant, model selection on validation streams
        double h0 = Math.Log(bestC / lo) / Math.Log(hi / lo); h0 = Math.Log(h0 / (1 - h0));
        var cur = new double[] { h0, 0, 0, 0, 0, 0, 0 }; double[] scale = { 1, 0.3, 0.3, 2, 2, 2, 0.3 };
        double curV = Obj(train, 2, 700000, 2, cur, lo, hi), sigma = 0.3;
        var bestLin = (double[])cur.Clone(); double bestVal = Obj(valid, 4, 800000, 2, cur, lo, hi);
        var rr = new Random(12345); int acc = 0;
        for (int it = 1; it <= esIters; it++)
        {
            var cand = (double[])cur.Clone();
            for (int j = 0; j < 7; j++) cand[j] += sigma * scale[j] * Gauss(rr);
            double v = Obj(train, 2, 700000, 2, cand, lo, hi);
            if (v < curV) { cur = cand; curV = v; sigma *= 1.3; acc++; } else sigma *= 0.93;
            if (sigma < 1e-4) sigma = 1e-4;
            if (it % 25 == 0)
            {
                double vv = Obj(valid, 4, 800000, 2, cur, lo, hi);
                if (vv < bestVal) { bestVal = vv; bestLin = (double[])cur.Clone(); }
            }
        }
        sb.AppendLine(string.Format("linear rule: {0} accepted steps of {1}; coefficients [bias, log s_local, log s_global, cons(0.5), cons(0.9), cons mean, log energy] = [{2}]",
            acc, esIters, string.Join(", ", Array.ConvertAll(bestLin, delegate (double z) { return z.ToString("F3"); }))));
        sb.AppendLine(string.Format("consistency rule: eta = {0:F3} * (1 + {1} * cons); AdaGrad scale = {2:F3}", pCons[0], pCons[1], pAda[0]));

        // 5. test on 64 fresh streams, 8 noise draws each, paired with the tuned constant
        string[] names = { "consistency rule (2 constants)", "linear rule (7 parameters)", "AdaGrad" };
        int[] modes = { 1, 2, 3 }; double[][] ps = { pCons, bestLin, pAda };
        var baseReg = new double[test.Length];
        for (int a = 0; a < test.Length; a++) baseReg[a] = Obj(new Stream[] { test[a] }, 8, 900000, 0, new double[] { bestC }, lo, hi);
        double meanBase = 0; foreach (double b in baseReg) meanBase += b / test.Length;
        sb.AppendLine(string.Format("test: mean regret of tuned constant = {0:F3}", meanBase));
        for (int m = 0; m < 3; m++)
        {
            double sum = 0, sum2 = 0; int better = 0;
            for (int a = 0; a < test.Length; a++)
            {
                double v = Obj(new Stream[] { test[a] }, 8, 900000, modes[m], ps[m], lo, hi);
                double red = 100 * (baseReg[a] - v) / baseReg[a];
                sum += red; sum2 += red * red; if (v < baseReg[a]) better++;
            }
            double mean = sum / test.Length, sd = Math.Sqrt(Math.Max(0, sum2 / test.Length - mean * mean)), se = sd / Math.Sqrt(test.Length);
            sb.AppendLine(string.Format("test: {0,-32} reduction vs constant = {1,6:F2}% (2 SE = {2:F2}), better on {3}/64 streams", names[m], mean, 2 * se, better));
        }
        return sb.ToString();
    }
}
