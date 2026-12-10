// Trajectory file for the tracking experiment on real GPS tracks: Geolife Trajectories 1.3 (Microsoft Research Asia,
// 182 users, 2007-2012). The latent target of an instance is the real 2-D position of one person; sensing, noise and
// network are simulated as in the synthetic main family (real motion, simulated sensing).
//
// Protocol, fixed before any algorithm was run on these data (2026-12-10):
//   window      per .plt file the first run of fixes without a gap above 30 s that lasts at least T slots of 5 s
//               (T = 1200, i.e. 100 min); positions are interpolated linearly at the slot times and expressed in
//               metres east / north of the first sample
//   rejected    windows with a 5-s step above 250 m (GPS glitches, planes, fast trains) or a path length below 100 m
//   per user    at most 3 windows (files in name order = time order); if fewer than 164 windows result: 5, then 10,
//               then T = 600
//   split       users in a fixed pseudo-random order; whole users go to the test set until it has 100 windows, then
//               to the fine-tuning set (40), then to the validation set (24): no user is in two sets
//   instance    exp_dol gps: main synthetic family with d = 2 and m = 12 rows per node, latent path = position / S,
//               S = 10 m per normalized unit (3 m and 30 m as declared variants); PED-C and PED-H tuned on the
//               fine-tuning set, L-PED zero-shot and fine-tuned (150 generations), scalar-step baselines with the
//               best step per instance; test-set regret relative to PED-C
//   reported    all three scales, whatever the outcome
//
// usage: tool_geolife <...\Geolife Trajectories 1.3\Data> <output file> [T] [windows per user]
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <random>
#include <string>
#include <vector>

static const double GAP = 30, SLOT = 5, MAXSTEP = 250, MINPATH = 100;
static const int NTEST = 100, NFT = 40, NVAL = 24;

struct Window {
    std::string user, file;
    std::vector<double> xy;   // T pairs (east, north) in metres
    double path = 0, still = 0;
};

// 0 = no gap-free run of T slots, 1 = accepted, 2 = step above MAXSTEP, 3 = path below MINPATH
static int firstWindow(const std::string& path, int T, Window& w) {
    std::ifstream f(path);
    std::string line;
    for (int k = 0; k < 6; k++) std::getline(f, line);
    std::vector<double> ts, la, lo;
    while (std::getline(f, line)) {
        double lat, lon, zero, alt, days;
        if (std::sscanf(line.c_str(), "%lf,%lf,%lf,%lf,%lf", &lat, &lon, &zero, &alt, &days) != 5) continue;
        if (std::fabs(lat) > 90 || std::fabs(lon) > 180) continue;
        double t = days * 86400.0;
        if (!ts.empty() && t <= ts.back()) continue;
        ts.push_back(t); la.push_back(lat); lo.push_back(lon);
    }
    const double PI = 3.14159265358979323846, M = 6371000.0 * PI / 180, span = (T - 1) * SLOT;
    size_t a = 0, n = ts.size();
    for (size_t k = 1; k <= n; k++) {
        if (k < n && ts[k] - ts[k - 1] <= GAP) continue;
        if (ts[k - 1] - ts[a] < span) { a = k; continue; }
        double c = std::cos(la[a] * PI / 180);
        w.xy.resize((size_t)2 * T);
        size_t j = a;
        int still = 0;
        for (int s = 0; s < T; s++) {
            double t = ts[a] + s * SLOT;
            while (j + 1 < k && ts[j + 1] <= t) j++;
            double lat = la[j], lon = lo[j];
            if (j + 1 < k) {
                double fr = (t - ts[j]) / (ts[j + 1] - ts[j]);
                lat += fr * (la[j + 1] - la[j]); lon += fr * (lo[j + 1] - lo[j]);
            }
            w.xy[(size_t)2 * s] = (lon - lo[a]) * c * M;
            w.xy[(size_t)2 * s + 1] = (lat - la[a]) * M;
            if (s > 0) {
                double step = std::hypot(w.xy[(size_t)2 * s] - w.xy[(size_t)2 * s - 2], w.xy[(size_t)2 * s + 1] - w.xy[(size_t)2 * s - 1]);
                if (step > MAXSTEP) return 2;
                w.path += step;
                if (step < 2.5) still++;
            }
        }
        w.still = still / (double)(T - 1);
        return w.path < MINPATH ? 3 : 1;
    }
    return 0;
}

static double median(std::vector<double> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

int main(int argc, char** argv) {
    if (argc < 3) { std::printf("usage: tool_geolife <Data folder> <output file> [T] [windows per user]\n"); return 1; }
    int T = argc > 3 ? std::atoi(argv[3]) : 1200, cap = argc > 4 ? std::atoi(argv[4]) : 3;
    std::vector<std::string> users;
    for (auto& e : std::filesystem::directory_iterator(argv[1])) if (e.is_directory()) users.push_back(e.path().filename().string());
    std::sort(users.begin(), users.end());
    int U = (int)users.size();
    std::vector<std::vector<Window>> per(U);
    std::vector<int> read(U, 0);
    std::vector<int> codes((size_t)U * 4, 0);
#pragma omp parallel for schedule(dynamic)
    for (int u = 0; u < U; u++) {
        std::filesystem::path dir = std::filesystem::path(argv[1]) / users[u] / "Trajectory";
        if (!std::filesystem::exists(dir)) continue;
        std::vector<std::string> names;
        for (auto& e : std::filesystem::directory_iterator(dir)) if (e.path().extension() == ".plt") names.push_back(e.path().filename().string());
        std::sort(names.begin(), names.end());
        for (auto& nm : names) {
            if ((int)per[u].size() >= cap) break;
            Window w;
            int code = firstWindow((dir / nm).string(), T, w);
            read[u]++; codes[(size_t)u * 4 + code]++;
            if (code == 1) { w.user = users[u]; w.file = nm; per[u].push_back(std::move(w)); }
        }
    }
    long long files = 0, cnt[4] = {0, 0, 0, 0};
    int withWin = 0, avail = 0;
    for (int u = 0; u < U; u++) {
        files += read[u];
        for (int c = 0; c < 4; c++) cnt[c] += codes[(size_t)u * 4 + c];
        if (!per[u].empty()) { withWin++; avail += (int)per[u].size(); }
    }
    std::printf("Geolife: %d users, %lld files read (reading stops at %d windows per user); T %d slots of %g s\n", U, files, cap, T, SLOT);
    std::printf("  no gap-free run of that length %lld, accepted %lld, step above %g m %lld, path below %g m %lld\n", cnt[0], cnt[1], MAXSTEP, cnt[2], MINPATH, cnt[3]);
    std::printf("  users with at least one window %d, windows available %d (needed %d)\n", withWin, avail, NTEST + NFT + NVAL);

    std::mt19937_64 rng(20261210);
    std::vector<int> order(U);
    for (int i = 0; i < U; i++) order[i] = i;
    for (int i = U - 1; i > 0; i--) std::swap(order[i], order[rng() % (uint64_t)(i + 1)]);
    const int target[3] = {NTEST, NFT, NVAL};
    const char* setName[3] = {"test", "fine-tuning", "validation"};
    std::vector<std::pair<int, const Window*>> out;
    int set = 0, have = 0, usersIn[3] = {0, 0, 0};
    for (int u : order) {
        if (set > 2) break;
        if (per[u].empty()) continue;
        usersIn[set]++;
        for (auto& w : per[u]) if (have < target[set]) { out.push_back({set, &w}); have++; }
        if (have >= target[set]) { set++; have = 0; }
    }
    if (set <= 2) { std::printf("  NOT ENOUGH WINDOWS for the three sets (set %s has %d of %d)\n", setName[set], have, target[set]); return 2; }
    for (int s = 0; s < 3; s++) {
        std::vector<double> len, still;
        for (auto& p : out) if (p.first == s) { len.push_back(p.second->path); still.push_back(p.second->still); }
        std::sort(len.begin(), len.end());
        std::printf("  %-11s %3d windows of %2d users; path length min %.0f m, median %.0f m, max %.0f m; median share of slots moving less than 2.5 m: %.0f%%\n",
                    setName[s], (int)len.size(), usersIn[s], len.front(), median(len), len.back(), 100 * median(still));
    }
    FILE* o = std::fopen(argv[2], "w");
    if (!o) { std::printf("cannot write %s\n", argv[2]); return 1; }
    std::fprintf(o, "T %d slot %g windows %d\n", T, SLOT, (int)out.size());
    for (auto& p : out) {
        std::fprintf(o, "%d %s %s", p.first, p.second->user.c_str(), p.second->file.c_str());
        for (double v : p.second->xy) std::fprintf(o, " %.2f", v);
        std::fprintf(o, "\n");
    }
    std::fclose(o);
    std::printf("  wrote %s\n", argv[2]);
    return 0;
}
