// Splits the Azure LLM inference traces (2024, one row per request) over sites by random routing and
// writes per-minute, per-site totals for the window in which both traces overlap.
//
// The public traces carry no site information. Here every request is sent to one of `sites` sites,
// independently at random. The routing shares differ by request type (code / conversation), which gives
// the sites persistently different traffic mixes; the nominal share of a site is the mean of its two shares.
//
// usage: tool_azure_sites <code.csv> <conv.csv> <out.csv> [seed=1] [slotsPerMinute=1]
// output columns: minute,site,code_req,code_ctx,code_gen,conv_req,conv_ctx,conv_gen   (first column = slot counted from the window start)
// The first output line is a comment with the nominal shares.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

static const int SITES = 10;
static const int WINDOW_START = 2880, WINDOW_END = 10080;   // minutes from 2024-05-10 00:00 UTC
static int SPM = 1;                                         // slots per minute (must divide 60)
static const double NOMINAL[SITES] = {0.22, 0.17, 0.13, 0.11, 0.09, 0.08, 0.07, 0.06, 0.04, 0.03};
static const double SPECIAL[SITES] = {1.5, 0.7, 1.2, 0.8, 1.0, 1.4, 0.6, 1.1, 0.9, 1.3};   // > 1: more code traffic than nominal

struct Cell { long long req = 0, ctx = 0, gen = 0; };

static uint64_t rngState;
static double uni() {   // splitmix64
    uint64_t z = (rngState += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    z ^= z >> 31;
    return (z >> 11) * (1.0 / 9007199254740992.0);
}
static int twoDigits(const std::string& s, size_t pos) { return (s[pos] - '0') * 10 + (s[pos + 1] - '0'); }

static bool load(const char* path, const double* cum, std::vector<Cell>& out, long long& used) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::vector<char> buf(1 << 22);
    f.rdbuf()->pubsetbuf(buf.data(), (std::streamsize)buf.size());
    std::string line;
    std::getline(f, line);
    used = 0;
    while (std::getline(f, line)) {
        if (line.size() < 20) continue;
        size_t c1 = line.find(','), c2 = line.find(',', c1 + 1);
        if (c1 == std::string::npos || c2 == std::string::npos) continue;
        int month = twoDigits(line, 5), day = twoDigits(line, 8), hour = twoDigits(line, 11), minute = twoDigits(line, 14);
        if (month != 5) continue;
        long long idx = ((long long)(day - 10) * 1440 + hour * 60 + minute) * SPM + twoDigits(line, 17) * SPM / 60;
        double u = uni();   // drawn for every request so that the routing does not depend on the window
        if (idx < (long long)WINDOW_START * SPM || idx >= (long long)WINDOW_END * SPM) continue;
        int site = 0;
        while (site < SITES - 1 && u >= cum[site]) site++;
        Cell& c = out[(size_t)(idx - (long long)WINDOW_START * SPM) * SITES + site];
        c.req += 1;
        c.ctx += std::atoll(line.c_str() + c1 + 1);
        c.gen += std::atoll(line.c_str() + c2 + 1);
        ++used;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::printf("usage: tool_azure_sites <code.csv> <conv.csv> <out.csv> [seed=1] [slotsPerMinute=1]\n");
        return 1;
    }
    uint64_t seed = argc > 4 ? (uint64_t)std::atoll(argv[4]) : 1;
    if (argc > 5) SPM = std::atoi(argv[5]);
    if (SPM < 1 || 60 % SPM != 0) { std::printf("slotsPerMinute must divide 60\n"); return 1; }
    double shareCode[SITES], shareConv[SITES], cumCode[SITES], cumConv[SITES], sc = 0, sv = 0;
    for (int i = 0; i < SITES; i++) { shareCode[i] = NOMINAL[i] * SPECIAL[i]; shareConv[i] = NOMINAL[i] / SPECIAL[i]; sc += shareCode[i]; sv += shareConv[i]; }
    double accC = 0, accV = 0;
    for (int i = 0; i < SITES; i++) {
        shareCode[i] /= sc; shareConv[i] /= sv;
        accC += shareCode[i]; accV += shareConv[i];
        cumCode[i] = accC; cumConv[i] = accV;
    }
    int T = (WINDOW_END - WINDOW_START) * SPM;
    std::vector<Cell> code((size_t)T * SITES), conv((size_t)T * SITES);
    long long usedCode = 0, usedConv = 0;
    rngState = seed * 0x100000001B3ull + 11;
    if (!load(argv[1], cumCode, code, usedCode)) { std::printf("cannot open %s\n", argv[1]); return 1; }
    rngState = seed * 0x100000001B3ull + 23;
    if (!load(argv[2], cumConv, conv, usedConv)) { std::printf("cannot open %s\n", argv[2]); return 1; }
    FILE* o = std::fopen(argv[3], "w");
    if (!o) return 1;
    std::fprintf(o, "# nominal shares:");
    for (int i = 0; i < SITES; i++) std::fprintf(o, " %.6f", 0.5 * (shareCode[i] + shareConv[i]));
    std::fprintf(o, "\nminute,site,code_req,code_ctx,code_gen,conv_req,conv_ctx,conv_gen\n");
    for (int t = 0; t < T; t++)
        for (int i = 0; i < SITES; i++) {
            const Cell& a = code[(size_t)t * SITES + i];
            const Cell& b = conv[(size_t)t * SITES + i];
            std::fprintf(o, "%d,%d,%lld,%lld,%lld,%lld,%lld,%lld\n", t, i, a.req, a.ctx, a.gen, b.req, b.ctx, b.gen);
        }
    std::fclose(o);
    std::printf("window: minutes %d..%d (%d slots, %d per minute), %d sites, seed %llu\n", WINDOW_START, WINDOW_END - 1, T, SPM, SITES, (unsigned long long)seed);
    std::printf("requests used: code %lld, conversation %lld\n", usedCode, usedConv);
    std::printf("site  code share  conv share  nominal\n");
    for (int i = 0; i < SITES; i++) std::printf("%4d  %10.4f  %10.4f  %7.4f\n", i, shareCode[i], shareConv[i], 0.5 * (shareCode[i] + shareConv[i]));
    return 0;
}
