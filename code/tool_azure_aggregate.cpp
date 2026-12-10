// Aggregates the Azure LLM inference traces (2024, one row per request) into per-minute totals.
// usage: tool_azure_aggregate <code.csv> <conv.csv> <out.csv>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

struct Minute {
    long long req = 0, ctx = 0, gen = 0;
};

static int twoDigits(const std::string& s, size_t pos) { return (s[pos] - '0') * 10 + (s[pos + 1] - '0'); }

// minute index counted from 2024-05-10 00:00 UTC (the traces stay inside May 2024)
static bool load(const char* path, std::vector<Minute>& out, long long& rows, std::string& first, std::string& last) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::vector<char> buf(1 << 22);
    f.rdbuf()->pubsetbuf(buf.data(), (std::streamsize)buf.size());
    std::string line;
    std::getline(f, line);
    rows = 0;
    while (std::getline(f, line)) {
        if (line.size() < 20) continue;
        size_t c1 = line.find(','), c2 = line.find(',', c1 + 1);
        if (c1 == std::string::npos || c2 == std::string::npos) continue;
        int month = twoDigits(line, 5), day = twoDigits(line, 8), hour = twoDigits(line, 11), minute = twoDigits(line, 14);
        if (month != 5) continue;
        long long idx = (long long)(day - 10) * 1440 + hour * 60 + minute;
        if (idx < 0) continue;
        if ((size_t)idx >= out.size()) out.resize((size_t)idx + 1);
        Minute& m = out[(size_t)idx];
        m.req += 1;
        m.ctx += std::atoll(line.c_str() + c1 + 1);
        m.gen += std::atoll(line.c_str() + c2 + 1);
        if (rows == 0) first = line.substr(0, c1);
        last = line.substr(0, c1);
        ++rows;
    }
    return true;
}

int main(int argc, char** argv) {
    if (argc < 4) {
        std::printf("usage: tool_azure_aggregate <code.csv> <conv.csv> <out.csv>\n");
        return 1;
    }
    std::vector<Minute> code, conv;
    long long rowsCode = 0, rowsConv = 0;
    std::string f1, l1, f2, l2;
    if (!load(argv[1], code, rowsCode, f1, l1) || !load(argv[2], conv, rowsConv, f2, l2)) {
        std::printf("cannot open input\n");
        return 1;
    }
    std::printf("code: %lld requests, %s .. %s\n", rowsCode, f1.c_str(), l1.c_str());
    std::printf("conv: %lld requests, %s .. %s\n", rowsConv, f2.c_str(), l2.c_str());
    size_t n = code.size() > conv.size() ? code.size() : conv.size();
    code.resize(n);
    conv.resize(n);
    FILE* o = std::fopen(argv[3], "w");
    if (!o) return 1;
    std::fprintf(o, "minute,code_req,code_ctx,code_gen,conv_req,conv_ctx,conv_gen\n");
    for (size_t i = 0; i < n; ++i)
        std::fprintf(o, "%zu,%lld,%lld,%lld,%lld,%lld,%lld\n", i, code[i].req, code[i].ctx, code[i].gen, conv[i].req, conv[i].ctx, conv[i].gen);
    std::fclose(o);
    std::printf("wrote %zu minutes to %s\n", n, argv[3]);
    return 0;
}
