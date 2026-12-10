// Site files for the second real-data experiment: Beijing Multi-Site Air Quality data (UCI ML Repository, id 501;
// 12 monitoring stations, hourly, 2013-03-01 .. 2017-02-28). The 12 stations are the nodes; every station observes its
// own hourly concentrations of six pollutants and the network tracks the city-wide total (= 12 x the city mean).
//
// Protocol, fixed before any algorithm was run on these data (2026-12-09):
//   coordinates   PM2.5, PM10, SO2, NO2, CO, O3 (the six pollutant columns), raw concentrations
//   missing data  forward fill per station and pollutant (leading gaps take the first valid value)
//   blocks        4 consecutive blocks of 7200 hours (300 days) from the first hour; in every block the first
//                 2880 hours are the tuning window and the other 4320 hours the test window (the same constants
//                 as in the Azure experiment, so that exp_dol azure / oracle run unchanged)
//   weights       equal (1/12); normalization by the mean network total of the tuning window (done by exp_dol)
//   graph, methods, tuning, fine-tuning: exactly as in the Azure experiment (exp_dol azure); graph seed 4242 + block - 1
//   reported      all four blocks, test-window regret relative to PED-C tuned on the tuning window
//
// usage: tool_air_sites <folder with the PRSA_Data_*.csv files> <output prefix>     -> <prefix>_b1.csv .. <prefix>_b4.csv
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

static const int D = 6, BLOCK = 7200, BLOCKS = 4, TUNE = 2880;

int main(int argc, char** argv) {
    if (argc < 3) { std::printf("usage: tool_air_sites <folder> <output prefix>\n"); return 1; }
    std::vector<std::string> files;
    for (auto& e : std::filesystem::directory_iterator(argv[1])) {
        std::string name = e.path().filename().string();
        if (name.rfind("PRSA_Data_", 0) == 0 && name.size() > 4 && name.substr(name.size() - 4) == ".csv") files.push_back(e.path().string());
    }
    std::sort(files.begin(), files.end());
    int n = (int)files.size();
    if (n == 0) { std::printf("no PRSA_Data_*.csv in %s\n", argv[1]); return 1; }
    std::vector<std::vector<double>> val(n);   // per station: hours x D
    long long missing[D] = {0, 0, 0, 0, 0, 0};
    size_t T = 0;
    for (int i = 0; i < n; i++) {
        std::ifstream f(files[i]);
        std::string line;
        std::getline(f, line);
        while (std::getline(f, line)) {
            std::vector<std::string> fld;
            size_t p = 0;
            while (p <= line.size()) {
                size_t e = line.find(',', p);
                if (e == std::string::npos) e = line.size();
                fld.push_back(line.substr(p, e - p));
                p = e + 1;
            }
            if (fld.size() < 11) continue;
            for (int l = 0; l < D; l++) {
                const std::string& s = fld[5 + l];
                if (s == "NA" || s.empty()) { val[i].push_back(std::nan("")); missing[l]++; }
                else val[i].push_back(std::atof(s.c_str()));
            }
        }
        size_t hours = val[i].size() / D;
        if (i == 0) T = hours;
        else if (hours != T) { std::printf("%s has %zu hours, expected %zu\n", files[i].c_str(), hours, T); return 1; }
        for (int l = 0; l < D; l++) {   // forward fill; leading gaps take the first valid value
            double first = std::nan("");
            for (size_t t = 0; t < T && std::isnan(first); t++) first = val[i][t * D + l];
            double last = first;
            for (size_t t = 0; t < T; t++) {
                double& v = val[i][t * D + l];
                if (std::isnan(v)) v = last; else last = v;
            }
        }
    }
    std::printf("stations %d, hours %zu, missing values per pollutant (all stations): PM2.5 %lld, PM10 %lld, SO2 %lld, NO2 %lld, CO %lld, O3 %lld (of %zu each)\n",
                n, T, missing[0], missing[1], missing[2], missing[3], missing[4], missing[5], T * n);
    if (T < (size_t)BLOCK * BLOCKS) { std::printf("not enough hours\n"); return 1; }
    for (int b = 0; b < BLOCKS; b++) {
        std::string out = std::string(argv[2]) + "_b" + std::to_string(b + 1) + ".csv";
        FILE* o = std::fopen(out.c_str(), "w");
        if (!o) { std::printf("cannot write %s\n", out.c_str()); return 1; }
        std::fprintf(o, "# nominal shares:");
        for (int i = 0; i < n; i++) std::fprintf(o, " %.6f", 1.0 / n);
        std::fprintf(o, "\nhour,site,pm25,pm10,so2,no2,co,o3\n");
        double mean[D] = {0, 0, 0, 0, 0, 0}, chg[D] = {0, 0, 0, 0, 0, 0};
        std::vector<double> prev(D, 0.0);
        for (int t = 0; t < BLOCK; t++) {
            size_t h = (size_t)b * BLOCK + t;
            std::vector<double> tot(D, 0.0);
            for (int i = 0; i < n; i++) {
                std::fprintf(o, "%d,%d", t, i);
                for (int l = 0; l < D; l++) { std::fprintf(o, ",%g", val[i][h * D + l]); tot[l] += val[i][h * D + l]; }
                std::fprintf(o, "\n");
            }
            for (int l = 0; l < D; l++) {
                mean[l] += tot[l] / BLOCK;
                if (t > 0) chg[l] += (tot[l] - prev[l]) * (tot[l] - prev[l]) / (BLOCK - 1);
                prev[l] = tot[l];
            }
        }
        std::fclose(o);
        std::printf("block %d (hours %d..%d) -> %s; city mean per pollutant:", b + 1, b * BLOCK, (b + 1) * BLOCK - 1, out.c_str());
        for (int l = 0; l < D; l++) std::printf(" %.1f", mean[l] / n);
        std::printf("; relative std of the hourly change of the total:");
        for (int l = 0; l < D; l++) std::printf(" %.3f", std::sqrt(chg[l]) / mean[l]);
        std::printf("\n");
    }
    (void)TUNE;
    return 0;
}
