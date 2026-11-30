#include "util.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <sys/stat.h>
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

static FILE* g_log = nullptr;

void log_open(const string& path) {
    g_log = fopen(path.c_str(), "w");
    if (!g_log) die("cannot write " + path);
}
static void emit(const string& s) {
    fputs(s.c_str(), stdout);
    fputc('\n', stdout);
    fflush(stdout);
    if (g_log) { fputs(s.c_str(), g_log); fputc('\n', g_log); fflush(g_log); }
}
static string stamp() {
    using namespace std::chrono;
    const auto t = system_clock::to_time_t(system_clock::now());
    char b[16];
    strftime(b, sizeof b, "%H:%M:%S", localtime(&t));
    return string("[") + b + "] ";
}
void info(const string& s) { emit(stamp() + s); }
void warn(const string& s) { emit(stamp() + "WARNING: " + s); }
void die(const string& s) {
    emit(stamp() + "STOP: " + s);
    if (g_log) fclose(g_log);
    exit(1);
}
void info_rows(const string& title, const vector<std::pair<string, string>>& rows) {
    emit(stamp() + title);
    size_t w = 0;
    for (auto& r : rows) w = std::max(w, r.first.size());
    for (auto& r : rows) emit("           " + r.first + string(w - r.first.size() + 2, ' ') + r.second);
}

const char* STAGE_NAMES[ST_N] = {"read summary statistics", "read the LD file's SNP list", "match SNPs and alleles",
                                 "open the LD matrix (index rows, or parse it whole)", "phenotypic variance and effective N",
                                 "read LD rows", "conditional statistics",
                                 "add a SNP (matrices and collinearity)", "backward elimination", "joint analysis",
                                 "write outputs"};
double g_stage_time[ST_N] = {0};
double g_stage_rise[ST_N] = {0};
Tic::Tic(Stage k_) : k(k_), t0(Clock::now()), peak0(peak_mem_gb()) {}
Tic::~Tic() {
    g_stage_time[k] += secs(t0);
    g_stage_rise[k] += std::max(0.0, peak_mem_gb() - peak0);
}

double peak_mem_gb() {
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc;
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof pmc)) return (double)pmc.PeakWorkingSetSize / 1073741824.0;
    return 0;
#else
    struct rusage r;
    getrusage(RUSAGE_SELF, &r);
    return (double)r.ru_maxrss / 1048576.0;   // KB
#endif
}

string fmt_int(long long v) {
    string s = std::to_string(v < 0 ? -v : v), o;
    for (size_t i = 0; i < s.size(); i++) {
        if (i && (s.size() - i) % 3 == 0) o += ',';
        o += s[i];
    }
    return (v < 0 ? "-" : "") + o;
}
string fmt_g(double v, int digits) {
    if (!std::isfinite(v)) return "NA";
    char b[64];
    snprintf(b, sizeof b, "%.*g", digits, v);
    return b;
}
string fmt_time(double s) {
    char b[64];
    if (s < 60) snprintf(b, sizeof b, s < 10 ? "%.2f s" : "%.1f s", s);
    else if (s < 3600) snprintf(b, sizeof b, "%d min %02d s", (int)(s / 60), (int)s % 60);
    else snprintf(b, sizeof b, "%d h %02d min", (int)(s / 3600), ((int)s % 3600) / 60);
    return b;
}
string fmt_bytes(double b) {
    char o[64];
    if (b >= 1073741824.0) snprintf(o, sizeof o, "%.2f GB", b / 1073741824.0);
    else if (b >= 1048576.0) snprintf(o, sizeof o, "%.1f MB", b / 1048576.0);
    else snprintf(o, sizeof o, "%.1f KB", b / 1024.0);
    return o;
}
string gcta_num(double v) {
    std::ostringstream o;
    o << v;
    return o.str();
}
vector<string> split_ws(const string& s) {
    vector<string> o;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\r')) i++;
        size_t j = i;
        while (j < s.size() && s[j] != ' ' && s[j] != '\t' && s[j] != '\r') j++;
        if (j > i) o.push_back(s.substr(i, j - i));
        i = j;
    }
    return o;
}
string upper(string s) {
    for (auto& c : s) c = (char)toupper((unsigned char)c);
    return s;
}
bool file_exists(const string& p) {
    struct stat st;
    return stat(p.c_str(), &st) == 0;
}
