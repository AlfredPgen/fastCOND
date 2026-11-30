#include "util.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <omp.h>
#include <sstream>
#include <sys/stat.h>
#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#include <unistd.h>
#endif

static FILE* g_log = nullptr;
static int g_warnings = 0;
static bool g_ended = false;
static vector<std::pair<string, string>> g_outputs;
Clock::time_point g_start = Clock::now();

void log_open(const string& path) {
    g_log = fopen(path.c_str(), "w");
    if (!g_log) die("cannot write " + path);
}
void log_line(const string& s_) {
    string s = s_;
    while (!s.empty() && s.back() == ' ') s.pop_back();   // table rows with empty last columns
    fputs(s.c_str(), stdout);
    fputc('\n', stdout);
    fflush(stdout);
    if (g_log) { fputs(s.c_str(), g_log); fputc('\n', g_log); fflush(g_log); }
}
void log_section(const string& title) {
    log_line();
    log_line(title);
}
void log_row(const string& label, const string& value) {
    const size_t pad = label.size() + 2 <= (size_t)LABEL_WIDTH ? (size_t)LABEL_WIDTH - label.size() : 2;
    log_line("  " + label + string(pad, ' ') + value);
}
void warn(const string& s) {
    g_warnings++;
    log_line("WARNING: " + s);
}
void die(const string& s) {
    log_line();
    log_line("ERROR: " + s);
    if (g_log) log_end(false);
    exit(1);
}
void log_end(bool ok) {
    if (g_ended) return;
    g_ended = true;
    const string bar(LOG_BAR, '=');
    string head = ok ? "Finished OK" : "Stopped by an error";
    if (g_warnings) head += " (" + std::to_string(g_warnings) + (g_warnings == 1 ? " warning)" : " warnings)");
    log_line();
    log_line(bar);
    log_line(head + "  |  " + now_text() + "  |  run time " + fmt_time(secs(g_start)) + "  |  peak memory " +
             fmt_bytes(peak_mem_gb() * 1073741824.0));
    log_line(bar);
    if (g_log) { fclose(g_log); g_log = nullptr; }
}
void add_output(const string& what, const string& path) { g_outputs.push_back({what, path}); }
const vector<std::pair<string, string>>& outputs() { return g_outputs; }
string now_text() {
    const std::time_t t = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    char b[64];
    strftime(b, sizeof b, "%a %d %b %Y %H:%M:%S", localtime(&t));
    return b;
}
string host_name() {
    char b[256] = {0};
#ifdef _WIN32
    DWORD n = sizeof b;
    if (!GetComputerNameA(b, &n)) return "unknown";
#else
    if (gethostname(b, sizeof b - 1) != 0) return "unknown";
#endif
    return b;
}

const char* STAGE_NAMES[ST_N] = {"Read summary statistics", "Read the LD SNP list", "Match SNPs to the LD matrix",
                                 "Open the LD matrix", "Phenotypic variance and N", "Read LD rows",
                                 "Conditional statistics", "Add SNPs (collinearity checks)", "Backward elimination",
                                 "Joint analysis", "Per-signal analyses", "LD check", "Write outputs"};
double g_stage_time[ST_N] = {0};
double g_stage_rise[ST_N] = {0};
static Tic* g_top = nullptr;   // the innermost running stage (stages are timed outside parallel regions only)
Tic::Tic(Stage k_) : k(k_), t0(Clock::now()) {
    if (omp_in_parallel()) return;
    active = true;
    peak0 = peak_mem_gb();
    parent = g_top;
    if (parent) parent->acc += std::chrono::duration<double>(t0 - parent->t0).count();   // the parent pauses
    g_top = this;
}
Tic::~Tic() {
    if (!active) return;
    const Clock::time_point t = Clock::now();
    acc += std::chrono::duration<double>(t - t0).count();
    g_stage_time[k] += acc;
    const double rise = std::max(0.0, peak_mem_gb() - peak0);
    g_stage_rise[k] += std::max(0.0, rise - child_rise);
    g_top = parent;
    if (parent) { parent->t0 = t; parent->child_rise += rise; }   // the parent resumes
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
string fmt_ms(double s) {
    if (s < 0.0005) return "<1 ms";
    if (s >= 1) return fmt_time(s);
    char b[64];
    snprintf(b, sizeof b, "%.0f ms", s * 1000);
    return b;
}
string fmt_bytes(double b) {
    char o[64];
    if (b >= 1073741824.0) snprintf(o, sizeof o, "%.2f GB", b / 1073741824.0);
    else if (b >= 1048576.0) snprintf(o, sizeof o, "%.1f MB", b / 1048576.0);
    else snprintf(o, sizeof o, "%.1f KB", b / 1024.0);
    return o;
}
string gcta_num(double v) {   // a stream's default output of a double is printf's %g (6 significant digits)
    char b[32];
    snprintf(b, sizeof b, "%g", v);
    return b;
}
vector<string> split_ws(const string& s) {   // spaces, tabs and line ends (a line from fgets keeps its '\n')
    vector<string> o;
    auto ws = [](char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n'; };
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && ws(s[i])) i++;
        size_t j = i;
        while (j < s.size() && !ws(s[j])) j++;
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
