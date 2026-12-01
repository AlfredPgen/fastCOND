// The log, stage timers, peak memory, checked file output and small text helpers.
#pragma once
#include <chrono>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using std::string;
using std::vector;

// The log goes to the screen and to OUT.log as sections of rows with the values in one column.
constexpr int LOG_BAR = 100;
constexpr int LABEL_WIDTH = 34;
void log_open(const string& path);
void log_line(const string& s = "");
void log_section(const string& title);
void log_row(const string& label, const string& value);
void warn(const string& s);
[[noreturn]] void die(const string& s);
void log_end(bool ok);
void add_output(const string& what, const string& path);
const vector<std::pair<string, string>>& outputs();
string now_text();
string host_name();

using Clock = std::chrono::steady_clock;
inline double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }
extern Clock::time_point g_start;

// Time and peak-memory rise per stage, where a stage's time excludes the stages nested in it.
enum Stage { ST_READ_SUMSTATS, ST_READ_LDSNPS, ST_MATCH, ST_LD_OPEN, ST_VP, ST_LD_ROWS, ST_COND, ST_INSERT, ST_BACKWARD,
             ST_JOINT, ST_SIGNALS, ST_LD_CHECK, ST_WRITE, ST_N };
extern const char* STAGE_NAMES[ST_N];
extern double g_stage_time[ST_N];
extern double g_stage_rise[ST_N];
struct Tic {
    Stage k;
    Clock::time_point t0;
    double acc = 0, peak0 = 0, child_rise = 0;
    Tic* parent = nullptr;
    bool active = false;
    explicit Tic(Stage k_);
    ~Tic();
};
double peak_mem_gb();

string fmt_int(long long v);
string fmt_g(double v, int digits = 4);
string fmt_time(double s);
string fmt_ms(double s);
string fmt_bytes(double b);
// Writes a number as printf's %g does (6 significant digits), the format of every output table.
string gcta_num(double v);
// Reads the whole of [p, q) as a number and returns false for anything else.
bool to_double(const char* p, const char* q, double& v);
string upper(string s);
// Writes PATH.tmp and renames it to PATH, and stops the run when the write fails.
void write_file(const string& path, const void* data, size_t n);
inline void write_file(const string& path, const string& text) { write_file(path, text.data(), text.size()); }
