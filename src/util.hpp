// fastcojo: logging, stage timers, peak memory, small text helpers.
#pragma once
#include <chrono>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using std::string;
using std::vector;

// the log goes to the screen and to OUT.log (opened once --out is known)
void log_open(const string& path);
void info(const string& s);
void warn(const string& s);
[[noreturn]] void die(const string& s);
// a heading, then one indented row per item (name, value)
void info_rows(const string& title, const vector<std::pair<string, string>>& rows);

using Clock = std::chrono::steady_clock;
inline double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// time and peak-memory rise per stage, printed at the end
enum Stage { ST_READ_SUMSTATS, ST_READ_LDSNPS, ST_MATCH, ST_LD_OPEN, ST_VP, ST_LD_ROWS, ST_COND, ST_INSERT, ST_BACKWARD, ST_JOINT, ST_WRITE, ST_N };
extern const char* STAGE_NAMES[ST_N];
extern double g_stage_time[ST_N];
extern double g_stage_rise[ST_N];
struct Tic {
    Stage k;
    Clock::time_point t0;
    double peak0;
    explicit Tic(Stage k_);
    ~Tic();
};
double peak_mem_gb();

string fmt_int(long long v);
string fmt_g(double v, int digits = 4);
string fmt_time(double s);
string fmt_bytes(double b);
string gcta_num(double v);   // as a C++ stream prints a double by default (6 significant digits), the format of GCTA's outputs
vector<string> split_ws(const string& s);
string upper(string s);
bool file_exists(const string& p);
