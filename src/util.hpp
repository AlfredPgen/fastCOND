// fastCOND: the log, stage timers, peak memory, small text helpers.
#pragma once
#include <chrono>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

using std::string;
using std::vector;

// The log goes to the screen and to OUT.log. A section is a blank line, its title, then rows: a label padded to a
// fixed width and a value, so that every value of the log starts in the same column.
constexpr int LOG_BAR = 100;        // width of the banner and the last line's bars
constexpr int LABEL_WIDTH = 34;     // the rows' label column
void log_open(const string& path);
void log_line(const string& s = "");
void log_section(const string& title);
void log_row(const string& label, const string& value);
void warn(const string& s);                  // "WARNING: s"; counted in the last line
[[noreturn]] void die(const string& s);      // "ERROR: s" and the last line; exit code 1
void log_end(bool ok);                       // the last line: outcome, time, run time, peak memory
void add_output(const string& what, const string& path);              // listed under "Output files" at the end
const vector<std::pair<string, string>>& outputs();
string now_text();                           // e.g. "Mon 30 Nov 2026 11:36:34"
string host_name();

using Clock = std::chrono::steady_clock;
inline double secs(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }
extern Clock::time_point g_start;            // the start of the run

// time and peak-memory rise per stage, printed at the end; a stage's time excludes the stages nested in it, so the
// stages add up to the run time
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
string fmt_time(double s);       // a run time: "0.11 s", "12.4 s", "2 min 05 s"
string fmt_ms(double s);         // a stage's time: "<1 ms", "61 ms", then as fmt_time
string fmt_bytes(double b);
string gcta_num(double v);   // as a C++ stream prints a double by default (6 significant digits), the format of GCTA's outputs
vector<string> split_ws(const string& s);
string upper(string s);
bool file_exists(const string& p);
