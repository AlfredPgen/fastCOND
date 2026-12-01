// fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix from fastLD (or LDstore v2).
#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <new>
#include <set>
#include <omp.h>
#ifdef _WIN32
#include <direct.h>
#define GETCWD _getcwd
#else
#include <unistd.h>
#define GETCWD getcwd
#endif

#include "cojo.hpp"

#define TOOL_NAME "fastCOND"
#define TOOL_VERSION "0.6.1"
#define TOOL_TITLE "conditional and joint analysis of GWAS summary statistics with an LD matrix"

// The help as {flag, text} rows: an empty flag continues the text, and a null flag prints the text as it is.
static const char* const HELP[][2] = {
    {nullptr, TOOL_NAME " " TOOL_VERSION ": " TOOL_TITLE "."},
    {nullptr, ""},
    {nullptr, "  " TOOL_NAME " --cojo-file SUMSTATS --ld LD [--ld-z Z] (--cojo-slct | --cojo-cond SNPLIST | --cojo-joint) --out PREFIX"},
    {nullptr, ""},
    {"--cojo-file F", "summary statistics with a header: SNP EA REF EA_FREQ BETA SE P N (as effgwas writes them) or"},
    {"", "SNP A1 A2 freq b se p N (.ma); EA (A1) is the effect allele; INFO is used when present, other"},
    {"", "columns are ignored; plain or gzipped, and a genome-wide file will do (only the SNPs of the LD"},
    {"", "matrix are kept). The SEs of any program will do: each SNP's information comes from its SE,"},
    {"", "read as a score test's (REGENIE, BOLT-LMM, SAIGE, effgwas) or an ordinary regression's (PLINK,"},
    {"", "LDAK), whichever the SNPs that explain >= 2% show"},
    {"--ld F", "the LD matrix of the region: fastLD's text matrix (plain or .gz; needs --ld-z) or a BCOR file;"},
    {"", "the sign of r refers to the Z file's allele2, as fastLD and LDstore v2 write it"},
    {"--ld-z F", "the Z file the text matrix was made from (rsid chromosome position allele1 allele2)"},
    {"--ld-n N", "people in the LD sample (BCOR files carry it); a joint model may not have more SNPs"},
    {"--ld-freq F", "the LD sample's allele frequencies (rsid allele1 allele2 allele2_freq; or that column in the"},
    {"", "Z file): SNPs whose frequency differs from the GWAS's by more than --diff-freq (default 0.2)"},
    {"", "are dropped, and monomorphic ones; the SNP variances come from these frequencies (allele2_var:"},
    {"", "the dosage variance, as fastLD --write-freq writes it), and each SNP's info score (info,"},
    {"", "fastLD 1.2.0) is reported as INFO_LD in every output"},
    {"--ld-in-memory", "BCOR: hold the whole triangle (faster when many rows are needed; by default rows are read"},
    {"", "when needed)"},
    {"--ld-ridge L", "off-diagonal r x 1 / (1 + L): for an LD panel that is not the GWAS sample itself"},
    {nullptr, ""},
    {"--cojo-slct", "stepwise selection of the independent signals: .joint.tsv, .cond.tsv (conditional),"},
    {"", ".joint_ld.tsv"},
    {"--cojo-stepwise", "stepwise selection (the default of --cojo-slct)"},
    {"--cojo-forward", "forward selection only"},
    {"--cojo-backward", "backward elimination, from all SNPs or those of --extract F"},
    {"--cojo-top-SNPs N", "select at most N SNPs, with a p cut-off of 0.5 (as GCTA)"},
    {"--cojo-cond F", "conditional analysis given the SNPs listed in F: .given.tsv, .cond.tsv"},
    {"--cojo-joint", "joint analysis of all SNPs (or of --extract F): .joint.tsv, .joint_ld.tsv"},
    {"--cojo-p P", "p cut-off of the selection (default 5e-8)"},
    {"--cojo-collinear R", "largest R^2 of any selected SNP with the others (default 0.9)"},
    {"--cojo-wind KB", "LD beyond it, and between chromosomes, taken as 0 (default 10000)"},
    {"--cojo-gc [VAL]", "genomic control (VAL, or the median chi-square / 0.455)"},
    {"--restrict-output-pC P", "only conditional rows with pC below P"},
    {"--gcta-compatible", "GCTA's rules: every SE read as an ordinary regression's, the phenotypic variance from all SNPs;"},
    {"", "the next SNP is the one with the smallest p; conditional SEs as if the SNP were unlinked to the"},
    {"", "selected ones (conservative). Default: the kind of SE detected, the phenotypic variance from the"},
    {"", "SNPs without association, the largest z^2 (which breaks no ties when p underflows), and the"},
    {"", "joint-model effect of the SNP beside the selected ones with its exact SE (--cojo-exact keeps"},
    {"", "these SEs with --gcta-compatible)"},
    {"--cojo-residual-ve", "the residual variance after the selected SNPs, not the phenotypic variance (matters where they"},
    {"", "explain much, as at a strong pQTL; for an LD matrix of the GWAS's own people); each selected"},
    {"", "SNP is tested against the residual variance without it, so one signal keeps its marginal SE"},
    {"--algo fast|gcta", "fast (default), or the matrices rebuilt and inverted at every step (for timing); the"},
    {"", "same results"},
    {nullptr, ""},
    {nullptr, "  more per signal (with --cojo-slct or --cojo-joint; OUT.signals.tsv always: each signal's joint effect and the"},
    {nullptr, "  variance lost without it; the log: the variance all signals explain jointly):"},
    {"--cojo-signal-cond", "per signal, every SNP conditioned on the other signals (exact joint-model effects and SEs):"},
    {"", "OUT.signal1.tsv, ... (coloc and MR inputs)"},
    {"--cojo-cs", "per signal, posterior probabilities (Wakefield Bayes factors of those conditional effects) and a"},
    {"", "credible set: OUT.cs.tsv, with each SNP's r2 and partial r2 (given the other signals) with the"},
    {"", "signal SNP; in OUT.signals.tsv, the largest r2 with another set (MAX_R2_CS);"},
    {"", "--cs-prior-sd 0.15 (phenotype SDs), --cs-coverage 0.95, --cs-min-r2 0.1 (a set takes only"},
    {"", "SNPs with at least this r2 with its signal SNP, given the other signals; 0: every SNP)"},
    {"--ld-check", "each SNP's z against the z its neighbours and the LD predict (OUT.ldcheck.tsv): finds allele"},
    {"", "flips and a mismatched LD panel; reads the whole matrix; --ld-check-lambda 0.1"},
    {"--plot [svg|png]", "the region over position (OUT.plot.svg, or OUT.plot.png at 150 dpi): the GWAS, the results"},
    {"", "conditional on the signals, and with --cojo-cs the credible sets; colour: r2 with the"},
    {"", "signal SNPs"},
    {nullptr, ""},
    {"--threads N", "threads (default 1)"},
    {"--out PREFIX", "the output files' prefix (required); the log is PREFIX.log, and the result files an"},
    {"", "earlier run left under this prefix are removed first"},
};

static void print_help() {
    for (const auto& r : HELP) {
        if (!r[0]) puts(r[1]);
        else if (strlen(r[0]) > 18) printf("  %s\n%22s%s\n", r[0], "", r[1]);
        else printf("  %-20s%s\n", r[0], r[1]);
    }
}

static string quote(const string& s) {
    if (!s.empty() && s.find_first_of(" '\"$#;&|") == string::npos) return s;
    return "\"" + s + "\"";
}

// Prints the banner: the tool, when, where and how it was run, and the command with one option per row.
static void banner(int argc, char** argv, int threads) {
    const string bar(LOG_BAR, '=');
    log_line(bar);
    log_line(TOOL_NAME " " TOOL_VERSION);
    log_line(bar);
    char wd[4096];
    log_line("Started     " + now_text());
    log_line("Host        " + host_name());
    log_line("Threads     " + std::to_string(threads));
    log_line(string("Directory   ") + (GETCWD(wd, sizeof wd) ? wd : "unknown"));
    log_line("Command     " TOOL_NAME);
    for (int i = 1; i < argc;) {
        string l = "              " + quote(argv[i++]);
        for (; i < argc && strncmp(argv[i], "--", 2) != 0; i++) l += " " + quote(argv[i]);
        log_line(l);
    }
}

static const char* const RESULT_EXT[] = {".joint.tsv", ".joint_ld.tsv", ".cond.tsv", ".given.tsv", ".signals.tsv", ".cs.tsv", ".ldcheck.tsv", ".badsnps.tsv",
                                         ".freq_badsnps.tsv", ".plot.svg", ".plot.png", ".log"};
// Tells whether a path is one of the files a run with this prefix writes.
static bool is_result_name(const string& out, const string& path) {
    for (const char* e : RESULT_EXT)
        if (path == out + e) return true;
    const string pre = out + ".signal";
    if (path.size() <= pre.size() + 4 || path.compare(0, pre.size(), pre) != 0 || path.compare(path.size() - 4, 4, ".tsv") != 0) return false;
    return path.find_first_not_of("0123456789", pre.size()) == path.size() - 4;
}
// Removes the result files that an earlier run left under this prefix, so that none is taken for this run's.
static long long remove_old_outputs(const string& out) {
    long long n = 0;
    for (const char* e : RESULT_EXT)
        if (strcmp(e, ".log") != 0) n += remove((out + e).c_str()) == 0;
    for (int k = 1; remove((out + ".signal" + std::to_string(k) + ".tsv").c_str()) == 0; k++) n++;
    return n;
}

static int run(int argc, char** argv) {
    if (argc < 2 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) { print_help(); return 0; }
    if (!strcmp(argv[1], "--version")) { puts(TOOL_NAME " " TOOL_VERSION); return 0; }
    static const std::set<string> FLAGS = {"--cojo-slct", "--cojo-stepwise", "--cojo-forward", "--cojo-backward", "--cojo-joint", "--gcta-compatible", "--ld-in-memory",
                                           "--cojo-exact", "--cojo-residual-ve", "--cojo-signal-cond", "--cojo-cs", "--ld-check"};
    std::map<string, string> kv;
    std::set<string> fl;
    for (int i = 1; i < argc; i++) {
        const string k = argv[i];
        if (k.rfind("--", 0) != 0) die("unexpected '" + k + "' (options start with --)");
        if (FLAGS.count(k)) { fl.insert(k); continue; }
        if (k == "--cojo-gc" || k == "--plot") {
            fl.insert(k);
            if (i + 1 < argc && strncmp(argv[i + 1], "--", 2) != 0) kv[k] = argv[++i];
            continue;
        }
        if (i + 1 >= argc) die(k + " needs a value");
        kv[k] = argv[++i];
    }
    auto take = [&](const string& k) { auto it = kv.find(k); if (it == kv.end()) return string(); string v = it->second; kv.erase(it); return v; };
    auto num = [&](const string& k, double def) {
        const string v = take(k);
        double x = def;
        if (!v.empty() && (!to_double(v.data(), v.data() + v.size(), x) || !std::isfinite(x))) die(k + " needs a number, not '" + v + "'");
        return x;
    };
    CojoArgs a;
    a.out = take("--out");
    if (a.out.empty()) die("--out is required");
    const int threads = std::max(1, (int)num("--threads", 1));
    const string ma_path = take("--cojo-file"), ld_path = take("--ld"), z_path = take("--ld-z");
    a.cond = take("--cojo-cond");
    a.extract = take("--extract");
    if (ma_path.empty() || ld_path.empty()) die("--cojo-file and --ld are required");
    a.slct = fl.count("--cojo-slct") || fl.count("--cojo-stepwise") || fl.count("--cojo-forward") || fl.count("--cojo-backward") || kv.count("--cojo-top-SNPs");
    a.joint = fl.count("--cojo-joint") > 0;
    if (fl.count("--cojo-forward")) a.alg = 1;
    if (fl.count("--cojo-backward")) a.alg = 2;
    if ((int)a.slct + (int)a.joint + (int)!a.cond.empty() != 1) die("give one of --cojo-slct, --cojo-cond F, --cojo-joint");
    if (!a.extract.empty() && !a.joint && a.alg != 2) die("--extract goes with --cojo-joint or --cojo-backward");
    a.p_cutoff = num("--cojo-p", 5e-8);
    if (!(a.p_cutoff > 0 && a.p_cutoff <= 0.05)) die("--cojo-p must be in (0, 0.05]");
    a.collinear = num("--cojo-collinear", 0.9);
    if (a.collinear < 0.01 || a.collinear > 0.99) die("--cojo-collinear must be between 0.01 and 0.99");
    const double wind_kb = num("--cojo-wind", 10000);
    if (!(wind_kb > 0)) die("--cojo-wind must be above 0");
    a.wind = (long long)(std::min(wind_kb, 1e12) * 1000);
    a.top = (long long)num("--cojo-top-SNPs", -1);
    if (a.top != -1 && a.top < 1) die("--cojo-top-SNPs must be 1 or more");
    a.out_pc = num("--restrict-output-pC", -1);
    a.gc = fl.count("--cojo-gc") > 0;
    if (kv.count("--cojo-gc")) {
        a.gc_val = num("--cojo-gc", -1);
        if (!(a.gc_val > 0)) die("--cojo-gc takes a value above 0, or none");
    }
    a.by_p = fl.count("--gcta-compatible") > 0;
    a.exact = !a.by_p || fl.count("--cojo-exact") > 0;
    a.residual_ve = fl.count("--cojo-residual-ve") > 0;
    a.ld_ridge = num("--ld-ridge", 0);
    if (a.ld_ridge < 0) die("--ld-ridge must be 0 or more");
    a.signal_cond = fl.count("--cojo-signal-cond") > 0;
    a.cs = fl.count("--cojo-cs") > 0;
    if ((a.signal_cond || a.cs) && !a.cond.empty()) die("--cojo-signal-cond and --cojo-cs go with --cojo-slct or --cojo-joint");
    a.cs_prior_sd = num("--cs-prior-sd", 0.15);
    a.cs_coverage = num("--cs-coverage", 0.95);
    if (!(a.cs_prior_sd > 0) || !(a.cs_coverage > 0 && a.cs_coverage < 1)) die("--cs-prior-sd must be above 0 and --cs-coverage between 0 and 1");
    a.cs_min_r2 = num("--cs-min-r2", 0.1);
    if (!(a.cs_min_r2 >= 0 && a.cs_min_r2 < 1)) die("--cs-min-r2 must be at least 0 and below 1");
    a.ld_check = fl.count("--ld-check") > 0;
    a.ld_check_lambda = num("--ld-check-lambda", 0.1);
    if (a.ld_check_lambda < 0) die("--ld-check-lambda must be 0 or more");
    if (fl.count("--plot")) {
        const string f = take("--plot");
        if (f.empty() || f == "svg") a.plot = 1;
        else if (f == "png") a.plot = 2;
        else die("--plot takes svg (the default) or png");
    }
    const double diff_freq = num("--diff-freq", 0.2);
    if (diff_freq < 0) die("--diff-freq must be 0 or more");
    const string freq_path = take("--ld-freq");
    const string algo = take("--algo");
    if (!algo.empty() && algo != "fast" && algo != "gcta") die("--algo must be fast or gcta");
    a.gcta_algo = algo == "gcta";
    long long ld_n = (long long)num("--ld-n", 0);
    if (ld_n < 0) die("--ld-n must be 0 or more");
    if (!kv.empty()) die("unknown option " + kv.begin()->first);
    for (const string& in : {ma_path, ld_path, z_path, freq_path, a.cond, a.extract})
        if (is_result_name(a.out, in)) die("--out " + a.out + " would overwrite the input " + in + ": choose another prefix");

    omp_set_num_threads(threads);
    log_open(a.out + ".log");
    banner(argc, argv, threads);
    const long long n_old = remove_old_outputs(a.out);

    // The LD file's SNP list comes first: only its SNPs are kept from the summary statistics.
    LdInfo li;
    std::unique_ptr<NameIndex> names;
    {
        Tic t(ST_READ_LDSNPS);
        FILE* f = fopen(ld_path.c_str(), "rb");
        if (!f) die("cannot open " + ld_path);
        char magic[8] = {0};
        const size_t got = fread(magic, 1, 7, f);
        fclose(f);
        if (got == 7 && !memcmp(magic, "bcor1.1", 7)) li = read_bcor_header(ld_path);
        else {
            if (z_path.empty()) die("--ld " + ld_path + " is a text matrix: give its Z file with --ld-z");
            li = read_z_file(z_path, ld_path);
        }
        if (!ld_n) ld_n = li.n_samples;
        names.reset(new NameIndex(li.snps, li.bcor ? ld_path : z_path));
        if (!freq_path.empty()) read_ld_freq(freq_path, li, *names);
    }
    MaFile ma;
    { Tic t(ST_READ_SUMSTATS); ma = read_ma(ma_path, li, *names, a.by_p || (a.gc && !(a.gc_val > 0))); }
    names.reset();
    MatchCounts mc;
    Snps s;
    { Tic t(ST_MATCH); s = match_snps(ma, li, a.out, diff_freq, mc); }
    std::unique_ptr<LdRows> ld;
    if (s.size() > 0) { Tic t(ST_LD_OPEN); ld = open_ld(li, s, fl.count("--ld-in-memory") > 0); }
    const long long n_ld = (long long)li.snps.size();
    vector<LdSnp>().swap(li.snps);
    vector<MaRow>().swap(ma.rows);

    log_section("Input");
    log_row("Summary statistics", ma_path);
    log_row("LD matrix", ld_path);
    log_row("LD matrix format", ld ? ld->describe() : string(li.bcor ? "BCOR" : "text"));
    log_row("SNPs in the LD matrix", fmt_int(n_ld));
    if (!li.bcor) log_row("LD SNP list (row order)", z_path);
    if (!freq_path.empty()) log_row("LD sample frequencies", freq_path);
    else if (li.has_freq) log_row("LD sample frequencies", "allele2_freq column of " + z_path);
    if (ld_n > 0) log_row("LD sample size", fmt_int(ld_n));

    log_section(string("SNP matching (by name, both alleles") + (ma.has_pos ? ", chromosome and position)" : ")"));
    log_row("Summary statistics lines", fmt_int(ma.lines));
    log_row("Not in the LD matrix", fmt_int(ma.absent));
    log_row("Missing or invalid values", fmt_int(ma.skipped_na));
    log_row("Repeated SNP (first line kept)", fmt_int(ma.dup));
    log_row("Alleles differ", fmt_int(mc.bad_alleles));
    log_row("Position differs", ma.has_pos ? fmt_int(mc.bad_pos) : string("not checked (no CHR and BP columns)"));
    if (li.has_freq) {
        log_row("Frequency differs by > " + fmt_g(diff_freq, 3), fmt_int(mc.bad_freq));
        log_row("Monomorphic in the LD sample", fmt_int(mc.mono));
    } else
        log_row("Frequency check", "not done (no LD sample frequencies: --ld-freq)");
    log_row("Analysed", fmt_int((long long)s.size()));
    log_row("Effect allele = LD allele1", fmt_int(mc.flipped) + " (sign of r flipped)");
    if (s.size() == 0) die("no SNP is in both the summary statistics and the LD matrix");

    run_cojo(a, ma, s, *ld, ld_n);

    add_output("Log", a.out + ".log");
    log_section("Output files");
    for (auto& o : outputs()) log_row(o.first, o.second);
    if (n_old) log_row("Removed first", fmt_int(n_old) + " result file" + (n_old == 1 ? "" : "s") + " of an earlier run with this prefix");

    log_section("Time and memory");
    char b[256];
    snprintf(b, sizeof b, "  %-*s%-12s%s", LABEL_WIDTH, "Stage", "Time", "Memory rise");
    log_line(b);
    double sum = 0;
    for (int k = 0; k < ST_N; k++) {
        if (g_stage_time[k] <= 0) continue;
        sum += g_stage_time[k];
        const string rise = g_stage_rise[k] * 1024.0 >= 0.5 ? "+" + fmt_bytes(g_stage_rise[k] * 1073741824.0) : string();
        snprintf(b, sizeof b, "  %-*s%-12s%s", LABEL_WIDTH, STAGE_NAMES[k], fmt_ms(g_stage_time[k]).c_str(), rise.c_str());
        log_line(b);
    }
    snprintf(b, sizeof b, "  %-*s%s", LABEL_WIDTH, "Other", fmt_ms(std::max(0.0, secs(g_start) - sum)).c_str());
    log_line(b);
    log_end(true);
    return 0;
}

int main(int argc, char** argv) {
    try {
        return run(argc, argv);
    } catch (const std::bad_alloc&) {
        die("out of memory");
    } catch (const std::exception& e) {
        die(string("unexpected error: ") + e.what());
    }
}
