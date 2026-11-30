// fastCOND: conditional and joint analysis of GWAS summary statistics with an LD matrix from fastLD (or LDstore v2).
// The command line follows GCTA's --cojo options; --ld (and --ld-z) replace --bfile.
#include <cstring>
#include <map>
#include <set>
#include <omp.h>

#include "cojo.hpp"

#define TOOL_NAME "fastCOND"
#define TOOL_VERSION "0.1.0-dev"

static const char* HELP =
    TOOL_NAME " " TOOL_VERSION ": conditional and joint analysis of GWAS summary statistics with an LD matrix.\n"
    "\n"
    "  " TOOL_NAME " --cojo-file SUMSTATS --ld LD [--ld-z Z] (--cojo-slct | --cojo-cond SNPLIST | --cojo-joint) --out PREFIX\n"
    "\n"
    "  --cojo-file F     summary statistics with a header: SNP EA REF EA_FREQ BETA SE P N (as effgwas writes them) or\n"
    "                    SNP A1 A2 freq b se p N (GCTA's .ma); EA (A1) is the effect allele; other columns are ignored\n"
    "  --ld F            the LD matrix of the region: fastLD's text matrix (plain or .gz; needs --ld-z) or a BCOR file;\n"
    "                    the sign of r refers to the Z file's allele2, as fastLD and LDstore v2 write it\n"
    "  --ld-z F          the Z file the text matrix was made from (rsid chromosome position allele1 allele2)\n"
    "  --ld-n N          people in the LD sample (BCOR files carry it); a joint model may not have more SNPs\n"
    "  --ld-freq F       the LD sample's allele frequencies (rsid allele1 allele2 allele2_freq; or that column in the Z file):\n"
    "                    SNPs whose frequency differs from the GWAS's by more than --diff-freq (default 0.2) are dropped, as\n"
    "                    GCTA does, and monomorphic ones; the SNP variances come from them, as in GCTA\n"
    "  --ld-in-memory    BCOR: hold the whole triangle (faster when many rows are needed; by default rows are read when needed)\n"
    "  --ld-ridge L      off-diagonal r x 1 / (1 + L): for an LD panel that is not the GWAS sample itself\n"
    "\n"
    "  --cojo-slct       stepwise selection of the independent signals: .jma.cojo (joint), .cma.cojo (conditional), .ldr.cojo\n"
    "  --cojo-forward, --cojo-backward, --cojo-stepwise (the default with --cojo-slct), --cojo-top-SNPs N\n"
    "  --cojo-cond F     conditional analysis given the SNPs listed in F: .given.cojo, .cma.cojo\n"
    "  --cojo-joint      joint analysis of all SNPs (or of --extract F): .jma.cojo, .ldr.cojo\n"
    "  --cojo-p P        p cut-off of the selection (default 5e-8); --cojo-collinear R (default 0.9); --cojo-wind KB (10000)\n"
    "  --cojo-gc [VAL]   genomic control; --restrict-output-pC P: only conditional rows with pC below P\n"
    "  --gcta-compatible the next SNP is the one with the smallest p, as GCTA (default: the largest z^2, which breaks no ties\n"
    "                    when p underflows)\n"
    "  --cojo-exact      conditional effects as a joint model of the SNP and the selected ones gives them, with their exact SE\n"
    "                    (GCTA since 2017 gives the SE as if the SNP were unlinked to them: conservative)\n"
    "  --cojo-residual-ve  the residual variance after the selected SNPs, not the phenotypic variance (matters where they\n"
    "                    explain much, as at a strong pQTL)\n"
    "  --algo fast|gcta  fast (default) or GCTA's own matrix steps (for timing); the results are the same\n"
    "\n"
    "  beyond GCTA (with --cojo-slct or --cojo-joint; OUT.signals.tsv always: each signal's joint effect and the variance\n"
    "  explained, alone and by all signals jointly):\n"
    "  --cojo-signal-cond  per signal, every SNP conditioned on the other signals (exact joint-model effects and SEs):\n"
    "                    OUT.signal1.cond, ... (coloc and MR inputs)\n"
    "  --cojo-cs         per signal, posterior probabilities (Wakefield Bayes factors of those conditional effects) and a\n"
    "                    credible set: OUT.cs.tsv; --cs-prior-sd 0.15 (phenotype SDs), --cs-coverage 0.95\n"
    "  --ld-check        each SNP's z against the z its neighbours and the LD predict (OUT.ldcheck.tsv): finds allele\n"
    "                    flips and a mismatched LD panel; reads the whole matrix; --ld-check-lambda 0.1\n"
    "  --threads N, --out PREFIX (also PREFIX.log)\n";

int main(int argc, char** argv) {
    if (argc < 2 || !strcmp(argv[1], "--help") || !strcmp(argv[1], "-h")) { fputs(HELP, stdout); return 0; }
    if (!strcmp(argv[1], "--version")) { puts(TOOL_NAME " " TOOL_VERSION); return 0; }
    const auto t0 = Clock::now();
    static const std::set<string> FLAGS = {"--cojo-slct", "--cojo-stepwise", "--cojo-forward", "--cojo-backward", "--cojo-joint", "--gcta-compatible", "--ld-in-memory",
                                           "--cojo-exact", "--cojo-residual-ve", "--cojo-signal-cond", "--cojo-cs", "--ld-check"};
    std::map<string, string> kv;
    std::set<string> fl;
    for (int i = 1; i < argc; i++) {
        const string k = argv[i];
        if (k.rfind("--", 0) != 0) die("unexpected '" + k + "' (options start with --)");
        if (FLAGS.count(k)) { fl.insert(k); continue; }
        if (k == "--cojo-gc") {   // an optional value
            fl.insert(k);
            if (i + 1 < argc && strncmp(argv[i + 1], "--", 2) != 0) kv[k] = argv[++i];
            continue;
        }
        if (i + 1 >= argc) die(k + " needs a value");
        kv[k] = argv[++i];
    }
    auto take = [&](const string& k) { auto it = kv.find(k); if (it == kv.end()) return string(); string v = it->second; kv.erase(it); return v; };
    CojoArgs a;
    a.out = take("--out");
    if (a.out.empty()) die("--out is required");
    log_open(a.out + ".log");
    {
        string cmd;
        for (int i = 0; i < argc; i++) cmd += string(i ? " " : "") + argv[i];
        info(string(TOOL_NAME " " TOOL_VERSION ": ") + cmd);
    }
    const string ma_path = take("--cojo-file"), ld_path = take("--ld"), z_path = take("--ld-z");
    a.cond = take("--cojo-cond");
    a.extract = take("--extract");
    if (ma_path.empty() || ld_path.empty()) die("--cojo-file and --ld are required");
    a.slct = fl.count("--cojo-slct") || fl.count("--cojo-stepwise") || fl.count("--cojo-forward") || fl.count("--cojo-backward") || kv.count("--cojo-top-SNPs");
    a.joint = fl.count("--cojo-joint") > 0;
    if (fl.count("--cojo-forward")) a.alg = 1;
    if (fl.count("--cojo-backward")) a.alg = 2;
    if ((int)a.slct + (int)a.joint + (int)!a.cond.empty() != 1) die("give one of --cojo-slct, --cojo-cond F, --cojo-joint");
    auto num = [&](const string& k, double def) { const string v = take(k); return v.empty() ? def : atof(v.c_str()); };
    a.p_cutoff = num("--cojo-p", 5e-8);
    if (!(a.p_cutoff > 0 && a.p_cutoff <= 0.05)) die("--cojo-p must be in (0, 0.05], as GCTA");
    a.collinear = num("--cojo-collinear", 0.9);
    if (a.collinear < 0.01 || a.collinear > 0.99) die("--cojo-collinear must be between 0.01 and 0.99, as GCTA");
    a.wind = (long long)(num("--cojo-wind", 10000) * 1000);
    a.top = (long long)num("--cojo-top-SNPs", -1);
    a.out_pc = num("--restrict-output-pC", -1);
    a.gc = fl.count("--cojo-gc") > 0;
    if (kv.count("--cojo-gc")) a.gc_val = num("--cojo-gc", -1);
    a.by_p = fl.count("--gcta-compatible") > 0;
    a.exact = fl.count("--cojo-exact") > 0;
    a.residual_ve = fl.count("--cojo-residual-ve") > 0;
    a.ld_ridge = num("--ld-ridge", 0);
    if (a.ld_ridge < 0) die("--ld-ridge must be 0 or more");
    a.signal_cond = fl.count("--cojo-signal-cond") > 0;
    a.cs = fl.count("--cojo-cs") > 0;
    a.cs_prior_sd = num("--cs-prior-sd", 0.15);
    a.cs_coverage = num("--cs-coverage", 0.95);
    if (!(a.cs_prior_sd > 0) || !(a.cs_coverage > 0 && a.cs_coverage < 1)) die("--cs-prior-sd must be above 0 and --cs-coverage between 0 and 1");
    a.ld_check = fl.count("--ld-check") > 0;
    a.ld_check_lambda = num("--ld-check-lambda", 0.1);
    const double diff_freq = num("--diff-freq", 0.2);
    const string freq_path = take("--ld-freq");
    const string algo = take("--algo");
    if (!algo.empty() && algo != "fast" && algo != "gcta") die("--algo must be fast or gcta");
    a.gcta_algo = algo == "gcta";
    const int threads = (int)num("--threads", 1);
    omp_set_num_threads(threads > 0 ? threads : 1);
    long long ld_n = (long long)num("--ld-n", 0);
    if (!kv.empty()) die("unknown option " + kv.begin()->first);

    // ---------------- inputs
    MaFile ma;
    { Tic t(ST_READ_SUMSTATS); ma = read_ma(ma_path); }
    LdInfo li;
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
    }
    long long n_freq = -1;
    if (!freq_path.empty()) { Tic t(ST_READ_LDSNPS); n_freq = read_ld_freq(freq_path, li); }
    MatchCounts mc;
    Snps s;
    { Tic t(ST_MATCH); s = match_snps(ma, li, a.out, diff_freq, mc); }
    info_rows("inputs:", {{"summary statistics", ma_path + " (" + fmt_int(ma.lines) + " SNPs, " + fmt_int((long long)ma.rows.size()) + " usable" +
                                                     (ma.by_name ? "" : "; columns by position") + ")"},
                          {"LD matrix", ld_path + (li.bcor ? " (BCOR, " + std::to_string(li.nb) + " bytes per value)" : " (text, Z file " + z_path + ")")},
                          {"SNPs in the LD matrix", fmt_int((long long)li.snps.size())},
                          {"people in the LD sample", ld_n > 0 ? fmt_int(ld_n) : string("not given")}});
    info_rows(string("matching to the LD file's SNP list (its rows; by name, both alleles") + (ma.has_pos ? ", chromosome and position" : "") + "):",
              {{"SNPs analysed", fmt_int((long long)s.size())},
               {"summary statistics without the SNP in the LD file", fmt_int(mc.absent)},
               {"alleles differ from the LD file's", fmt_int(mc.bad_alleles) + (mc.bad_alleles ? " (" + a.out + ".badsnps)" : string())},
               {"position differs from the LD file's", ma.has_pos ? fmt_int(mc.bad_pos) : string("not checked (no CHR and BP columns)")},
               {"effect allele = the LD file's allele1 (sign of r flipped)", fmt_int(mc.flipped)},
               {"allele frequency check against the LD sample", li.has_freq ? "differs by more than " + fmt_g(diff_freq, 3) + ": " + fmt_int(mc.bad_freq) +
                                                                     "; monomorphic there: " + fmt_int(mc.mono) + (mc.bad_freq + mc.mono ? " (" + a.out + ".freq.badsnps)" : string()) +
                                                                     (n_freq >= 0 ? "; frequencies for " + fmt_int(n_freq) + " SNPs from " + freq_path : string(" (Z file)"))
                                                                 : string("not done: no LD-sample frequencies (--ld-freq, or an allele2_freq column in the Z file)")}});
    if (s.size() == 0) die("no SNP is in both files");

    std::unique_ptr<LdRows> ld;
    { Tic t(ST_LD_OPEN); ld = open_ld(li, s, fl.count("--ld-in-memory") > 0); }
    run_cojo(a, ma, s, *ld, ld_n);

    // ---------------- time and memory per stage
    vector<std::pair<string, string>> tr, mr;
    double sum = 0;
    for (int k = 0; k < ST_N; k++) {
        if (g_stage_time[k] <= 0) continue;
        tr.push_back({STAGE_NAMES[k], fmt_time(g_stage_time[k])});
        sum += g_stage_time[k];
    }
    const double run = secs(t0);
    tr.push_back({"other", fmt_time(std::max(0.0, run - sum))});
    info_rows("time per stage (" + string(a.gcta_algo ? "GCTA's algorithm" : "fast algorithm") + ", " + std::to_string(threads > 0 ? threads : 1) + " thread(s)):", tr);
    for (int k = 0; k < ST_N; k++) if (g_stage_rise[k] > 0.0005) mr.push_back({STAGE_NAMES[k], "+" + fmt_g(g_stage_rise[k], 3) + " GB"});
    mr.push_back({"LD held by the reader", fmt_bytes(ld->bytes_held())});
    mr.push_back({"peak", fmt_g(peak_mem_gb(), 3) + " GB"});
    info_rows("peak memory, rise during each stage:", mr);
    info("finished OK  |  run time " + fmt_time(run) + "  |  peak memory " + fmt_g(peak_mem_gb(), 3) + " GB");
    return 0;
}
