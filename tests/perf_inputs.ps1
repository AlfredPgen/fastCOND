# fastCOND time and peak memory on the large simulated loci of tests/make_perf_loci.py (testdata/perf: c1 with about
# 19,000 SNPs, c12 with twice as many), with the selection, the per-signal datasets, the credible sets and the plot,
# one thread, for each LD input; every run twice, the second (warm file cache) reported.
#   powershell -File tests\perf_inputs.ps1
$g = Split-Path -Parent $PSScriptRoot
$exe = if ($env:FASTCOND) { $env:FASTCOND } else { "$g\fastCOND.exe" }
$td = "$g\testdata\perf"; $o = "$g\out\perf"
New-Item -ItemType Directory -Force $o | Out-Null
$opt = @('--cojo-slct', '--cojo-residual-ve', '--cojo-signal-cond', '--cojo-cs', '--plot', '--threads', '1')
$c1 = @('--cojo-file', "$td\c1.tsv", '--ld-freq', "$td\c1.bcor.freq")
$cases = [ordered]@{
    'c1, BCOR'           = $c1 + @('--ld', "$td\c1.bcor")
    'c1, gzip per row'   = $c1 + @('--ld', "$td\c1.ld.gz", '--ld-z', "$td\c1.z")
    'c1, text'           = $c1 + @('--ld', "$td\c1.ld", '--ld-z', "$td\c1.z")
    'c1, BCOR in memory' = $c1 + @('--ld', "$td\c1.bcor", '--ld-in-memory')
    'c1, --algo gcta'    = $c1 + @('--ld', "$td\c1.bcor", '--algo', 'gcta')
    'c12, BCOR'          = @('--cojo-file', "$td\c12.tsv", '--ld-freq', "$td\c12.freq", '--ld', "$td\c12.bcor")
}
"{0,-20} {1,8} {2,8} {3,10} {4,12}" -f 'LD input', 'SNPs', 'signals', 'run time', 'peak memory'
$k = 0
foreach ($c in $cases.Keys) {
    $k++
    $a = $cases[$c]
    foreach ($rep in 1, 2) { & $exe @a @opt --out "$o\p$k" | Out-Null }
    if ($LASTEXITCODE -ne 0) { "{0,-20} failed (see $o\p$k.log)" -f $c; continue }
    $log = Get-Content "$o\p$k.log"
    $last = ($log | Select-String 'run time').Line
    $rt = [regex]::Match($last, 'run time ([^|]+)\|').Groups[1].Value.Trim()
    $pk = [regex]::Match($last, 'peak memory (.+)$').Groups[1].Value.Trim()
    $m = [regex]::Match(($log | Select-String '^\s+Analysed\s').Line, '([\d,]+)\s*$').Groups[1].Value
    $sel = [regex]::Match(($log | Select-String '^\s+Selected \(final\)\s').Line, '(\d+)\s*$').Groups[1].Value
    "{0,-20} {1,8} {2,8} {3,10} {4,12}" -f $c, $m, $sel, $rt, $pk
}
