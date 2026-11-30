# fastCOND time and peak memory on the simulated 10 Mb region (testdata/r10mb: 11,448 SNPs), stepwise selection, one
# thread, for each LD input; every run twice, the second (warm file cache) reported.
#   powershell -File tests\perf_inputs.ps1
$g = Split-Path -Parent $PSScriptRoot
$exe = if ($env:FASTCOND) { $env:FASTCOND } else { "$g\fastCOND.exe" }
$td = "$g\testdata"; $o = "$g\out\perf"
New-Item -ItemType Directory -Force $o | Out-Null
$base = @('--cojo-file', "$td\r10mb.ma", '--cojo-slct', '--threads', '1')
$cases = [ordered]@{
    'text'          = @('--ld', "$td\r10mb.ld", '--ld-z', "$td\r10mb.z")
    'gzip per row'  = @('--ld', "$td\r10mb.rows.ld.gz", '--ld-z', "$td\r10mb.z")
    'BCOR'          = @('--ld', "$td\r10mb.bcor")
    'BCOR, memory'  = @('--ld', "$td\r10mb.bcor", '--ld-in-memory')
    'text, --algo gcta' = @('--ld', "$td\r10mb.ld", '--ld-z', "$td\r10mb.z", '--algo', 'gcta')
}
"{0,-20} {1,10} {2,12} {3,9} {4,10}" -f 'LD input', 'run time', 'peak memory', 'selected', 'rows read'
$k = 0
foreach ($c in $cases.Keys) {
    $k++
    foreach ($rep in 1, 2) { & $exe @base @($cases[$c]) --out "$o\p$k" | Out-Null }
    $log = Get-Content "$o\p$k.log"
    $last = ($log | Select-String 'run time').Line
    $rt = [regex]::Match($last, 'run time ([^|]+)\|').Groups[1].Value.Trim()
    $pk = [regex]::Match($last, 'peak memory (.+)$').Groups[1].Value.Trim()
    $sel = [regex]::Match(($log | Select-String '^\s+Selected\s').Line, '(\d+)\s*$').Groups[1].Value
    $rr = [regex]::Match(($log | Select-String 'LD rows read').Line, 'read\s+([\d,]+ of [\d,]+)').Groups[1].Value
    "{0,-20} {1,10} {2,12} {3,9} {4,10}" -f $c, $rt, $pk, $sel, $rr
}
