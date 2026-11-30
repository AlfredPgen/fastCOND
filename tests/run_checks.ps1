# fastCOND checks on a simulated test region (Windows PowerShell; Python with numpy). From the repository's folder:
#   python -P tests/make_test_region.py --geno DIR --chr 1 --start 2000000 --end 2600000 --out testdata/r600k
#   gzip -k testdata/r600k.ld
#   python -P tests/make_qc_inputs.py testdata/r600k
#   powershell -File tests\run_checks.ps1
# Each check prints PASS or FAIL; the last line counts them. Reference files: tests/ref (made by the first run of the
# default analysis on this repository's simulated genotypes; other genotypes fail only that first check). $env:FASTCOND
# and $env:PYTHON override the program and Python.
$ErrorActionPreference = 'Stop'
$g = Split-Path -Parent $PSScriptRoot
$exe = if ($env:FASTCOND) { $env:FASTCOND } else { "$g\fastCOND.exe" }
$td = "$g\testdata"
$o = "$g\out\checks"
$py = if ($env:PYTHON) { $env:PYTHON } else { 'python' }
New-Item -ItemType Directory -Force $o | Out-Null
$script:pass = 0; $script:fail = 0
function Check([string]$name, [bool]$ok, [string]$detail = '') {
    if ($ok) { $script:pass++; "PASS  $name $detail" } else { $script:fail++; "FAIL  $name $detail" }
}
function Run([string]$out, [string[]]$args_) { & $exe @args_ --out "$o\$out" | Out-Null; if ($LASTEXITCODE -ne 0) { throw "fastCOND failed: $out" } }
function Same([string]$a, [string]$b) { (Get-FileHash $a).Hash -eq (Get-FileHash $b).Hash }
function Ids([string]$f) { (Get-Content $f | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[1] }) -join ',' }
$base = @('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.ld", '--ld-z', "$td\r600k.z")

# 1. GCTA's rules (--gcta-compatible: smallest p, the SE of an unlinked SNP) against the stored reference; the default
#    (exact SE); the two algorithms; the inputs
Run 'slct' ($base + '--cojo-slct')
Run 'slct_g' ($base + '--cojo-slct', '--gcta-compatible')
$ref = "$g\tests\ref"
if (-not (Test-Path "$ref\slct.jma.cojo")) { New-Item -ItemType Directory -Force $ref | Out-Null; foreach ($e in 'jma','cma','ldr') { Copy-Item "$o\slct_g.$e.cojo" "$ref\slct.$e.cojo" }; "(reference stored)" }
foreach ($e in 'jma','cma','ldr') { Check "--gcta-compatible .$e.cojo equals the reference" (Same "$o\slct_g.$e.cojo" "$ref\slct.$e.cojo") }
if (-not (Test-Path "$ref\slct_exact.jma.cojo")) { foreach ($e in 'jma','cma','ldr') { Copy-Item "$o\slct.$e.cojo" "$ref\slct_exact.$e.cojo" }; "(reference of the default stored)" }
foreach ($e in 'jma','cma','ldr') { Check "default (exact SE) .$e.cojo equals its reference" (Same "$o\slct.$e.cojo" "$ref\slct_exact.$e.cojo") }
Run 'slct_gcta' ($base + '--cojo-slct', '--algo', 'gcta')
foreach ($e in 'jma','cma','ldr') { Check "--algo gcta .$e.cojo equals fast" (Same "$o\slct.$e.cojo" "$o\slct_gcta.$e.cojo") }
Run 'slct_gz' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.ld.gz", '--ld-z', "$td\r600k.z", '--cojo-slct')
Check 'gzip text (one member) selects the same' ((Ids "$o\slct.jma.cojo") -eq (Ids "$o\slct_gz.jma.cojo"))
Run 'slct_bcor' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.bcor", '--cojo-slct')
Check 'BCOR selects the same' ((Ids "$o\slct.jma.cojo") -eq (Ids "$o\slct_bcor.jma.cojo"))
# 2. conditioning on the selected SNPs and their joint analysis reproduce the selection's files
(Get-Content "$o\slct.jma.cojo" | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[1] }) | Set-Content -Encoding ascii "$o\sel.txt"
Run 'cond' ($base + '--cojo-cond', "$o\sel.txt")
Check '--cojo-cond on the selected SNPs equals the selection''s .cma' (Same "$o\slct.cma.cojo" "$o\cond.cma.cojo")
Run 'joint' ($base + '--cojo-joint', '--extract', "$o\sel.txt")
Check '--cojo-joint of the selected SNPs equals the selection''s .jma' (Same "$o\slct.jma.cojo" "$o\joint.jma.cojo")
# 3. numbers against numpy
$r = & $py -P "$g\tests\check_formulas.py" "$td\r600k" "$o\slct_g"
$mx = [double](($r[0] -split 'bJ ')[1] -split ',')[0]
Check 'joint bJ equals numpy (--gcta-compatible)' ($mx -lt 1e-5) "($($r[0]))"
foreach ($opt in @(@('exact'), @('resve'), @('exact','resve'))) {
    $fl = @()
    if (-not ($opt -contains 'exact')) { $fl += '--gcta-compatible' }   # the exact SE is the default
    if ($opt -contains 'resve') { $fl += '--cojo-residual-ve' }
    $nm = 'opt_' + ($opt -join '_')
    Run $nm ($base + '--cojo-slct' + $fl)
    $r = & $py -P "$g\tests\check_options.py" "$td\r600k" "$o\$nm" @opt
    $bj = [double](($r[0] -split 'bJ ')[1] -split ',')[0]; $sec = [double](($r[1] -split 'max SE ')[1])
    Check "--$($opt -join ' --') equals numpy" ($bj -lt 1e-5 -and $sec -lt 1e-5) "($($r -join '; '))"
    Run ($nm + '_g') ($base + '--cojo-slct', '--algo', 'gcta' + $fl)
    Check "--$($opt -join ' --'): --algo gcta equals fast" ((Same "$o\$nm.jma.cojo" "$o\${nm}_g.jma.cojo") -and (Same "$o\$nm.cma.cojo" "$o\${nm}_g.cma.cojo"))
}
# 4. quality control
$qc = @{}; Get-Content "$td\r600k.qc.txt" | ForEach-Object { $w = $_ -split ' '; $qc[$w[0]] = $w[1..($w.Count - 1)] }
Run 'freq' ($base + '--cojo-slct', '--ld-freq', "$td\r600k.freq")
$bad = Get-Content "$o\freq.freq.badsnps" | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[0] }
$want = @($qc['bad_freq']) + @($qc['mono'])
Check 'frequency check drops the 5 shifted and the monomorphic SNP' ((($bad | Sort-Object) -join ',') -eq (($want | Sort-Object) -join ','))
$cma = Get-Content "$o\freq.cma.cojo" | ForEach-Object { ($_ -split "`t")[1] }
Check 'dropped SNPs are not in the output' (-not ($want | Where-Object { $cma -contains $_ }))
Run 'nan' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.nan.ld", '--ld-z', "$td\r600k.z", '--cojo-slct')
$sel = (Ids "$o\nan.jma.cojo") -split ','
Check 'a SNP without LD (NA) is never selected' (-not ($sel -contains $qc['nan_top'][0])) "(selected: $($sel -join ' '))"
$row = @(Get-Content "$o\nan.cma.cojo" | Where-Object { ($_ -split "`t")[1] -eq $qc['nan_top'][0] })
Check 'it stays in the conditional output, its result NA' ($row.Count -eq 1 -and $row[0].EndsWith("NA`tNA`tNA"))
# 5. beyond GCTA: per-signal datasets, credible sets, variance explained, LD check
Run 'sig' ($base + '--cojo-slct', '--cojo-signal-cond', '--cojo-cs', '--ld-check')
$sig = Get-Content "$o\sig.signals.tsv" | Select-Object -Skip 1 | ForEach-Object { ,($_ -split "`t") }
$jma = @{}; Get-Content "$o\sig.jma.cojo" | Select-Object -Skip 1 | ForEach-Object { $w = $_ -split "`t"; $jma[$w[1]] = $w }
$ok = $true
for ($k = 1; $k -le $sig.Count; $k++) {
    $snp = $sig[$k - 1][1]
    $row = Get-Content "$o\sig.signal$k.cond" | Where-Object { ($_ -split "`t")[1] -eq $snp } | ForEach-Object { ,($_ -split "`t") }
    if ($row[7] -ne $jma[$snp][10] -or $row[8] -ne $jma[$snp][11]) { $ok = $false }
}
Check 'each signal''s own row in its .cond equals its joint effect and SE' $ok
Check 'every credible set contains its selected SNP' (-not ($sig | Where-Object { $_[14] -ne '1' }))
$r = & $py -P "$g\tests\check_signals.py" "$td\r600k" "$o\sig"
$d1 = [double](($r[0] -split 'rel diff ')[1]); $d2 = [double](($r[1] -split 'SE ')[1])
Check 'joint variance explained and the signal datasets equal numpy' ($d1 -lt 1e-5 -and $d2 -lt 1e-5) "($($r -join '; '))"
Check 'LD check flags nothing on clean data' ((Get-Content "$o\sig.log" | Select-String 'inconsistent with the LD').Line.Trim().EndsWith(' 0'))
$ma = Get-Content "$td\r600k.ma"; $flip = $null
for ($i = 1; $i -lt $ma.Count; $i++) { $w = $ma[$i] -split ' '; $zz = [double]$w[4] / [double]$w[5]; if ([Math]::Abs($zz) -gt 9 -and [Math]::Abs($zz) -lt 14) { $flip = $w[0]; $w[4] = (-[double]$w[4]).ToString('G6'); $ma[$i] = $w -join ' '; break } }
$ma | Set-Content -Encoding ascii "$o\flip.ma"
& $exe --cojo-file "$o\flip.ma" --ld "$td\r600k.ld" --ld-z "$td\r600k.z" --cojo-slct --ld-check --out "$o\flip" | Out-Null
$rem = Get-Content "$o\flip.ldcheck.tsv" | Select-Object -Skip 1 | Where-Object { ($_ -split "`t")[7] -ne '0' } | ForEach-Object { ($_ -split "`t")[0] }
Check 'LD check flags exactly the SNP with a flipped effect' (($rem -join ',') -eq $flip) "(flagged: $($rem -join ' '))"
"{0} passed, {1} failed" -f $script:pass, $script:fail
