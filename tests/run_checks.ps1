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
function Ids([string]$f) { (Get-Content $f | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[0] }) -join ',' }
$base = @('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.ld", '--ld-z', "$td\r600k.z")
$ext = 'joint', 'cond', 'joint_ld'   # the result files OUT.joint.tsv, OUT.cond.tsv, OUT.joint_ld.tsv

# 1. GCTA's rules (--gcta-compatible: smallest p, the SE of an unlinked SNP) against the stored reference; the default
#    (exact SE); the two algorithms; the inputs
Run 'slct' ($base + '--cojo-slct')
Run 'slct_g' ($base + '--cojo-slct', '--gcta-compatible')
$ref = "$g\tests\ref"
if (-not (Test-Path "$ref\slct.joint.tsv")) { New-Item -ItemType Directory -Force $ref | Out-Null; foreach ($e in $ext) { Copy-Item "$o\slct_g.$e.tsv" "$ref\slct.$e.tsv" }; "(reference stored)" }
foreach ($e in $ext) { Check "--gcta-compatible .$e.tsv equals the reference" (Same "$o\slct_g.$e.tsv" "$ref\slct.$e.tsv") }
if (-not (Test-Path "$ref\slct_exact.joint.tsv")) { foreach ($e in $ext) { Copy-Item "$o\slct.$e.tsv" "$ref\slct_exact.$e.tsv" }; "(reference of the default stored)" }
foreach ($e in $ext) { Check "default (exact SE) .$e.tsv equals its reference" (Same "$o\slct.$e.tsv" "$ref\slct_exact.$e.tsv") }
Run 'slct_gcta' ($base + '--cojo-slct', '--algo', 'gcta')
foreach ($e in $ext) { Check "--algo gcta .$e.tsv equals fast" (Same "$o\slct.$e.tsv" "$o\slct_gcta.$e.tsv") }
Run 'slct_gz' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.ld.gz", '--ld-z', "$td\r600k.z", '--cojo-slct')
Check 'gzip text (one member) selects the same' ((Ids "$o\slct.joint.tsv") -eq (Ids "$o\slct_gz.joint.tsv"))
Run 'slct_bcor' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.bcor", '--cojo-slct')
Check 'BCOR selects the same' ((Ids "$o\slct.joint.tsv") -eq (Ids "$o\slct_bcor.joint.tsv"))
# 2. conditioning on the selected SNPs and their joint analysis reproduce the selection's files
(Get-Content "$o\slct.joint.tsv" | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[0] }) | Set-Content -Encoding ascii "$o\sel.txt"
Run 'cond' ($base + '--cojo-cond', "$o\sel.txt")
Check '--cojo-cond on the selected SNPs equals the selection''s .cond.tsv' (Same "$o\slct.cond.tsv" "$o\cond.cond.tsv")
Run 'joint' ($base + '--cojo-joint', '--extract', "$o\sel.txt")
Check '--cojo-joint of the selected SNPs equals the selection''s .joint.tsv' (Same "$o\slct.joint.tsv" "$o\joint.joint.tsv")
# 3. numbers against numpy
$r = & $py -P "$g\tests\check_formulas.py" "$td\r600k" "$o\slct_g"
$mx = [double](($r[0] -split 'bJ ')[1] -split ',')[0]
Check 'joint bJ equals numpy (--gcta-compatible)' ($mx -lt 1e-5) "($($r[0]))"
foreach ($opt in @(@('exact'), @('resve'), @('exact','resve'))) {
    $fl = @()
    if (-not ($opt -contains 'exact')) { $fl += '--gcta-compatible' }   # fastCOND's model and the exact SE are the default
    if ($opt -contains 'resve') { $fl += '--cojo-residual-ve' }
    $nm = 'opt_' + ($opt -join '_')
    Run $nm ($base + '--cojo-slct' + $fl)
    $r = & $py -P "$g\tests\check_options.py" "$td\r600k" "$o\$nm" @opt
    Check "--$($opt -join ' --'): effects, SEs and p-values equal numpy" ($LASTEXITCODE -eq 0) "($($r -join '; '))"
    Run ($nm + '_g') ($base + '--cojo-slct', '--algo', 'gcta' + $fl)
    Check "--$($opt -join ' --'): --algo gcta equals fast" ((Same "$o\$nm.joint.tsv" "$o\${nm}_g.joint.tsv") -and (Same "$o\$nm.cond.tsv" "$o\${nm}_g.cond.tsv"))
}
# 4. quality control
$qc = @{}; Get-Content "$td\r600k.qc.txt" | ForEach-Object { $w = $_ -split ' '; $qc[$w[0]] = $w[1..($w.Count - 1)] }
Run 'freq' ($base + '--cojo-slct', '--ld-freq', "$td\r600k.freq")
$bad = Get-Content "$o\freq.freq_badsnps.tsv" | Select-Object -Skip 1 | ForEach-Object { ($_ -split "`t")[0] }
$want = @($qc['bad_freq']) + @($qc['mono'])
Check 'frequency check drops the 5 shifted and the monomorphic SNP' ((($bad | Sort-Object) -join ',') -eq (($want | Sort-Object) -join ','))
$cma = Get-Content "$o\freq.cond.tsv" | ForEach-Object { ($_ -split "`t")[0] }
Check 'dropped SNPs are not in the output' (-not ($want | Where-Object { $cma -contains $_ }))
Run 'nan' ('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.nan.ld", '--ld-z', "$td\r600k.z", '--cojo-slct')
$sel = (Ids "$o\nan.joint.tsv") -split ','
Check 'a SNP without LD (NA) is never selected' (-not ($sel -contains $qc['nan_top'][0])) "(selected: $($sel -join ' '))"
$row = @(Get-Content "$o\nan.cond.tsv" | Where-Object { ($_ -split "`t")[0] -eq $qc['nan_top'][0] })
Check 'it stays in the conditional output, its result NA' ($row.Count -eq 1 -and $row[0].EndsWith("NA`tNA`tNA"))
# 5. beyond GCTA: per-signal datasets, credible sets, variance explained, LD check
Run 'sig' ($base + '--cojo-slct', '--cojo-signal-cond', '--cojo-cs', '--ld-check')
$sig = Get-Content "$o\sig.signals.tsv" | Select-Object -Skip 1 | ForEach-Object { ,($_ -split "`t") }
$jma = @{}; Get-Content "$o\sig.joint.tsv" | Select-Object -Skip 1 | ForEach-Object { $w = $_ -split "`t"; $jma[$w[0]] = $w }
$jh = (Get-Content "$o\sig.joint.tsv" -TotalCount 1) -split "`t"; $cbj = [Array]::IndexOf($jh, 'BETA_J'); $csj = [Array]::IndexOf($jh, 'SE_J')
$ok = $cbj -ge 0 -and $csj -ge 0
for ($k = 1; $k -le $sig.Count; $k++) {
    $snp = $sig[$k - 1][1]
    $sh = (Get-Content "$o\sig.signal$k.tsv" -TotalCount 1) -split "`t"; $cb = [Array]::IndexOf($sh, 'BETA'); $cs = [Array]::IndexOf($sh, 'SE')
    $row = Get-Content "$o\sig.signal$k.tsv" | Where-Object { ($_ -split "`t")[0] -eq $snp } | ForEach-Object { ,($_ -split "`t") }
    if ($cb -lt 0 -or $row[$cb] -ne $jma[$snp][$cbj] -or $row[$cs] -ne $jma[$snp][$csj]) { $ok = $false }   # BETA SE against BETA_J SE_J
}
Check 'each signal''s own row in its .signalK.tsv equals its joint effect and SE' $ok
$cin = [Array]::IndexOf(((Get-Content "$o\sig.signals.tsv" -TotalCount 1) -split "`t"), 'SNP_IN_CS')
Check 'every credible set contains its selected SNP' ($cin -ge 0 -and -not ($sig | Where-Object { $_[$cin] -ne '1' }))
$r = & $py -P "$g\tests\check_signals.py" "$td\r600k" "$o\sig"
$d1 = [double]((($r[0] -split 'rel diff ')[1] -split ';')[0]); $du = [double]((($r[0] -split 'R2_UNIQUE max rel diff ')[1] -split ';')[0])
$dm = [double](($r[0] -split 'R2_MARGINAL max rel diff ')[1]); $d2 = [double](($r[1] -split 'SE ')[1]); $d3 = [double](($r[2] -split 'MAX_R2_CS ')[1])
Check 'variance explained (joint, R2_MARGINAL, R2_UNIQUE), the signal datasets and the credible sets'' r2 equal numpy' ($d1 -lt 1e-5 -and $du -lt 1e-5 -and $dm -lt 1e-5 -and $d2 -lt 1e-5 -and $d3 -lt 1e-5) "($($r -join '; '))"
Check 'LD check flags nothing on clean data' ((Get-Content "$o\sig.log" | Select-String 'inconsistent with the LD').Line.Trim().EndsWith(' 0'))
$ma = Get-Content "$td\r600k.ma"; $flip = $null
for ($i = 1; $i -lt $ma.Count; $i++) { $w = $ma[$i] -split ' '; $zz = [double]$w[4] / [double]$w[5]; if ([Math]::Abs($zz) -gt 9 -and [Math]::Abs($zz) -lt 14) { $flip = $w[0]; $w[4] = (-[double]$w[4]).ToString('G6'); $ma[$i] = $w -join ' '; break } }
$ma | Set-Content -Encoding ascii "$o\flip.ma"
& $exe --cojo-file "$o\flip.ma" --ld "$td\r600k.ld" --ld-z "$td\r600k.z" --cojo-slct --ld-check --out "$o\flip" | Out-Null
$rem = Get-Content "$o\flip.ldcheck.tsv" | Select-Object -Skip 1 | Where-Object { ($_ -split "`t")[7] -ne '0' } | ForEach-Object { ($_ -split "`t")[0] }
Check 'LD check flags exactly the SNP with a flipped effect' (($rem -join ',') -eq $flip) "(flagged: $($rem -join ' '))"
# 6. the SEs of different programs: ordinary-regression and score-test SEs of the same noise-free GWAS give the same
#    selection and joint effects (and GCTA's formulas, for contrast, do not)
foreach ($line in (& $py -P "$g\tests\check_se_types.py" "$td\r600k" $exe "$o\se_types")) {
    $det = if ($line -match '(\(.*\))$') { $Matches[1] } else { '' }
    Check ($line.Substring(6) -replace ' \(.*$', '') ($line.StartsWith('PASS')) $det
}
# 7. INFO_LD: the info column of the --ld-freq file (as fastLD 1.2.0 writes it) carried into every output
$fq = Get-Content "$td\r600k.freq"
$k = 0
@("$($fq[0]) info") + ($fq | Select-Object -Skip 1 | ForEach-Object { $k++; "$_ {0}" -f [Math]::Round(0.3 + 0.7 * (($k * 37) % 101) / 100, 6) }) | Set-Content -Encoding ascii "$o\info.freq"
Run 'info' ($base + '--cojo-slct', '--ld-freq', "$o\info.freq", '--cojo-signal-cond', '--cojo-cs')
$r = & $py -P "$g\tests\check_info.py" "$o\info.freq" "$o\info"
Check 'INFO_LD in every output equals the --ld-freq file''s info' ($LASTEXITCODE -eq 0) "($r)"
# 8. synthetic regions for paths real data rarely reaches (the 0.4.0 review): backward elimination beside a rare SNP, a
#    candidate refused at entry, --cojo-top-SNPs 1, 'nan' and '0.0', --cojo-gc names, the LD check with nothing selected
#    and past 200 rounds
foreach ($line in (& $py -P "$g\tests\check_edge_cases.py" $exe "$o\edge")) {
    $det = if ($line -match '(\(.*\))$') { $Matches[1] } else { '' }
    Check ($line.Substring(6) -replace ' \(.*$', '') ($line.StartsWith('PASS')) $det
}
# 9. the LD as a BCOR file, as the cluster scripts give it (fastLD --write-bcor): the numbers of 3 and 5 against numpy
#    with the BCOR's own values (decoded as fastCOND decodes them), rows held in memory against rows read when needed,
#    and the scripts' options (with --ld-freq and --plot) from BCOR against the same from the text matrix
& $py -P "$g\tests\bcor_to_text.py" "$td\r600k.bcor" "$td\r600k" "$o\r600kb" | Out-Null
$bb = @('--cojo-file', "$td\r600k.ma", '--ld', "$td\r600k.bcor")
foreach ($opt in @(@('exact'), @('resve'), @('exact','resve'))) {
    $fl = @()
    if (-not ($opt -contains 'exact')) { $fl += '--gcta-compatible' }
    if ($opt -contains 'resve') { $fl += '--cojo-residual-ve' }
    $nm = 'bcor_opt_' + ($opt -join '_')
    Run $nm ($bb + '--cojo-slct' + $fl)
    $r = & $py -P "$g\tests\check_options.py" "$o\r600kb" "$o\$nm" @opt
    Check "BCOR --$($opt -join ' --'): effects, SEs and p-values equal numpy" ($LASTEXITCODE -eq 0) "($($r -join '; '))"
}
Run 'bcor_sig' ($bb + '--cojo-slct', '--cojo-signal-cond', '--cojo-cs')
$r = & $py -P "$g\tests\check_signals.py" "$o\r600kb" "$o\bcor_sig"
$d1 = [double]((($r[0] -split 'rel diff ')[1] -split ';')[0]); $du = [double]((($r[0] -split 'R2_UNIQUE max rel diff ')[1] -split ';')[0])
$dm = [double](($r[0] -split 'R2_MARGINAL max rel diff ')[1]); $d2 = [double](($r[1] -split 'SE ')[1]); $d3 = [double](($r[2] -split 'MAX_R2_CS ')[1])
Check 'BCOR: variance explained, the signal datasets and the credible sets'' r2 equal numpy' ($d1 -lt 1e-5 -and $du -lt 1e-5 -and $dm -lt 1e-5 -and $d2 -lt 1e-5 -and $d3 -lt 1e-5) "($($r -join '; '))"
Run 'bcor_mem' ($bb + '--cojo-slct', '--cojo-signal-cond', '--cojo-cs', '--ld-in-memory')
$same = $true
foreach ($e in 'joint', 'cond', 'joint_ld', 'signals', 'cs', 'signal1') { if (-not (Same "$o\bcor_sig.$e.tsv" "$o\bcor_mem.$e.tsv")) { $same = $false } }
Check 'BCOR held in memory (--ld-in-memory) gives the same files as rows read when needed' $same
$pipe = @('--ld-freq', "$td\r600k.freq", '--cojo-slct', '--cojo-residual-ve', '--cojo-signal-cond', '--cojo-cs', '--plot')
Run 'pipe_text' ($base + $pipe)
Run 'pipe_bcor' ($bb + $pipe)
$r = & $py -P "$g\tests\compare_runs.py" "$o\pipe_text" "$o\pipe_bcor"
Check 'the cluster scripts'' options: BCOR gives the text matrix''s SNPs in every table, the numbers within 1e-3' ($LASTEXITCODE -eq 0 -and (Test-Path "$o\pipe_bcor.plot.svg")) "($r)"
"{0} passed, {1} failed" -f $script:pass, $script:fail
