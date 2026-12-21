# Multi-start: screen many k-means starts, then run the best ones in full.
# Run from the repository root:
#     powershell -ExecutionPolicy Bypass -File .\run_multistart.ps1
#     powershell -ExecutionPolicy Bypass -File .\run_multistart.ps1 -Best 4 -Threads 4
#
# Why: every chain stays in the mode its start leads to, and the ranking of the chains is
# already fixed after 500-1000 iterations (results_experiments.md, section 6). So:
#   1. screening (configs\screening_kmeans_starts.json): 32 k-means starts (seeds
#      20261219-20261250) x beta 2 and 10, 1000 iterations, only the sampler;
#   2. log-posterior of every screening chain (log_posterior.jl);
#   3. for each beta the -Best starts with the highest mean log-posterior after burn-in
#      (iterations 500-1000) go into configs\exp8_best_starts.json ("init": "kmeans_seeds");
#   4. exp8 runs in full with run_experiments.ps1 (6000 iterations + all post-processing);
#   5. log-posterior comparison of exp2, exp6 and exp8 (log_posterior.jl, compare mode).
# Steps already done are skipped: the screening sampler if its history folder already has
# .jld2 files, exp8 if its history folder has them (delete the folder to run it again).
# About 2.5 h on the RTX 4060: screening ~45 min, exp8 ~1.5 h, comparison ~10 min.
# Disk on D:: about 8 GB (screening, no mu/sigma2 saved) + 6 GB (exp8).
# Log: logs\multistart_<timestamp>.log, plus the usual logs of run_experiments.ps1.
param(
    [int]$Threads = 4,
    [int]$Best = 4
)

[Console]::OutputEncoding = [System.Text.Encoding]::UTF8   # Julia prints UTF-8 (Greek letters)
$root = $PSScriptRoot
$tStart = Get-Date
$logDir = Join-Path $root "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null
$log = Join-Path $logDir ("multistart_" + (Get-Date -Format "yyyy-MM-dd_HH-mm-ss") + ".log")

function Write-Log([string]$text, [string]$color = "") {
    if ($color) { Write-Host $text -ForegroundColor $color } else { Write-Host $text }
    Add-Content -Path $log -Value $text -Encoding UTF8
}

function Stop-Run([string]$text, [int]$code = 1) {
    Write-Log $text "Red"
    Write-Log "Log: $log"
    exit $code
}

function Read-Config([string]$path) { Get-Content $path -Raw -Encoding UTF8 | ConvertFrom-Json }

# relative paths in a config start from the Julia script folders (one level below the root)
function Resolve-ConfigPath([string]$p) {
    if ([System.IO.Path]::IsPathRooted($p)) { return [System.IO.Path]::GetFullPath($p) }
    return [System.IO.Path]::GetFullPath((Join-Path (Join-Path $root "post-processing") $p))
}

function Test-Histories([string]$dir) {
    (Test-Path $dir) -and @(Get-ChildItem $dir -Filter "*.jld2" -ErrorAction SilentlyContinue).Count -gt 0
}

# runs one Julia script with COCLUST_CONFIG = $config; output also in the log; returns the exit code
function Invoke-Julia([string]$folder, [string[]]$juliaArgs, [string]$config, [string]$what) {
    Write-Log ""
    Write-Log "=== $what  ($folder> julia $($juliaArgs -join ' '))  $(Get-Date -Format s)" "Cyan"
    $env:COCLUST_CONFIG = $config
    Push-Location (Join-Path $root $folder)
    try {
        # stderr (Julia warnings) merged into the output, as plain text
        & julia @juliaArgs 2>&1 | ForEach-Object { Write-Log "$_" }
        $code = $LASTEXITCODE
    } finally {
        Pop-Location
        Remove-Item Env:COCLUST_CONFIG -ErrorAction SilentlyContinue
    }
    return $code
}

$sim = "Pott's Model simulation"
$post = "post-processing"
$screenCfg = Join-Path $root "configs\screening_kmeans_starts.json"
$template = Join-Path $root "configs\exp6_spot_kmeans_per_chain.json"
$bestCfg = Join-Path $root "configs\exp8_best_starts.json"
$compareCfgs = @((Join-Path $root "configs\exp2_spot_kmeans.json"), $template)
foreach ($f in @($screenCfg, $template) + $compareCfgs) {
    if (-not (Test-Path $f)) { Stop-Run "Missing config: $f" }
}

$scr = Read-Config $screenCfg
$screenHist = $scr.paths.path_to_history_files
$screenDiag = Resolve-ConfigPath $scr.paths.path_to_diagnostics
$nScreen = [int]$scr.sampler.n_chains_per_beta
$seed0 = [int64]$scr.sampler.init_seed
Write-Log "Multi-start: $nScreen k-means starts (seeds $seed0-$($seed0 + $nScreen - 1)), beta $($scr.hyper_parameters.beta -join ', '); the best $Best per beta run in full"

# ---- 1. screening sampler -------------------------------------------------------------
if (Test-Histories $screenHist) {
    Write-Log ""
    Write-Log "Screening histories already in $screenHist : sampler skipped" "Yellow"
} else {
    $code = Invoke-Julia $sim @("-t", "$Threads", "simulation_gpu.jl") $screenCfg "1/5 screening sampler ($nScreen starts per beta, $($scr.sampler.n_iter) iterations)"
    if ($code -ne 0) { Stop-Run "Screening sampler failed (exit code $code)" $code }
}

# ---- 2. log-posterior of the screening chains ------------------------------------------
$code = Invoke-Julia $post @("-t", "$Threads", "log_posterior.jl") $screenCfg "2/5 log-posterior of every screening chain"
if ($code -ne 0) { Stop-Run "log_posterior.jl failed on the screening (exit code $code)" $code }

# ---- 3. best starts per beta -> configs\exp8_best_starts.json --------------------------
$sumFile = Join-Path $screenDiag "log_posterior_summary.csv"
if (-not (Test-Path $sumFile)) { Stop-Run "Missing $sumFile" }
$rows = @(Import-Csv $sumFile)
Write-Log ""
Write-Log "=== 3/5 ranking of the starts (mean log-posterior after burn-in; gap to the best start)  $(Get-Date -Format s)" "Cyan"
$seedsByBeta = [ordered]@{}
foreach ($g in ($rows | Group-Object { [double]$_.beta } | Sort-Object { [double]$_.Name })) {
    $sorted = @($g.Group | Sort-Object { [double]$_.log_posterior_mean } -Descending)
    $top = [double]$sorted[0].log_posterior_mean
    Write-Log "beta = $($g.Name)"
    $chosen = @()
    $rank = 0
    foreach ($r in $sorted) {
        $rank++
        # k-means seed of the start: saved in the history (column init_seed), else init_seed + replicate - 1
        $s = if ($r.PSObject.Properties["init_seed"] -and $r.init_seed) { [int64]$r.init_seed } else { $seed0 + [int64]$r.replicate - 1 }
        if ($rank -le $Best) { $chosen += $s }
        $mark = if ($rank -le $Best) { "  <- chosen" } else { "" }
        Write-Log ("   {0,2}. seed {1}  gap {2,12:N0}   spot / gene clusters {3} / {4}{5}" -f $rank, $s, ([double]$r.log_posterior_mean - $top), $r.spot_clusters, $r.gene_clusters, $mark)
    }
    if ($chosen.Count -lt $Best) { Stop-Run "Only $($chosen.Count) screening chains for beta = $($g.Name), $Best needed" }
    $seedsByBeta[[string]$g.Name] = [int64[]]$chosen
}
if ($seedsByBeta.Count -eq 0) { Stop-Run "No screening chains in $sumFile" }

$name = [System.IO.Path]::GetFileNameWithoutExtension($bestCfg)
$cfg = Read-Config $template
$cfg.hyper_parameters.beta = [double[]]@($seedsByBeta.Keys | ForEach-Object { [double]$_ })
$cfg.sampler.n_chains_per_beta = $Best
$cfg.sampler.n_iter = 6000
$cfg.sampler.save_mu_sigma2 = $true
$cfg.sampler.init = "kmeans_seeds"
$cfg.sampler | Add-Member -NotePropertyName init_seeds -NotePropertyValue ([pscustomobject]$seedsByBeta) -Force
$cfg.postprocessing.thin = 20
$cfg.paths.path_to_history_files = ($screenHist -replace "screening_kmeans_starts", $name)
$cfg.paths.path_to_final_figures = "../../figures_$name"
$cfg.paths.path_to_diagnostics = "../../posterior_loss_$name"
# Windows PowerShell 5.1 can write arrays as {"value": [...], "Count": n} without this
Remove-TypeData System.Array -ErrorAction SilentlyContinue
$json = $cfg | ConvertTo-Json -Depth 10
[System.IO.File]::WriteAllText($bestCfg, $json, (New-Object System.Text.UTF8Encoding $false))

# check what was written
$check = Read-Config $bestCfg
foreach ($b in $seedsByBeta.Keys) {
    $written = @($check.sampler.init_seeds.$b)
    if ($written.Count -ne $Best) { Stop-Run "Wrong init_seeds for beta = $b in $bestCfg : $($written -join ', ')" }
    Write-Log "beta = $b : chosen seeds $($written -join ', ')"
}
Write-Log "Written $bestCfg"

# ---- 4. full run from the best starts ---------------------------------------------------
Write-Log ""
Write-Log "=== 4/5 full run of $name (run_experiments.ps1)  $(Get-Date -Format s)" "Cyan"
$bestHist = $cfg.paths.path_to_history_files
if (Test-Histories $bestHist) {
    Write-Log "Histories of $name already in $bestHist : run skipped (delete the folder to run it again)" "Yellow"
    $codeRun = 0
} else {
    & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $root "run_experiments.ps1") -Threads $Threads -Configs $bestCfg
    $codeRun = $LASTEXITCODE
    if ($codeRun -ne 0) { Write-Log "$name failed (exit code $codeRun): see its log in logs\" "Red" }
}

# ---- 5. log-posterior: exp2 (common start), exp6 (4 starts), exp8 (best starts) ---------
$dirs = @()
foreach ($c in $compareCfgs) {
    $h = (Read-Config $c).paths.path_to_history_files
    if (Test-Histories $h) { $dirs += $h } else { Write-Log "No histories in $h : left out of the comparison" "Yellow" }
}
$codeCmp = 1
if (Test-Histories $bestHist) {
    $dirs += $bestHist
    $codeCmp = Invoke-Julia $post (@("-t", "$Threads", "log_posterior.jl") + $dirs) $bestCfg "5/5 log-posterior: exp2 vs exp6 vs $name"
    if ($codeCmp -ne 0) { Write-Log "Comparison failed (exit code $codeCmp)" "Red" }
} else {
    Write-Log "No histories of $name : comparison skipped" "Red"
}

$bestDiag = Resolve-ConfigPath $cfg.paths.path_to_diagnostics
$bestFig = Resolve-ConfigPath $cfg.paths.path_to_final_figures
$hours = [math]::Round(((Get-Date) - $tStart).TotalHours, 2)
Write-Log ""
Write-Log "Finished $(Get-Date -Format s) after $hours h" $(if ($codeRun -eq 0 -and $codeCmp -eq 0) { "Green" } else { "Red" })
Write-Log "   screening ranking : $sumFile"
Write-Log "   $name : exit code $codeRun; tables in $bestDiag, figures in $bestFig"
Write-Log "   comparison        : exit code $codeCmp; $(Join-Path $bestDiag 'log_posterior_compare_summary.csv')"
Write-Log "Log: $log"
if ($codeRun -ne 0) { exit $codeRun }
exit $codeCmp
