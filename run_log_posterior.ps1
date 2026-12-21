# Log-posterior of the chains of every run already done (no sampler: it only reads the
# histories). Run from the repository root:
#     powershell -ExecutionPolicy Bypass -File .\run_log_posterior.ps1
#     powershell -ExecutionPolicy Bypass -File .\run_log_posterior.ps1 -Threads 8
#     powershell -ExecutionPolicy Bypass -File .\run_log_posterior.ps1 -Only "R = 20,exp6,exp7"
# -Only: only the jobs whose label contains one of these (comma-separated) texts.
# Jobs, in this order:
#   1. random vs k-means start, with the same preprocessing and R (config of the random run):
#      R = 20: exp1_spot + exp7_spot_random_long (random, 3000 / 10000 iterations) vs
#              exp2_spot_kmeans + exp4_spot_kmeans_b5_20 (common k-means start) and
#              exp6_spot_kmeans_per_chain (a different k-means start per chain)
#      R = 30: exp3_spot_R30 vs exp5_spot_R30_kmeans
#      are the modes reached from the k-means start better than those from random starts?
#   2. every experiment alone (exp1 ... exp7) and the final run (config.json):
#      which chains of the same run end up in the best mode?
# A history folder that does not exist (run not done yet) is left out, and a job with nothing
# left is skipped; if a job fails the next one still runs.
# Everything is written to logs\log_posterior_<timestamp>.log, with a summary at the end.
# Outputs: log_posterior[_compare].csv and log_posterior[_compare]_summary.csv in the
# path_to_diagnostics of the config, log_posterior[_compare]_traces.png in path_to_final_figures.
param(
    [int]$Threads = 4,
    [string[]]$Only = @()
)
# with -File a list arrives as one string "a,b": split it
$Only = @($Only | ForEach-Object { $_ -split "," } | ForEach-Object { $_.Trim() } | Where-Object { $_ })

[Console]::OutputEncoding = [System.Text.Encoding]::UTF8   # Julia prints UTF-8 (Greek letters)
$root = $PSScriptRoot
$post = Join-Path $root "post-processing"
$logDir = Join-Path $root "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null
$log = Join-Path $logDir ("log_posterior_" + (Get-Date -Format "yyyy-MM-dd_HH-mm-ss") + ".log")

function Write-Log([string]$text, [string]$color = "") {
    if ($color) { Write-Host $text -ForegroundColor $color } else { Write-Host $text }
    Add-Content -Path $log -Value $text -Encoding UTF8
}

function Read-Config([string]$path) {
    return Get-Content $path -Raw -Encoding UTF8 | ConvertFrom-Json
}

# One job: config file, history folders (empty = the config's own folder), label.
function New-Job([string]$label, [string]$config, [string[]]$historyConfigs) {
    return [pscustomobject]@{ Label = $label; Config = (Join-Path $root $config); HistoryConfigs = $historyConfigs }
}

$jobs = @(
    (New-Job "R = 20: exp1 + exp7 (random) vs exp2 + exp4 + exp6 (k-means)" "configs\exp1_spot.json" @("configs\exp1_spot.json", "configs\exp2_spot_kmeans.json", "configs\exp4_spot_kmeans_b5_20.json", "configs\exp6_spot_kmeans_per_chain.json", "configs\exp7_spot_random_long.json")),
    (New-Job "R = 30: exp3 vs exp5 (random vs k-means start)" "configs\exp3_spot_R30.json" @("configs\exp3_spot_R30.json", "configs\exp5_spot_R30_kmeans.json")),
    (New-Job "exp1_spot"                   "configs\exp1_spot.json"                   @()),
    (New-Job "exp2_spot_kmeans"            "configs\exp2_spot_kmeans.json"            @()),
    (New-Job "exp3_spot_R30"               "configs\exp3_spot_R30.json"               @()),
    (New-Job "exp4_spot_kmeans_b5_20"      "configs\exp4_spot_kmeans_b5_20.json"      @()),
    (New-Job "exp5_spot_R30_kmeans"        "configs\exp5_spot_R30_kmeans.json"        @()),
    (New-Job "exp6_spot_kmeans_per_chain"  "configs\exp6_spot_kmeans_per_chain.json"  @()),
    (New-Job "exp7_spot_random_long"       "configs\exp7_spot_random_long.json"       @()),
    (New-Job "final run"                   "config.json"                              @())
)
if ($Only.Count -gt 0) {
    $jobs = @($jobs | Where-Object { $label = $_.Label; @($Only | Where-Object { $label -like "*$_*" }).Count -gt 0 })
}

Write-Log "Log-posterior: $($jobs.Count) jobs, $Threads Julia threads. Log: $log"
$results = @()
$t00 = Get-Date
foreach ($job in $jobs) {
    Write-Log ""
    Write-Log "##### $($job.Label)  $(Get-Date -Format s)" "Yellow"
    if (-not (Test-Path $job.Config)) {
        Write-Log "Config not found: $($job.Config). Skipped." "Red"
        $results += "$($job.Label) : SKIPPED (no config)"
        continue
    }
    $cfg = Read-Config $job.Config
    Write-Log "Config: $($job.Config)"

    # history folders to read: those of the listed configs (compare mode) or of this config
    $dirs = @()
    if ($job.HistoryConfigs.Count -gt 0) {
        foreach ($hc in $job.HistoryConfigs) {
            $hcPath = Join-Path $root $hc
            if (Test-Path $hcPath) { $dirs += (Read-Config $hcPath).paths.path_to_history_files }
            else { Write-Log "Config not found, left out of the comparison: $hcPath" "Red" }
        }
    } else {
        $dirs += $cfg.paths.path_to_history_files
    }
    # relative paths in a config start from post-processing
    $exists = { param($d) (Test-Path (Join-Path $post $d)) -or (Test-Path $d) }
    $missing = @($dirs | Where-Object { -not (& $exists $_) })
    $dirs = @($dirs | Where-Object { & $exists $_ })
    if ($missing.Count -gt 0) { Write-Log "History folder not found (not run yet?), left out: $($missing -join ', ')" "Red" }
    $minDirs = if ($job.HistoryConfigs.Count -gt 0) { 2 } else { 1 }
    if ($dirs.Count -lt $minDirs) {
        Write-Log "Nothing to compare. Skipped." "Red"
        $results += "$($job.Label) : SKIPPED (histories not found)"
        continue
    }
    $juliaArgs = @("-t", "$Threads", "log_posterior.jl")
    if ($job.HistoryConfigs.Count -gt 0) { $juliaArgs += $dirs }
    Write-Log "post-processing> julia $($juliaArgs -join ' ')" "Cyan"

    $t0 = Get-Date
    $env:COCLUST_CONFIG = $job.Config        # read by post-processing/utils.jl
    Push-Location $post
    try {
        & julia @juliaArgs 2>&1 | ForEach-Object { Write-Log "$_" }
        $code = $LASTEXITCODE
    } finally {
        Pop-Location
        Remove-Item Env:COCLUST_CONFIG -ErrorAction SilentlyContinue
    }
    $minutes = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    if ($code -eq 0) {
        $suffix = if ($job.HistoryConfigs.Count -gt 0) { "_compare" } else { "" }
        $diag = [System.IO.Path]::GetFullPath((Join-Path $post $cfg.paths.path_to_diagnostics))
        $figs = [System.IO.Path]::GetFullPath((Join-Path $post $cfg.paths.path_to_final_figures))
        Write-Log "OK after $minutes min" "Green"
        $results += "$($job.Label) : OK, $minutes min"
        $results += "      $diag\log_posterior$($suffix)_summary.csv"
        $results += "      $figs\log_posterior$($suffix)_traces.png"
    } else {
        Write-Log "FAILED (exit code $code) after $minutes min" "Red"
        $results += "$($job.Label) : FAILED (exit code $code)"
    }
}

Write-Log ""
Write-Log "Summary ($([math]::Round(((Get-Date) - $t00).TotalMinutes, 1)) min):"
$results | ForEach-Object { Write-Log "   $_" }
Write-Log "Log: $log"
