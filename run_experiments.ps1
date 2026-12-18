# Runs several experiments one after the other: for each config file, the whole
# run_final.ps1 (sampler + post-processing). Run from the repository root:
#     powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1
#     powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1 -Threads 8
#     powershell -ExecutionPolicy Bypass -File .\run_experiments.ps1 -Configs configs\exp2_spot_kmeans.json
# Default: every configs\exp*.json, in name order. If one experiment fails, the next one
# still runs. Every experiment has its own log (logs\final_<config name>_<timestamp>.log);
# the start, end and result of each are also written to logs\experiments_<timestamp>.log.
param(
    [int]$Threads = 4,
    [string[]]$Configs = @()
)

$root = $PSScriptRoot
if ($Configs.Count -eq 0) {
    $Configs = Get-ChildItem (Join-Path $root "configs") -Filter "exp*.json" | Sort-Object Name | ForEach-Object { $_.FullName }
} else {
    $Configs = $Configs | ForEach-Object { (Resolve-Path $_ -ErrorAction Stop).Path }
}
if ($Configs.Count -eq 0) { Write-Host "No config files found." -ForegroundColor Red; exit 1 }

$logDir = Join-Path $root "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null
$log = Join-Path $logDir ("experiments_" + (Get-Date -Format "yyyy-MM-dd_HH-mm-ss") + ".log")
function Write-Log([string]$text, [string]$color = "") {
    if ($color) { Write-Host $text -ForegroundColor $color } else { Write-Host $text }
    Add-Content -Path $log -Value $text -Encoding UTF8
}

Write-Log "Experiments ($($Configs.Count)):"
$Configs | ForEach-Object { Write-Log "   $_" }

$results = @()
foreach ($c in $Configs) {
    $name = [System.IO.Path]::GetFileNameWithoutExtension($c)
    $t0 = Get-Date
    Write-Log ""
    Write-Log "##### $name  started $(Get-Date -Format s)" "Yellow"
    & powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $root "run_final.ps1") -Threads $Threads -Config $c
    $code = $LASTEXITCODE
    $minutes = [math]::Round(((Get-Date) - $t0).TotalMinutes, 1)
    $status = if ($code -eq 0) { "OK" } else { "FAILED (exit code $code)" }
    Write-Log "##### $name  $status after $minutes min" $(if ($code -eq 0) { "Green" } else { "Red" })
    $results += "$name : $status, $minutes min"
}

Write-Log ""
Write-Log "Summary:"
$results | ForEach-Object { Write-Log "   $_" }
