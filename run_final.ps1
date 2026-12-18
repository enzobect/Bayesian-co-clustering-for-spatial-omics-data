# Final run: beta sweep sampler + full post-processing, with the settings of config.json.
# Run from the repository root:
#     powershell -ExecutionPolicy Bypass -File .\run_final.ps1                # 4 Julia threads
#     powershell -ExecutionPolicy Bypass -File .\run_final.ps1 -Threads 8
#     powershell -ExecutionPolicy Bypass -File .\run_final.ps1 -SkipSampler   # post-processing only
#     powershell -ExecutionPolicy Bypass -File .\run_final.ps1 -Config configs\exp1_spot.json
# -Config: use that file instead of config.json (passed to Julia as COCLUST_CONFIG).
# Stops at the first step that fails. The output of every step is also written to
# logs\final_<config name>_<timestamp>.log.
param(
    [int]$Threads = 4,
    [switch]$SkipSampler,
    [string]$Config = ""
)

[Console]::OutputEncoding = [System.Text.Encoding]::UTF8   # Julia prints UTF-8 (Greek letters)
$root = $PSScriptRoot
$logDir = Join-Path $root "logs"
New-Item -ItemType Directory -Force $logDir | Out-Null

$name = "config"
if ($Config) {
    $Config = (Resolve-Path $Config -ErrorAction Stop).Path
    $env:COCLUST_CONFIG = $Config        # read by simulation_gpu.jl and post-processing/utils.jl
    $name = [System.IO.Path]::GetFileNameWithoutExtension($Config)
} else {
    Remove-Item Env:COCLUST_CONFIG -ErrorAction SilentlyContinue
    $Config = Join-Path $root "config.json"
}
$log = Join-Path $logDir ("final_" + $name + "_" + (Get-Date -Format "yyyy-MM-dd_HH-mm-ss") + ".log")

function Write-Log([string]$text, [string]$color = "") {
    if ($color) { Write-Host $text -ForegroundColor $color } else { Write-Host $text }
    Add-Content -Path $log -Value $text -Encoding UTF8
}

Write-Log "Config: $Config"

function Invoke-Step([string]$folder, [string[]]$juliaArgs, [string]$what) {
    Write-Log ""
    Write-Log "=== $what  ($folder> julia $($juliaArgs -join ' '))  $(Get-Date -Format s)" "Cyan"
    Push-Location (Join-Path $root $folder)
    try {
        # stderr (Julia warnings) merged into the output, as plain text
        & julia @juliaArgs 2>&1 | ForEach-Object { Write-Log "$_" }
        $code = $LASTEXITCODE
    } finally {
        Pop-Location
    }
    if ($code -ne 0) {
        Write-Log "Step failed (exit code $code): $what. Log: $log" "Red"
        exit $code
    }
}

$t = @("-t", "$Threads")
$sim = "Pott's Model simulation"
$post = "post-processing"

if (-not $SkipSampler) {
    Invoke-Step $sim  ($t + "simulation_gpu.jl")              "1/7 sampler (every beta, every chain)"
}
Invoke-Step $post ($t + "gene_moran.jl")                      "2/7 Moran's I of the genes"
Invoke-Step $post ($t + @("colormap.jl", "chains"))           "3/7 colormap, every chain separately"
Invoke-Step $post ($t + @("colormap.jl", "merged"))           "4/7 colormap, chains merged per beta"
Invoke-Step $post ($t + @("caterpillar.jl", "merged"))        "5/7 trace plots per beta"
Invoke-Step $post @("beta_sweep.jl")                          "6/7 comparison across beta"
Invoke-Step $post ($t + "convergence.jl")                     "7/7 convergence between chains"

Write-Log ""
Write-Log "Final run completed. Log: $log" "Green"
