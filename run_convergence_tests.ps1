# Convergence tests, one command. Run from the repository root:
#     powershell -ExecutionPolicy Bypass -File .\run_convergence_tests.ps1
#     powershell -ExecutionPolicy Bypass -File .\run_convergence_tests.ps1 -Threads 8
# 1. exp6_spot_kmeans_per_chain: every chain starts from its OWN k-means partition
#    (R = 20, beta 2, 10, 33, 6000 iterations). Chains started apart: do they reach the
#    same mode (ARI, R-hat), and is it the mode of exp2 (log-posterior)?
# 2. exp7_spot_random_long: random starts, 10000 iterations (beta 2, 10). Do randomly
#    started chains ever climb to the k-means mode, or does the sampler stay stuck?
# 3. log-posterior: exp6 and exp7 alone, and every R = 20 run compared.
# Each experiment is a whole run_final.ps1 (sampler + post-processing), as in
# run_experiments.ps1; if one fails the next step still runs. Expected: about 5-6 h.
# Disk: about 9 GB (exp6) + 10 GB (exp7) of histories on D:. RAM: about 1.3 GB per
# running chain of exp7 (4 chains at a time: about 5 GB).
param(
    [int]$Threads = 4
)

$root = $PSScriptRoot
$t0 = Get-Date
Write-Host "Convergence tests started $(Get-Date -Format s)" -ForegroundColor Yellow

$configs = (Join-Path $root "configs\exp6_spot_kmeans_per_chain.json") + "," + (Join-Path $root "configs\exp7_spot_random_long.json")
& powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $root "run_experiments.ps1") -Threads $Threads -Configs $configs
$codeExp = $LASTEXITCODE

& powershell -NoProfile -ExecutionPolicy Bypass -File (Join-Path $root "run_log_posterior.ps1") -Threads $Threads `
    -Only "R = 20,exp6,exp7"
$codeLp = $LASTEXITCODE

$hours = [math]::Round(((Get-Date) - $t0).TotalHours, 1)
Write-Host ""
Write-Host "Convergence tests finished $(Get-Date -Format s), $hours h" -ForegroundColor Yellow
Write-Host "   experiments (exp6, exp7): exit code $codeExp  (details: logs\experiments_*.log)"
Write-Host "   log-posterior:            exit code $codeLp  (details: logs\log_posterior_*.log)"
