param(
    [string]$Config = "input\config.toml",
    [string]$MsysRoot = "C:\msys64"
)

$ErrorActionPreference = "Stop"

# MSYS2 / UCRT64 runtime libraries (matches GitHub Actions CI)
$ucrtBin = Join-Path $MsysRoot "ucrt64\bin"
$usrBin  = Join-Path $MsysRoot "usr\bin"
if (Test-Path $ucrtBin) {
    $env:PATH = "$ucrtBin;$usrBin;" + $env:PATH
}
if (-not $env:OPENBLAS_NUM_THREADS) { $env:OPENBLAS_NUM_THREADS = "1" }

$projectRoot = $PSScriptRoot
if ((Split-Path $projectRoot -Leaf) -eq "build") {
    $projectRoot = Split-Path $projectRoot -Parent
}

$buildDir = Join-Path $projectRoot "build"
$exePath  = Join-Path $buildDir "PhaseFieldFerro.exe"

if (-not (Test-Path $exePath)) {
    Write-Host "[ERREUR] L'executable PhaseFieldFerro.exe n'existe pas encore." -ForegroundColor Red
    Write-Host "Veuillez executer .\build.ps1 au prealable pour compiler le code." -ForegroundColor Yellow
    exit 1
}

# Resolution propre du chemin de configuration
$configPath = $Config
if (-not [System.IO.Path]::IsPathRooted($configPath)) {
    if (Test-Path $configPath) {
        $configPath = (Resolve-Path $configPath).Path
    } elseif (Test-Path (Join-Path $projectRoot $configPath)) {
        $configPath = (Resolve-Path (Join-Path $projectRoot $configPath)).Path
    } elseif (Test-Path (Join-Path $projectRoot "input\$configPath")) {
        $configPath = (Resolve-Path (Join-Path $projectRoot "input\$configPath")).Path
    }
}

Write-Host "==========================================================" -ForegroundColor Green
Write-Host " Lancement de PhaseFieldFerro" -ForegroundColor Green
Write-Host " Configuration : $configPath" -ForegroundColor Cyan
Write-Host "==========================================================" -ForegroundColor Green

Push-Location $buildDir
try {
    & .\PhaseFieldFerro.exe $configPath
} finally {
    Pop-Location
}
