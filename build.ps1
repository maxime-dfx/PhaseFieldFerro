param(
    [switch]$Test,
    [switch]$Clean,
    [string]$MsysRoot = "C:\msys64"
)

$ErrorActionPreference = "Stop"

# MSYS2 / UCRT64 toolchain environment (matches GitHub Actions CI)
$ucrtBin = Join-Path $MsysRoot "ucrt64\bin"
$usrBin  = Join-Path $MsysRoot "usr\bin"
if (Test-Path $ucrtBin) {
    $env:PATH = "$ucrtBin;$usrBin;" + $env:PATH
}

$projectRoot = $PSScriptRoot
if ((Split-Path $projectRoot -Leaf) -eq "build") {
    $projectRoot = Split-Path $projectRoot -Parent
}
$buildDir = Join-Path $projectRoot "build"

if (-not (Test-Path $buildDir)) {
    Write-Host "[CMAKE] Creation du dossier build et configuration initiale..." -ForegroundColor Cyan
    New-Item -ItemType Directory -Path $buildDir | Out-Null
    Push-Location $buildDir
    try {
        cmake -G Ninja -DCMAKE_BUILD_TYPE=Release ..
    } finally {
        Pop-Location
    }
}

Push-Location $buildDir
try {
    if ($Clean) {
        Write-Host "[BUILD] Nettoyage..." -ForegroundColor Yellow
        ninja clean
    }

    Write-Host "[BUILD] Compilation de PhaseFieldFerro avec Ninja..." -ForegroundColor Cyan
    ninja

    if ($LASTEXITCODE -ne 0) {
        Write-Host "[ERREUR] Echec de la compilation." -ForegroundColor Red
        exit 1
    }

    Write-Host "[BUILD] Compilation reussie !" -ForegroundColor Green

    if ($Test) {
        Write-Host "[TEST] Lancement de la suite de tests CTest..." -ForegroundColor Magenta
        if (-not $env:OPENBLAS_NUM_THREADS) { $env:OPENBLAS_NUM_THREADS = "1" }
        ctest -j4 --output-on-failure
    }
} finally {
    Pop-Location
}
