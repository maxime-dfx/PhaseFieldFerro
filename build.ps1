param(
    [switch]$Test,
    [switch]$Clean
)

$ErrorActionPreference = "Stop"

# Configuration de l'environnement MSYS2 / MinGW64
$env:PATH = "C:\msys64\mingw64\bin;C:\msys64\usr\bin;" + $env:PATH

$projectRoot = $PSScriptRoot
if ((Split-Path $projectRoot -Leaf) -eq "build") {
    $projectRoot = Split-Path $projectRoot -Parent
}
$buildDir = Join-Path $projectRoot "build"

if (-not (Test-Path $buildDir)) {
    Write-Host "[CMAKE] Création du dossier build et configuration initiale..." -ForegroundColor Cyan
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
        Write-Host "[ERREUR] Échec de la compilation." -ForegroundColor Red
        exit 1
    }

    Write-Host "[BUILD] Compilation réussie avec succès !" -ForegroundColor Green

    if ($Test) {
        Write-Host "[TEST] Lancement de la suite de tests CTest..." -ForegroundColor Magenta
        ctest -j8 --output-on-failure
    }
} finally {
    Pop-Location
}
