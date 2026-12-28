param(
    [string]$Config = "input\config.toml"
)

$ErrorActionPreference = "Stop"

# Configuration de l'environnement MSYS2 / MinGW64
$env:PATH = "C:\msys64\mingw64\bin;C:\msys64\usr\bin;" + $env:PATH

$projectRoot = $PSScriptRoot
if ((Split-Path $projectRoot -Leaf) -eq "build") {
    $projectRoot = Split-Path $projectRoot -Parent
}

$buildDir = Join-Path $projectRoot "build"
$exePath = Join-Path $buildDir "PhaseFieldFerro.exe"

if (-not (Test-Path $exePath)) {
    Write-Host "[ERREUR] L'exécutable PhaseFieldFerro.exe n'existe pas encore." -ForegroundColor Red
    Write-Host "Veuillez exécuter .\build.ps1 au préalable pour compiler le code." -ForegroundColor Yellow
    exit 1
}

# Résolution propre du chemin de configuration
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
