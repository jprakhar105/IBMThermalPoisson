<#
.SYNOPSIS
    Zero-setup Windows PowerShell build & test script for IBMThermalPoisson.

.DESCRIPTION
    Automatically locates CMake, g++ (MinGW/MSYS2/WinLibs), clang++, or MSVC cl
    on PATH or in standard Windows install directories, compiles ibm_thermal_cli.exe
    and ibm_thermal_tests.exe, and runs the 2D/3D verification test suite.

.EXAMPLE
    .\build.ps1
    .\build.ps1 -SkipTests
#>
param(
    [switch]$SkipTests
)

$ErrorActionPreference = "Stop"

$LibSources = @(
    "src/geometry.cpp",
    "src/geometry3d.cpp",
    "src/mesh.cpp",
    "src/mesh3d.cpp",
    "src/finite_element.cpp",
    "src/finite_element3d.cpp",
    "src/sparse_matrix.cpp",
    "src/linear_solver.cpp",
    "src/assembler.cpp",
    "src/solver.cpp",
    "src/solver3d.cpp",
    "src/io.cpp"
)

function Find-Executable([string]$Name, [string[]]$ExtraDirs) {
    $cmd = Get-Command $Name -ErrorAction SilentlyContinue
    if ($cmd) { return $cmd.Source }
    foreach ($dir in $ExtraDirs) {
        $candidate = Join-Path $dir $Name
        if (Test-Path $candidate) { return $candidate }
    }
    # Fallback: check WinGet installed packages (e.g. WinLibs MinGW)
    $wingetRoot = Join-Path $env:LOCALAPPDATA "Microsoft\WinGet\Packages"
    if (Test-Path $wingetRoot) {
        $found = Get-ChildItem -Path $wingetRoot -Filter $Name -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1
        if ($found) { return $found.FullName }
    }
    return $null
}

$CommonCompilerDirs = @(
    "C:\msys64\ucrt64\bin",
    "C:\msys64\mingw64\bin",
    "C:\mingw64\bin",
    "C:\MinGW\bin",
    "C:\WinLibs\mingw64\bin",
    "C:\TDM-GCC-64\bin",
    "C:\Program Files\LLVM\bin",
    "C:\Program Files\CMake\bin",
    "$env:LOCALAPPDATA\Programs\Microsoft VS Code\bin",
    "$env:USERPROFILE\scoop\shims"
)

$cmake = Find-Executable "cmake.exe" $CommonCompilerDirs
$gpp   = Find-Executable "g++.exe"   $CommonCompilerDirs
$clang = Find-Executable "clang++.exe" $CommonCompilerDirs

if (-not (Test-Path "build")) {
    New-Item -ItemType Directory -Path "build" | Out-Null
}

if ($gpp) {
    Write-Host "Using g++: $gpp" -ForegroundColor Cyan
    $gppDir = Split-Path $gpp -Parent
    $env:PATH = "$gppDir;$env:PATH"

    $flags = @("-std=c++17", "-O3", "-static", "-Wall", "-Wextra", "-Iinclude")
    Write-Host "Building build\ibm_thermal_cli.exe ..."
    & $gpp @flags @LibSources "src/main.cpp" -o "build\ibm_thermal_cli.exe" -lpsapi
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

    if (-not $SkipTests) {
        Write-Host "Building build\ibm_thermal_tests.exe ..."
        & $gpp @flags @LibSources "tests/test_suite.cpp" -o "build\ibm_thermal_tests.exe" -lpsapi
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

        Write-Host "`nRunning 2D & 3D test suite..." -ForegroundColor Green
        & ".\build\ibm_thermal_tests.exe"
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
}
elseif ($clang) {
    Write-Host "Using clang++: $clang" -ForegroundColor Cyan
    $flags = @("-std=c++17", "-O3", "-Wall", "-Wextra", "-Iinclude")
    Write-Host "Building build\ibm_thermal_cli.exe ..."
    & $clang @flags @LibSources "src/main.cpp" -o "build\ibm_thermal_cli.exe" -lpsapi
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

    if (-not $SkipTests) {
        Write-Host "Building build\ibm_thermal_tests.exe ..."
        & $clang @flags @LibSources "tests/test_suite.cpp" -o "build\ibm_thermal_tests.exe" -lpsapi
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

        Write-Host "`nRunning 2D & 3D test suite..." -ForegroundColor Green
        & ".\build\ibm_thermal_tests.exe"
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
}
elseif ($cmake) {
    Write-Host "Using CMake: $cmake" -ForegroundColor Cyan
    & $cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    & $cmake --build build --config Release --parallel
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    if (-not $SkipTests) {
        $ctest = Join-Path (Split-Path $cmake -Parent) "ctest.exe"
        & $ctest --test-dir build -C Release --output-on-failure
        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    }
}
else {
    Write-Host "`nNo C++17 compiler (g++, clang++, or CMake) was found on this machine." -ForegroundColor Red
    Write-Host "Install MinGW g++ quickly via winget, then re-run .\build.ps1:" -ForegroundColor Yellow
    Write-Host "  winget install -e --id BrechtSanders.WinLibs.POSIX.UCRT"
    Write-Host "Or install CMake + Visual Studio Build Tools:" -ForegroundColor Yellow
    Write-Host "  winget install -e --id Kitware.CMake"
    exit 1
}

Write-Host "`nBuild succeeded! Launch the Web GUI with:" -ForegroundColor Green
Write-Host "  python gui/server.py"
