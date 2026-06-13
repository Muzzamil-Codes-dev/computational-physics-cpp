# build_and_run.ps1
# Compile (and, for Q2/Q3, run) a single C++ source file with the include paths
# this project needs. The VS Code build task calls this; you can also run it from
# a terminal, e.g.:
#     powershell -ExecutionPolicy Bypass -File build_and_run.ps1 -File Q3\q3.cpp
param(
    [Parameter(Mandatory = $true)][string]$File
)

$root  = $PSScriptRoot
$build = Join-Path $root "build"
New-Item -ItemType Directory -Force -Path $build | Out-Null

$name  = [System.IO.Path]::GetFileNameWithoutExtension($File)
$out   = Join-Path $build "$name.exe"
$flags = @("-std=c++17", "-g", "-Wall", "-I$root", "-I$root/Q1")

# Q4 programs (the ODE simulations) depend on the shared RK4 integrator.
$srcs = @($File)
if ($File -match "(^|[\\/])Q4[\\/]") { $srcs += (Join-Path $root "rk4.cpp") }

Write-Host "Compiling $name ..." -ForegroundColor Cyan
& g++ @flags @srcs -o $out
if ($LASTEXITCODE -ne 0) {
    Write-Host "Build failed (see errors above)." -ForegroundColor Red
    Write-Host "Note: header-only files (.hpp) and library files with no main() " -ForegroundColor DarkYellow
    Write-Host "(Q2/interp.cpp, Q3/secant.cpp) are not meant to be run directly." -ForegroundColor DarkYellow
    exit 1
}
Write-Host "Build OK -> build\$name.exe`n" -ForegroundColor Green

if ($File -match "(^|[\\/])Q4[\\/]") {
    Write-Host "This Q4 program takes command-line arguments, so it is built but not auto-run." -ForegroundColor Yellow
    Write-Host "Run it from the terminal, for example:" -ForegroundColor Yellow
    Write-Host "    .\build\$name.exe 100 100"
} else {
    Write-Host "----- program output -----" -ForegroundColor DarkGray
    & $out
}
