# build_all.ps1
# Build every runnable program in this project into .\build\ .
# Usage:  powershell -ExecutionPolicy Bypass -File build_all.ps1
$root  = $PSScriptRoot
$build = Join-Path $root "build"
New-Item -ItemType Directory -Force -Path $build | Out-Null

$flags = @("-std=c++17", "-O2", "-Wall", "-I$root", "-I$root/Q1")

# program name -> source file(s) (relative to the project root)
$targets = [ordered]@{
    "integrate"    = @("Q2/integrate.cpp")
    "q2_d"         = @("Q2/q2_d.cpp")
    "q2_integrate" = @("Q2/q2_integrate.cpp")
    "q2_interp"    = @("Q2/q2_interp.cpp")
    "q3"           = @("Q3/q3.cpp")
    "q3_rand"      = @("Q3/q3_rand.cpp")
    "q4"           = @("Q4/q4.cpp", "rk4.cpp")
    "q4_3body"     = @("Q4/q4_3body.cpp", "rk4.cpp")
    "trappist"     = @("Q4/trappist.cpp", "rk4.cpp")
}

$failed = 0
foreach ($name in $targets.Keys) {
    # Wrap in @(...) so a single-source target stays an array; otherwise the
    # later `@srcs` splat would explode the lone string character-by-character.
    $srcs = @($targets[$name] | ForEach-Object { Join-Path $root $_ })
    $out  = Join-Path $build "$name.exe"
    Write-Host "Building $name ..." -ForegroundColor Cyan
    & g++ @flags @srcs -o $out
    if ($LASTEXITCODE -ne 0) {
        Write-Host "  FAILED" -ForegroundColor Red
        $failed++
    } else {
        Write-Host "  OK -> build\$name.exe" -ForegroundColor Green
    }
}

Write-Host ""
if ($failed -eq 0) {
    Write-Host "All programs built successfully into build\" -ForegroundColor Green
} else {
    Write-Host "$failed program(s) failed to build." -ForegroundColor Red
    exit 1
}
