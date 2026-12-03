param(
    [string]$Compiler = 'C:\rtools45\x86_64-w64-mingw32.static.posix\bin\g++.exe',
    [switch]$DebugBuild
)
$ErrorActionPreference = 'Stop'
$projectRoot = $PSScriptRoot
if (-not (Test-Path -LiteralPath $Compiler)) { throw "C++ compiler not found: $Compiler" }
$buildDirectory = Join-Path $projectRoot 'build'
New-Item -ItemType Directory -Path $buildDirectory -Force | Out-Null
$optimization = if ($DebugBuild) { '-O0' } else { '-O3' }
$arguments = @('-std=c++17', $optimization, '-g', '-Wall', '-Wextra', '-Wpedantic',
    '-DNOJIT', '-DLZMA_API_STATIC', '-static', '-pthread',
    '-I', (Join-Path $projectRoot 'include'),
    '-I', (Join-Path $projectRoot 'third_party\libzpaq'),
    (Join-Path $projectRoot 'src\main.cpp'),
    (Join-Path $projectRoot 'src\codec.cpp'),
    (Join-Path $projectRoot 'src\fastq.cpp'),
    (Join-Path $projectRoot 'src\archive.cpp'),
    (Join-Path $projectRoot 'third_party\libzpaq\libzpaq.cpp'),
    '-llzma', '-ladvapi32', '-o', (Join-Path $buildDirectory 'mzpaq.exe'))
$previousPath = $env:PATH
try {
    $env:PATH = (Split-Path -Parent $Compiler) + ';' + $previousPath
    & $Compiler @arguments
    if ($LASTEXITCODE -ne 0) { throw "Build failed with exit code $LASTEXITCODE" }
} finally {
    $env:PATH = $previousPath
}
Write-Output "Built $(Join-Path $buildDirectory 'mzpaq.exe')"
