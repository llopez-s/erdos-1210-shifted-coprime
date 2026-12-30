# Rebuild the alternate candidate list in a fresh temporary directory.
# PowerShell 7.3+ (.NET 7 or later) and Python 3.10+.
param([switch]$SkipLarge)
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$work = [System.IO.Directory]::CreateTempSubdirectory('erdos1210-').FullName
Write-Output "Intermediate tables in $work"
Add-Type -Path (Join-Path $PSScriptRoot 'Independent.cs') -CompilerOptions '/optimize+'
Add-Type -Path (Join-Path $PSScriptRoot 'Clusters.cs') -CompilerOptions '/optimize+'
[Independent]::Prefix($work)
if (-not $SkipLarge) { [Independent]::Large() }
if ((Get-Content -LiteralPath (Join-Path $work 'small.txt')).Count -ne 2547) {
    throw 'Incorrect candidate count'
}
function Compare-IntegerRows($left, $right) {
    $different = Compare-Object (Get-Content -LiteralPath $left) (Get-Content -LiteralPath $right) -SyncWindow 0
    if ($different) { throw "Rows differ in $left and $right" }
}
Compare-IntegerRows (Join-Path $work 'flags_rebuilt.txt') (Join-Path $root 'flags1b.txt')
[Clusters]::Check($work)
Compare-IntegerRows (Join-Path $work 'star_pending.txt') (Join-Path $PSScriptRoot 'star_pending.txt')
python -I -S -B (Join-Path $PSScriptRoot 'exact.py')
if ($LASTEXITCODE -ne 0) { throw 'Exact verification failed' }
