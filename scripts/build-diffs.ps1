[CmdletBinding()]
param(
    [Parameter(Mandatory = $false, Position = 0)]
    [ValidatePattern('^[A-Za-z0-9._/-]+$')]
    [string]$RoundBaseline,

    [Parameter(Mandatory = $false, Position = 1)]
    [ValidatePattern('^[A-Za-z0-9._/-]+$')]
    [string]$CumulativeBaseline
)

$ErrorActionPreference = 'Stop'
$launcher = Join-Path $PSScriptRoot 'run-in-wsl.ps1'

$cmd = 'bash ./scripts/build-diffs.sh'
if ($RoundBaseline) {
    $cmd += " $RoundBaseline"
    if ($CumulativeBaseline) {
        $cmd += " $CumulativeBaseline"
    }
} elseif ($CumulativeBaseline) {
    $cmd += " '' $CumulativeBaseline"
}

& $launcher $cmd
exit $LASTEXITCODE
