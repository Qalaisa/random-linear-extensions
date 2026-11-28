param(
    [int]$FirstOrder = 3,
    [int]$LastOrder = 11,
    [int]$EndpointBound = 100,
    [switch]$Exact,
    [switch]$RigidEnds,
    [int]$Parallelism = [Environment]::ProcessorCount,
    [string]$LogPath = '',
    [int]$ThresholdNumerator = 1,
    [int]$ThresholdDenominator = 3,
    [int]$MinimumEndpoint = 0,
    [int]$MinimumEndpointSum = 0,
    [switch]$StableEnds,
    [int]$MaximumAntichainEnds = 2
)

$ErrorActionPreference = 'Stop'
Add-Type -LiteralPath (Join-Path $PSScriptRoot 'enumeration.cs') -CompilerOptions '/optimize+'
if ($LogPath) {
    $LogPath = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($LogPath)
}
[SmallDefectAudit]::Run($FirstOrder, $LastOrder, $MinimumEndpoint, $EndpointBound, $MinimumEndpointSum,
    $ThresholdNumerator, $ThresholdDenominator, $Exact.IsPresent, $RigidEnds.IsPresent, $StableEnds.IsPresent,
    $MaximumAntichainEnds, $Parallelism, $LogPath)
