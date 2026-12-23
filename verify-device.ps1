<#
.SYNOPSIS
Run an isolated synthetic refinement and optionally compare a real GPU to the CPU.
.EXAMPLE
.\verify-device.ps1 -RequireGpu
#>
[CmdletBinding()]
param([switch]$RequireGpu, [string]$OutputDirectory)
$ErrorActionPreference = 'Stop'
$exe = Join-Path $PSScriptRoot 'XtalRefine.exe'
$sample = Join-Path $PSScriptRoot 'examples\twin.ins'
if (!$OutputDirectory) {
    $OutputDirectory = Join-Path ([IO.Path]::GetTempPath()) ('XtalRefine-test-' + [guid]::NewGuid().ToString('N'))
}
$OutputDirectory = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($OutputDirectory)
if (Test-Path -LiteralPath $OutputDirectory) { throw 'Choose a new output directory.' }
[void][IO.Directory]::CreateDirectory($OutputDirectory)
Write-Output "Test files in $OutputDirectory"
$version = & $exe --version
if ($LASTEXITCODE -ne 0 -or $version -ne 'XtalRefine 0.14.0-beta.1') { throw 'Unexpected build.' }
$targets = & $exe --list-targets
Write-Output $targets
function Invoke-XtalSample([string]$Backend) {
    $stem = Join-Path $OutputDirectory $Backend
    $text = & $exe $sample --backend $Backend --cycles 20 --cif --require-convergence --output $stem
    $code = $LASTEXITCODE
    $text | Set-Content -LiteralPath ($stem + '.log') -Encoding UTF8
    if ($code -ne 0) { throw "Test failed on $Backend. Check $stem.log" }
    $state = Get-Content -LiteralPath ($stem + '.uncertainty-summary.json') -Raw -Encoding UTF8 | ConvertFrom-Json
    $pars = Import-Csv -LiteralPath ($stem + '.parameters.csv') -Encoding UTF8
    $row = @($pars | Where-Object { $_.parameter -eq 'BASF1' })
    if ($row.Count -ne 1) { throw "No unique BASF1 result for $Backend" }
    $basf = [double]::Parse($row[0].value,[Globalization.CultureInfo]::InvariantCulture)
    if ($state.termination_reason -ne 'shift_tests_passed' -or $state.covariance_valid -ne $true -or
        $state.accepted_cycles -ne 20 -or !([math]::Abs($basf - 0.35) -lt 1e-4)) {
        throw "Unexpected twin fraction, covariance or termination on $Backend"
    }
    $label = @($text | Where-Object {$_ -like 'XtalRefine *'})[0]
    if (!$label) { throw 'Missing engine banner.' }
    if ($Backend -eq 'cpu' -and $label -notmatch 'CPU FP64') { throw 'Expected CPU.' }
    if ($Backend -eq 'gpu' -and $label -notmatch 'CUDA FP64') { throw 'Expected a native GPU run.' }
    return [pscustomobject]@{requested=$Backend;engine=$label;basf=$basf;status=$state.termination_reason}
}
$cpu = Invoke-XtalSample 'cpu'
$second = if ($RequireGpu) { Invoke-XtalSample 'gpu' } else { Invoke-XtalSample 'auto' }
$delta = [math]::Abs($cpu.basf - $second.basf)
if (!($delta -lt 1e-7)) { throw 'The twin fractions differ by at least 1e-7.' }
$report = [ordered]@{version=$version;targets=$targets;reference=$cpu;tested=$second;absolute_difference=$delta}
if ($second.engine -match 'CUDA FP64') {
    $report['device'] = & $exe --device-info
    if ($LASTEXITCODE -ne 0) { throw 'Cannot confirm the GPU identity.' }
    $report['device'] | Write-Output
    # A two-parameter BASF fit alone does not exercise the large matrix path.
    $capacity = Join-Path $OutputDirectory 'capacity'
    $details = & $exe --capacity-test $capacity
    $code = $LASTEXITCODE
    $details | Set-Content -LiteralPath (Join-Path $OutputDirectory 'capacity.log') -Encoding UTF8
    $result = Join-Path $capacity 'capacity-validation.txt'
    if ($code -ne 0 -or !(Test-Path -LiteralPath $result -PathType Leaf)) {
        throw 'GPU capacity test failed. Check capacity.log and capacity/capacity-validation.txt.'
    }
    $check = Get-Content -LiteralPath $result -Encoding UTF8
    if ($check -notcontains 'RESULT: PASS' -or @($check -match 'PASS: .*Ozaki-7').Count -lt 3) {
        throw 'Incomplete GPU normal-equation checks. Inspect capacity/capacity-validation.txt.'
    }
    # PowerShell 5.1 attaches path and provider metadata to Get-Content lines.
    # Serialize fresh strings only so the report can be shared without paths.
    $report['capacity'] = @($check | Where-Object {$_ -match 'GPU=|Windowed \(chunk=|PASS: .*Ozaki-7|^RESULT:'} |
        ForEach-Object { $_.ToString().Trim() })
    Write-Output 'PASS  541-parameter CPU/GPU and windowed Ozaki-7 checks'
} else {
    Write-Warning 'CPU fallback. No GPU was tested.'
}
$report | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $OutputDirectory 'device-test.json') -Encoding UTF8
Write-Output ("PASS  {0}  BASF1={1}  |difference|={2}" -f $second.engine,$second.basf,$delta)

