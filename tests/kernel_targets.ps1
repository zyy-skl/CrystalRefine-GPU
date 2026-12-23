<#
.SYNOPSIS
Inspect an XtalRefine build without loading a CUDA driver. Run with -CpuOnly
for a CPU build. This is a packaging check, not an on-device numerical test.
#>
param(
    [string]$Executable = (Join-Path $PSScriptRoot '..\XtalRefine.exe'),
    [switch]$CpuOnly
)
$ErrorActionPreference = 'Stop'
$binary = (Get-Item -LiteralPath $Executable).FullName
$assembly = [Reflection.Assembly]::Load([IO.File]::ReadAllBytes($binary))
$type = $assembly.GetType('XtalRefine.Gpu', $true)
$targets = @()
if (!$CpuOnly) { $targets = @(86,89,120) }
$labels = @($targets | ForEach-Object { "sm_$_" })
if ($type.GetProperty('EmbeddedTargets').GetValue($null, $null) -ne ($labels -join ', ')) {
    throw 'The executable is missing one or more expected targets.'
}
foreach ($sm in @(0,75,80,86,87,89,90,100,120,121)) {
    if ($type.GetMethod('IsEmbeddedTarget').Invoke($null, @([int]$sm)) -ne ($sm -in $targets)) {
        throw "Wrong dispatch decision for sm_$sm."
    }
}
$resources = @($assembly.GetManifestResourceNames() | Where-Object { $_ -like 'KernelImage*' })
if ($resources.Count -ne $targets.Count) { throw 'Unexpected kernel image count.' }
foreach ($sm in $targets) {
    $name = "KernelImage_sm$sm"
    $stream = $assembly.GetManifestResourceStream($name)
    try {
        $header = New-Object byte[] 64
        if ($stream.Read($header,0,64) -ne 64 -or
            [BitConverter]::ToUInt32($header,0) -ne 0x464c457f -or $header[4] -ne 2 -or
            [BitConverter]::ToUInt16($header,18) -ne 190) {
            throw "$name is not a 64-bit CUDA ELF image."
        }
        # CUDA 12.8/12.9 ELF64 flags store the SM in the low byte for ABI 7
        # and in the second byte for ABI 8 (Blackwell).
        $offset = if ($header[8] -eq 7) { 48 } elseif ($header[8] -eq 8) { 49 } else {
            throw "Unexpected CUDA ELF ABI $($header[8]) for $name."
        }
        if ($header[$offset] -ne $sm) { throw "$name contains code for another architecture." }
        Write-Output "PASS sm_$sm native CUDA image, $($stream.Length) bytes"
    } finally {
        $stream.Dispose()
    }
}
Write-Output "PASS dispatch and resources, $($resources.Count) GPU targets"
