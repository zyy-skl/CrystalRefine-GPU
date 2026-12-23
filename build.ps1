<#
.SYNOPSIS
Build XtalRefine.exe from source for Windows x64.
.EXAMPLE
.\build.ps1 -NvrtcDirectory 'C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.9\bin'
.EXAMPLE
.\build.ps1 -CpuOnly
#>
[CmdletBinding(DefaultParameterSetName='CUDA')]
param(
    [Parameter(ParameterSetName='CUDA')][string]$NvrtcDirectory,
    [Parameter(ParameterSetName='CPU',Mandatory=$true)][switch]$CpuOnly
)
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
$compiler = Join-Path $env:WINDIR 'Microsoft.NET\Framework64\v4.0.30319\csc.exe'
if (!(Test-Path -LiteralPath $compiler -PathType Leaf)) {
    throw 'Install the Windows x64 .NET Framework 4.x compiler.'
}
if (!$CpuOnly) {
    if (!$NvrtcDirectory -and $env:CUDA_PATH) {
        $NvrtcDirectory = Join-Path $env:CUDA_PATH 'bin'
    }
    if (!$NvrtcDirectory -or !(Test-Path -LiteralPath (Join-Path $NvrtcDirectory 'nvrtc64_120_0.dll') -PathType Leaf)) {
        throw 'Supply -NvrtcDirectory pointing to CUDA 12.8 or 12.9 bin, set CUDA_PATH, or request a CPU build with -CpuOnly.'
    }
    $NvrtcDirectory = (Get-Item -LiteralPath $NvrtcDirectory).FullName
}
$sources = @(Get-ChildItem -LiteralPath (Join-Path $root 'src') -Filter '*.cs' -File |
             Sort-Object Name | ForEach-Object FullName)
$kernelSource = Join-Path $root 'src\kernels.cu'
$exe = Join-Path $root 'XtalRefine.exe'
$stage = Join-Path $root ('.xtr-build-' + [Guid]::NewGuid().ToString('N'))
$bootstrap = Join-Path $stage 'Compiler.exe'
$candidate = Join-Path $stage 'XtalRefine.exe'
$previous = Join-Path $stage 'previous.exe'
$options = @('/nologo','/codepage:65001','/optimize+','/platform:x64','/target:exe',
             ('/resource:' + $kernelSource + ',KernelSource'))
$outputs = @($bootstrap,$candidate,$previous)
[void][IO.Directory]::CreateDirectory($stage)
try {
    # Always create every native image from this checkout. Old cubins beside
    # the executable are never used by the build or loaded by the runtime.
    if (!$CpuOnly) {
        $kernelHash = (Get-FileHash -LiteralPath $kernelSource -Algorithm SHA256).Hash
        & $compiler @options ('/out:' + $bootstrap) @sources
        if ($LASTEXITCODE -ne 0) { throw 'Bootstrap compilation failed.' }
        foreach ($sm in @(86,89,120)) {
            $image = Join-Path $stage ("kernel_sm$sm.cubin")
            $outputs += $image
            & $bootstrap --compile-kernel $image $NvrtcDirectory $sm
            if ($LASTEXITCODE -ne 0 -or !(Test-Path -LiteralPath $image -PathType Leaf)) {
                throw "Kernel compilation failed for sm_$sm."
            }
            $options += ('/resource:' + $image + ",KernelImage_sm$sm")
        }
        if ($kernelHash -ne (Get-FileHash -LiteralPath $kernelSource -Algorithm SHA256).Hash) {
            throw 'kernels.cu changed during compilation. Run the build again.'
        }
    }
    & $compiler @options ('/out:' + $candidate) @sources
    if ($LASTEXITCODE -ne 0) { throw 'XtalRefine compilation failed.' }
    if (Test-Path -LiteralPath $exe -PathType Leaf) {
        # Windows PowerShell coerces a null backup path to an empty string.
        [IO.File]::Replace($candidate,$exe,$previous)
    } else {
        [IO.File]::Move($candidate,$exe)
    }
    $kind = if ($CpuOnly) { 'CPU only' } else { 'CPU and sm_86, sm_89, sm_120' }
    Write-Output "Built $exe ($kind)"
} finally {
    foreach ($file in $outputs) {
        if (Test-Path -LiteralPath $file -PathType Leaf) {
            Remove-Item -LiteralPath $file -Force
        }
    }
    [IO.Directory]::Delete($stage)
}
