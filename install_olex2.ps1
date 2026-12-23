# Run from the unpacked program directory. The hook references this directory.
# Close Olex2 first. Use -WhatIf to preview, or -Uninstall to restore the old hook.
[CmdletBinding(SupportsShouldProcess)]
param(
    [Parameter(Mandatory=$true)][ValidateNotNullOrEmpty()][string]$Olex2Directory,
    [ValidateSet('auto','gpu','cpu')][string]$Backend = 'auto',
    [switch]$FullAudit,
    [switch]$NativeCompat,
    [switch]$Uninstall
)
$ErrorActionPreference = 'Stop'
$custom = Join-Path $Olex2Directory 'etc\scripts\customScripts.py'
if (-not (Test-Path -LiteralPath $custom -PathType Leaf)) {throw ("Olex2 customScripts.py not found: " + $custom)}
$custom = (Resolve-Path -LiteralPath $custom).ProviderPath
$raw = [IO.File]::ReadAllBytes($custom)
$bom = $raw.Length -ge 3 -and $raw[0] -eq 239 -and $raw[1] -eq 187 -and $raw[2] -eq 191
$encoding = [Text.UTF8Encoding]::new($bom, $true)
$offset = if ($bom) {3} else {0}
$content = $encoding.GetString($raw, $offset, $raw.Length - $offset)
$lf = [string][char]10
$newline = if ($content.Contains(([string][char]13 + $lf))) {[string][char]13 + $lf} else {$lf}
$start = '# BEGIN XtalRefine startup'
$end = '# END XtalRefine startup'
$prefix = '# XTR previous | '
$joinMarker = '# XTR inserted a line break before this block'

function Find-StartupSegment([string]$Text, [string]$Name) {
    $escaped = [regex]::Escape($Name)
    $markers = [regex]::Matches($Text, "(?m)^[ \t]*# (?:BEGIN|END) $escaped startup\b")
    if (!$markers.Count) {return $null}
    $match = [regex]::Match($Text, "(?ms)^# BEGIN $escaped startup[ \t]*\r?\n.*?^# END $escaped startup[ \t]*(?=\r?\n|\z)")
    if ($markers.Count -ne 2 -or !$match.Success) {
        throw "Duplicate or incomplete $Name startup markers. No changes made."
    }
    return $match
}

$installed = Find-StartupSegment $content 'XtalRefine'
$prior = Find-StartupSegment $content 'CrystalRefine-GPU'
if ($installed -and $prior) {throw 'Two active refinement hooks detected. Remove one hook before switching.'}
if ($Uninstall -and !$installed) {
    Write-Output 'No XtalRefine startup hook found.'
    return
}
$segment = if ($installed) {$installed} else {$prior}
$before = $content
$after = ''
$preserved = ''
$insertedBreak = $false
if ($segment) {
    $before = $content.Substring(0, $segment.Index)
    $after = $content.Substring($segment.Index + $segment.Length)
    if ($prior) {
        # Deactivate the old code, keeping it in exactly the same position.
        # No legacy files are changed. Uninstall restores the original text.
        $preserved = [regex]::Replace($prior.Value, '(?m)^', $prefix)
    } else {
        $insertedBreak = $installed.Value.Contains($joinMarker)
        $quoted = [regex]::Escape($prefix)
        $saved = [regex]::Match($installed.Value, "(?m)^$quoted[^\r\n]*(?:\r?\n$quoted[^\r\n]*)*")
        if ($saved.Success) {
            $preserved = $saved.Value
            $legacyText = [regex]::Replace($preserved, "(?m)^$quoted", '')
            $legacy = Find-StartupSegment $legacyText 'CrystalRefine-GPU'
            if (!$legacy -or ($legacy.Value -cne $legacyText) -or $insertedBreak) {
                throw 'Invalid legacy backup inside the startup block. No changes made.'
            }
        }
    }
}
if (($before + $lf + $after) -cmatch '(?im)^[ \t]*(?!#)[^#\r\n]*(?:load_olex2\.py|import[ \t]+(?:crystalrefine|xtalrefine)\b)') {
    throw 'Found a separate manual refinement loader. Remove the duplicate loader first.'
}
if ($Uninstall) {
    if ($preserved) {
        $updated = $before + $legacyText + $after
    } else {
        if ($insertedBreak) {$before = $before -replace '\r?\n\z',''}
        $updated = $before + ($after -replace '\A\r?\n','')
    }
    $action = 'Remove XtalRefine and restore the previous hook if present'
} else {
    foreach ($relative in @('load_olex2.py', 'XtalRefine.exe', 'spacegroups.dat',
            'scattering.csv', 'absorption_nist.csv', 'anomalous_dispersion.csv',
            'olex2\xtalrefine.py', 'olex2\xtalrefine_cif.py', 'olex2\xtalrefine_mask.py',
            'olex2\xtalrefine_peaks.py', 'olex2\xtalrefine_results.py',
            'olex2\xtalrefine_reflections.py', 'olex2\xtalrefine_workflow.py')) {
        if (-not (Test-Path -LiteralPath (Join-Path $PSScriptRoot $relative) -PathType Leaf)) {
            throw ("Incomplete package, missing " + $relative)
        }
    }
    $loader = ConvertTo-Json -Compress -InputObject ((Join-Path $PSScriptRoot 'load_olex2.py').Replace('\','/'))
    $compatValue = if ($NativeCompat) {'True'} else {'False'}
    $fullValue = if ($FullAudit) {'True'} else {'False'}
    $Backend = $Backend.ToLowerInvariant()
    if (!$segment) {
        if ($before.Length -gt 0 -and !$before.EndsWith($lf)) {
            $insertedBreak = $true
            $before += $newline
        }
        $after = $newline
    }
    $block = @"
$start
try:
    import sys as _xtr_sys
    import runpy as _xtr_runpy
    _xtr_sys._xtr_backend = '$Backend'
    _xtr_sys._xtr_full_audit = $fullValue
    _xtr_sys._xtr_native_compat = $compatValue
    _xtr_runpy.run_path($loader)
except Exception as _xtr_error:
    print('XtalRefine startup failed: ' + str(_xtr_error).encode('ascii','backslashreplace').decode('ascii'))
"@
    $block = ($block -replace '\r?\n',$newline) + $newline
    if ($insertedBreak) {$block += $joinMarker + $newline}
    if ($preserved) {$block += $preserved + $newline}
    $updated = $before + $block + $end + $after
    $action = "Install XtalRefine 0.14.0-beta.1 using $Backend"
}
if ($updated -ceq $content) {
    Write-Output 'Startup hook already in the requested state.'
    return
}
if (!$PSCmdlet.ShouldProcess($custom, $action)) {return}
$id = [Guid]::NewGuid().ToString('N')
$backup = $custom + '.before-xtalrefine-' + (Get-Date -Format 'yyyyMMdd-HHmmss') + '-' + $id
$temp = $custom + '.xtr-' + $id + '.tmp'
try {
    [IO.File]::WriteAllText($temp, $updated, $encoding)
    if ([Convert]::ToBase64String($raw) -cne [Convert]::ToBase64String([IO.File]::ReadAllBytes($custom))) { throw 'customScripts.py changed concurrently. No changes made.' }
    [IO.File]::Replace($temp, $custom, $backup)
} finally {
    if (Test-Path -LiteralPath $temp -PathType Leaf) {Remove-Item -LiteralPath $temp}
}
if ($Uninstall) {
    Write-Output 'Removed the XtalRefine startup hook. Restart Olex2.'
    if ($preserved) {Write-Output 'Restored the previous CrystalRefine-GPU hook.'}
} else {
    Write-Output "Installed XtalRefine 0.14.0-beta.1. Backend $Backend, full audit $FullAudit, native compatibility $NativeCompat. Restart Olex2."
    if ($preserved) {Write-Output 'The previous CrystalRefine-GPU hook is inactive. Use -Uninstall to restore it.'}
}
Write-Output ("Backup: " + $backup)
