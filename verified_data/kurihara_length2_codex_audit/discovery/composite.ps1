param([ValidateSet("D2a","D2b","D2c")][string]$Tag, [string]$Gp)
$ErrorActionPreference = 'Stop'
$p = [Diagnostics.ProcessStartInfo]::new()
$p.FileName = (Get-Command python).Source
$p.WorkingDirectory = $PSScriptRoot
$p.UseShellExecute = $false
$p.CreateNoWindow = $true
$p.RedirectStandardOutput = $true
$p.RedirectStandardError = $true
foreach ($a in @('-B','composite.py',$Tag,$Gp)) { $p.ArgumentList.Add($a) }
$child = [Diagnostics.Process]::Start($p)
if (!$child.WaitForExit(80000)) { $child.Kill($true); throw "$Tag exceeded its 80-second limit" }
$child.StandardOutput.ReadToEnd(); $child.StandardError.ReadToEnd(); if ($child.ExitCode) { throw "$Tag ended with code $($child.ExitCode)" }
