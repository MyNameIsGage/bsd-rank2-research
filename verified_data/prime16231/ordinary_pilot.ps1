param(
    [Parameter(Mandatory=$true)][string]$Gp,
    [ValidateSet(5,11,17)][int[]]$Primes = @(5,11,17)
)
$ErrorActionPreference = 'Stop'
$binary = (Resolve-Path -LiteralPath $Gp).Path
$inputPath = Join-Path $PSScriptRoot 'ordinary_pilot.gp'
$code = Get-Content -LiteralPath $inputPath -Raw
$results = foreach ($prime in $Primes) {
    $start = [System.Diagnostics.ProcessStartInfo]::new()
    $start.FileName = $binary
    $start.Arguments = '-fq'
    $start.UseShellExecute = $false
    $start.CreateNoWindow = $true
    $start.RedirectStandardInput = $true
    $start.RedirectStandardOutput = $true
    $start.RedirectStandardError = $true
    $process = [System.Diagnostics.Process]::Start($start)
    $stdout = $process.StandardOutput.ReadToEndAsync()
    $stderr = $process.StandardError.ReadToEndAsync()
    $timer = [System.Diagnostics.Stopwatch]::StartNew()
    $peak = 0L
    $stopReason = $null
    try {
        $process.StandardInput.WriteLine("p = $prime;")
        $process.StandardInput.WriteLine($code)
        $process.StandardInput.Close()
        while (-not $process.WaitForExit(40)) {
            $process.Refresh()
            $peak = [Math]::Max($peak, $process.PeakWorkingSet64)
            if ($peak -gt 512MB -or $timer.Elapsed.TotalSeconds -gt 35) {
                $stopReason = 'resource guard (512 MiB working set or 35 seconds)'
                $process.Kill()
                $process.WaitForExit()
                break
            }
        }
        $process.Refresh()
        try { $peak = [Math]::Max($peak, $process.PeakWorkingSet64) } catch {}
        $outText = $stdout.GetAwaiter().GetResult()
        $errText = $stderr.GetAwaiter().GetResult()
        [ordered]@{
            p = $prime
            status = if ($null -eq $stopReason -and $process.ExitCode -eq 0 -and $outText -match 'PILOT_COMPLETE' -and $outText -notmatch 'PILOT_FAILED') { 'computed' } else { 'failed' }
            elapsed_seconds = [Math]::Round($timer.Elapsed.TotalSeconds, 3)
            peak_working_set_observed_bytes = $peak
            stop_reason = $stopReason
            exit_code = $process.ExitCode
            stdout = $outText.Trim()
            stderr = $errText.Trim()
        }
    } finally {
        $process.Dispose()
    }
}
$log = [ordered]@{
    command = "pwsh -File ordinary_pilot.ps1 -Gp '$binary'"
    gp_sha256 = (Get-FileHash -LiteralPath $binary).Hash.ToLowerInvariant()
    libpari_sha256 = (Get-FileHash -LiteralPath (Join-Path (Split-Path $binary) 'libpari.dll')).Hash.ToLowerInvariant()
    gp_script_sha256 = (Get-FileHash -LiteralPath $inputPath).Hash.ToLowerInvariant()
    powershell_version = ($PSVersionTable.PSVersion.ToString())
    unix_time_utc = [DateTimeOffset]::UtcNow.ToUnixTimeSeconds()
    runs = @($results)
}
$log | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $PSScriptRoot 'ordinary_pilot.json') -Encoding utf8
$log | ConvertTo-Json -Depth 4
