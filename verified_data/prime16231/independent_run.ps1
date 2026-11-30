param([int]$Threads=12)
$ErrorActionPreference='Stop'
$compiler=Join-Path $env:WINDIR 'Microsoft.NET/Framework64/v4.0.30319/csc.exe'
$source=Join-Path $PSScriptRoot 'independent_moments.cs'
$binary=Join-Path $env:TEMP ('bsd_independent_' + [guid]::NewGuid().ToString('N') + '.exe')
try {
    & $compiler /nologo /optimize+ /platform:x64 /r:System.Numerics.dll "/out:$binary" $source
    if($LASTEXITCODE -ne 0){throw 'Compilation failed'}
    & {
        Get-Date -Format o
        (Get-Item $compiler).VersionInfo.ProductVersion
        [System.Environment]::OSVersion.VersionString
        "source_sha256=" + (Get-FileHash $source).Hash
        "compiler_arguments=/nologo /optimize+ /platform:x64 /r:System.Numerics.dll"
        "primes=5,11,23,16231 max_workers=$Threads"
        foreach($prime in @(5,11,23,16231)){
            & $binary $prime $PSScriptRoot $Threads
            if($LASTEXITCODE -ne 0){throw "Independent check failed at $prime"}
        }
        Get-Date -Format o
    } | Tee-Object -FilePath (Join-Path $PSScriptRoot 'independent_moments.log')
} finally {
    if(Test-Path -LiteralPath $binary){Remove-Item -LiteralPath $binary}
}
