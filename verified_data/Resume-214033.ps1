$ErrorActionPreference = 'Stop'
# BSD_G_ROOT: the original authoring tree holding work\ and outputs\ (not included in this repository).
if (-not $env:BSD_G_ROOT) { throw 'Set BSD_G_ROOT to the original authoring tree before resuming.' }
Set-Location $env:BSD_G_ROOT
$runDir = (Resolve-Path '.\work\levelraise\intermediate7r').Path
$packageDir = (Resolve-Path '.\outputs\level_raising\intermediate7r').Path
$gpExe = (Resolve-Path '.\work\cyclotomic-tools\bin\gp.exe').Path
function Invoke-CheckedPython {
    & python -B @args
    if ($LASTEXITCODE -ne 0) { throw "Python exited with code $LASTEXITCODE" }
}
Invoke-CheckedPython "$packageDir\resume_check.py" 214033 --data "$runDir" --against "$packageDir\receipts\214033\checkpoint.json"
Invoke-CheckedPython "$runDir\sequence.py" 214033
Invoke-CheckedPython "$runDir\checkpoints.py" 214033
Invoke-CheckedPython "$runDir\finish.py" 214033 --gp "$gpExe"
Invoke-CheckedPython "$runDir\probe_chain.py" 214033
Invoke-CheckedPython "$runDir\weak_digits.py" 214033
if (Test-Path "$runDir\214033\sequence\order.json") {
    Invoke-CheckedPython "$runDir\components.py" 214033
}
