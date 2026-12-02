param([string]$pat)
# Stops every MATLAB.exe whose command line contains $pat, waits, and prints how many remain.
$p = Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe'" | Where-Object { $_.CommandLine -like "*$pat*" }
foreach ($x in $p) { Stop-Process -Id $x.ProcessId -Force -ErrorAction SilentlyContinue }
Start-Sleep -Seconds 3
$left = (Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe'" | Where-Object { $_.CommandLine -like "*$pat*" } | Measure-Object).Count
Write-Output $left
