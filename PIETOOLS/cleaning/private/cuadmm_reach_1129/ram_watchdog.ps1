param([string]$Log, [double]$MinFreeGB = 2.5, [int]$Seconds = 36000)
# Every 5 s: when free RAM is below $MinFreeGB GB on two consecutive checks,
# stop the reach study's MATLAB process (command line with cr_batch) that
# has the largest working set, and log it. Protects the shared workstation
# from a build or solve that swaps, without stopping the other study runs
# (09:0x: was every study process at once).
$end = (Get-Date).AddSeconds($Seconds)
$low = 0
while ((Get-Date) -lt $end) {
    $free = (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB
    if ($free -lt $MinFreeGB) { $low++ } else { $low = 0 }
    if ($low -ge 2) {
        $q = Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe' OR Name='matlab.exe'" | Where-Object { $_.CommandLine -like '*cr_batch*' } | Sort-Object WorkingSetSize -Descending | Select-Object -First 1
        if ($q) {
            try { Stop-Process -Id $q.ProcessId -Force -ErrorAction Stop
                  Add-Content -Path $Log -Value ("{0} killed {1} free {2:N2} GB ws {3:N2} GB cmd {4}" -f (Get-Date -Format s), $q.ProcessId, $free, ($q.WorkingSetSize/1GB), ($q.CommandLine -replace '.*cr_batch','cr_batch')) } catch {}
        }
        $low = 0
    }
    Start-Sleep -Seconds 5
}
