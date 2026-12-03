param([string]$Out, [int]$Seconds = 39600)
# Every 5 s: epoch, free system RAM (GB), and pid:working set (GB) of each
# MATLAB batch process (command line with -batch), for $Seconds seconds.
$end = (Get-Date).AddSeconds($Seconds)
while ((Get-Date) -lt $end) {
    $t = [int][double]::Parse((Get-Date -UFormat %s))
    $os = Get-CimInstance Win32_OperatingSystem
    $free = '{0:N2}' -f ($os.FreePhysicalMemory / 1MB)
    $procs = Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe'" | Where-Object { $_.CommandLine -like '*-batch*' }
    $ws = ($procs | ForEach-Object { '{0}:{1:N2}' -f $_.ProcessId, ($_.WorkingSetSize / 1GB) }) -join ' '
    Add-Content -Path $Out -Value "$t $free $ws"
    Start-Sleep -Seconds 5
}
