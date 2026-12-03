param([string]$Pattern, [long]$Mask = 4294901760, [int]$Seconds = 180)
# Waits up to $Seconds for the MATLAB processes whose command line matches
# $Pattern and restricts them to the logical processors of $Mask (default
# 16-31, the E-cores of the i9-14900KF): a MOSEK reference run then leaves
# the P-cores to cuADMM's single-threaded solve in WSL. Logs what it set.
$end = (Get-Date).AddSeconds($Seconds)
$done = @{}
while ((Get-Date) -lt $end) {
    $p = Get-CimInstance Win32_Process -Filter "Name='MATLAB.exe'" | Where-Object { $_.CommandLine -like $Pattern }
    foreach ($q in $p) {
        if (-not $done.ContainsKey($q.ProcessId)) {
            try { (Get-Process -Id $q.ProcessId).ProcessorAffinity = [IntPtr]$Mask
                  $done[$q.ProcessId] = 1
                  "{0} affinity {1:X} set on {2}" -f (Get-Date -Format T), $Mask, $q.ProcessId } catch {}
        }
    }
    if ($done.Count -ge 2) { break }
    Start-Sleep -Seconds 2
}
