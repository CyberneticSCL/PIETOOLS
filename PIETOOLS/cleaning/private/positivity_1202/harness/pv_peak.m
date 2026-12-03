function g = pv_peak()
% G = PV_PEAK() the peak working set of this MATLAB process so far, GB
% (Windows PeakWorkingSet64); NaN when .NET is unavailable.
% MMP, 12/02/2026.
g = NaN;
try
    p = System.Diagnostics.Process.GetCurrentProcess();
    g = double(p.PeakWorkingSet64)/2^30;
catch
end
end
