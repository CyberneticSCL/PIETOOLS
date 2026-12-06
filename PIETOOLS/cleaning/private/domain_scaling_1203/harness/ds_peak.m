function g = ds_peak()
% G = DS_PEAK() the peak working set of this MATLAB process so far, GB
% (Windows PeakWorkingSet64); NaN when .NET is unavailable. As pv_peak of
% positivity_1202. MMP, 12/03/2026.
g = NaN;
try
    p = System.Diagnostics.Process.GetCurrentProcess();
    g = double(p.PeakWorkingSet64)/2^30;
catch
end
end
