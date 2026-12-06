function ds_maptime(H)
% DS_MAPTIME(H) the cost of DS_UNITPIE (U*X*U' for every operator of the
% PIE): the median of 5 timings on the PIEs of families D, G (1-D) and D2
% (2-D) on boxes away from the unit box, with the number of nonzero
% coefficients of T and A and the rounding bound of the map.
% MMP, 12/03/2026.
ds_setup(H);
cs = {'D',[10 11],0.9*pi^2; 'D',[0 10],0.9*pi^2/100; 'G',[5 10],0; ...
      'D2',[2 3;3 5],0.9*pi^2*(1+1/4); 'D2',[5 6;5 6],0.9*2*pi^2};
for i = 1:size(cs,1)
    [PIE,~] = ds_sys(cs{i,1},cs{i,2},cs{i,3},'a');
    ds_unitpie(PIE);                    % warm-up
    t = zeros(1,5);
    for k = 1:5,    t0 = tic;   [~,err] = ds_unitpie(PIE);  t(k) = toc(t0);  end
    nz = 0;
    for f = {'T','A'}
        X = PIE.(f{1});
        for b = 1:numel(X.C)
            if isa(X.C{b},'sopvar'),    nz = nz + sum(cellfun(@nnz,X.C{b}.params(:)));  end
        end
    end
    e = sum(cellfun(@(f) err.(f),fieldnames(err)));
    fprintf('  %s on %s: map %.1f ms (median of 5), %d nonzero coefficients in T and A, rounding bound %.2e\n', ...
            cs{i,1},mat2str(cs{i,2}),1e3*median(t),nz,e);
end
fprintf('## ds_maptime done %s, peak %.2f GB\n',char(datetime('now')),ds_peak());
end
