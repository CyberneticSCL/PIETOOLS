function m = pv_maxabs(D)
% M = PV_MAXABS(D) the largest |coefficient| of the 'opvar' object D over
% its 'sopvar' blocks (the helper maxabs_opvar of post_verify, 11/21/2026).
% MMP, 12/02/2026.
m = 0;
for k = 1:numel(D.C)
    B = D.C{k};
    if isa(B,'sopvar')
        for t = 1:numel(B.params)
            if ~isempty(B.params{t}),   m = max(m,full(max(abs(B.params{t}(:)))));     end
        end
    elseif isnumeric(B) && ~isempty(B)
        m = max(m,full(max(abs(B(:)))));
    end
end
end
