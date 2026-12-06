function ue_compare(tagA,tagB)
% UE_COMPARE(TAGA,TAGB) compares results/ue_<TAGA>.mat (stock) with
% results/ue_<TAGB>.mat (edited), case by case: on the unit box the two
% runs must agree to the bit (status, eta, gam and every coefficient of the
% returned operator); off it, the verdicts and values side by side.
% Run on any MATLAB path (it loads saved objects only; 'opvar' must
% resolve). MMP, 12/03/2026.
here = fullfile(fileparts(mfilename('fullpath')),'..','results');
A = load(fullfile(here,['ue_',tagA,'.mat']));   B = load(fullfile(here,['ue_',tagB,'.mat']));
for i = 1:numel(A.out)
    a = A.out(i);   b = B.out(i);
    unit = isequal(a.dom,repmat([0 1],size(a.dom,1),1));
    same = isequaln(a.status,b.status) && isequaln(a.eta,b.eta) && isequaln(a.gam,b.gam) && same_op(a.X,b.X);
    if unit,    v = 'BIT-IDENTICAL';    if ~same,   v = 'DIFFERS';  end
    else,       v = 'off the unit box';
    end
    fprintf('%2d %s %s %-12s lam %.4g | %s: %s cert %d eta %.1e gam %.8g | %s: %s cert %d eta %.1e gam %.8g (gam* %.8g) | %s\n', ...
            i,a.exe,a.kind,mat2str(a.dom),a.lam,tagA,a.status,a.certified,a.eta,a.gam,tagB,b.status,b.certified,b.eta,b.gam,a.gamstar,v);
end
end

function s = same_op(X,Y)
% equal classes and, for 'opvar' objects, equal parameters in every block
s = strcmp(class(X),class(Y));
if ~s || ~isa(X,'opvar'),   s = s && isequaln(X,Y);     return,     end
for k = 1:numel(X.C)
    a = X.C{k};     b = Y.C{k};
    if isa(a,'sopvar')
        if ~isa(b,'sopvar') || numel(a.params)~=numel(b.params),    s = false;  return,     end
        for t = 1:numel(a.params)
            if ~isequal(full(a.params{t}),full(b.params{t})),   s = false;  return,     end
        end
    elseif ~isequaln(a,b),  s = false;  return
    end
end
end
