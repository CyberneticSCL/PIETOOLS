function ue_compare_syn(tagA,tagB)
% UE_COMPARE_SYN(TAGA,TAGB) compares the UE_SYN results results/ue_<TAGA>
% (stock) and results/ue_<TAGB> (edited): at a = 0 (the unit interval) the
% two must agree to the bit (status, eta, gam, every coefficient of the
% returned operator or controller); at a ~= 0 the bounds and checks side by
% side, with the value of the edited tree at a = 0 (the same system).
% MMP, 12/03/2026.
here = fullfile(fileparts(mfilename('fullpath')),'..','results');
A = load(fullfile(here,['ue_',tagA,'.mat']));   B = load(fullfile(here,['ue_',tagB,'.mat']));
A = A.out;  B = B.out;
for i = 1:numel(A)
    a = A(i);   b = B(i);
    ref = B([B.a]==0 & strcmp({B.name},a.name));
    if a.a==0
        same = isequaln(a.status,b.status) && isequaln(a.eta,b.eta) && isequaln(a.gam,b.gam) && same_obj(a.X,b.X);
        v = 'BIT-IDENTICAL';    if ~same,   v = 'DIFFERS';  end
    else
        v = sprintf('edit/ref - 1: gam %+.1e, check %+.1e',b.gam/ref.gam - 1,b.check/ref.check - 1);
    end
    fprintf('a = %-3g %-15s | %s: %-10s gam %.8g check %.8g | %s: %-10s gam %.8g check %.8g | %s\n', ...
            a.a,a.name,tagA,a.status,a.gam,a.check,tagB,b.status,b.gam,b.check,v);
end
end

function s = same_obj(X,Y)
% equal classes; 'opvar' objects with equal parameters in every block;
% structs field by field
s = strcmp(class(X),class(Y));
if ~s,  return,     end
if isstruct(X)
    f = fieldnames(X);
    s = isequal(f,fieldnames(Y));
    for k = 1:numel(f)
        if ~s,  return,     end
        s = same_obj(X.(f{k}),Y.(f{k}));
    end
elseif isa(X,'opvar')
    for k = 1:numel(X.C)
        p = X.C{k};     q = Y.C{k};
        if isa(p,'sopvar')
            if ~isa(q,'sopvar') || numel(p.params)~=numel(q.params),    s = false;  return,     end
            for t = 1:numel(p.params)
                if ~isequal(full(p.params{t}),full(q.params{t})),   s = false;  return,     end
            end
        elseif ~isequaln(p,q),  s = false;  return
        end
    end
else
    s = isequaln(X,Y);
end
end
