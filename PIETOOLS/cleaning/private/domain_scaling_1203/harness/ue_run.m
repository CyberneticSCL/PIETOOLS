function ue_run(H,tag,set)
% UE_RUN(H,TAG,SET) the stock executives of the tree H on the case set SET
% ('sg': stability and L2 gain; 'syn': the synthesis, H2 and
% well-posedness executives), each PIE posed on its domain (DS_SYS version
% a), at the default settings. Per case: status, certified, eta, relres,
% gam, the size of the SDP and the time; the returned operators; in 1-D
% the least Rayleigh quotient of the returned P and the largest of
% T'PA + A'PT, both computed with the PIE on its own domain (PIE_DISC,
% degree 24). Saved to results/ue_<TAG>.mat for UE_COMPARE; one line per
% case printed. For the trees of 12/03/2026: the stock export of 1ab117f4
% and the same with EXEC_UNITBOX and the edited executives.
% MMP, 12/03/2026.
ds_setup(H);
w = which('exec_unitbox','-all');
fprintf('## ue_run %s: exec_unitbox %s\n',tag,strjoin(w,' | '));
l1 = pi^2;
switch set
    case 'sg'
        cs = {'stab','D',[0 1],0.9*l1; 'stab','D',[0 1],1.1*l1; 'stab','D',[10 11],0.9*l1; ...
              'stab','D',[10 11],1.1*l1; 'stab','D',[0 10],1.1*l1/100; 'stab','R',[5 7],1.01*1.3097998; ...
              'hinf','G',[0 1],0.5*l1; 'hinf','G',[10 11],0; 'hinf','G',[5 10],0.9*l1/25; ...
              'stab','D2',[0 1;0 1],0.9*2*l1; 'stab','D2',[2 3;3 5],1.1*1.25*l1};
end
out = struct('exe',{},'kind',{},'dom',{},'lam',{},'status',{},'certified',{},'eta',{},'relres',{}, ...
             'gam',{},'gamstar',{},'ndv',{},'t',{},'X',{},'lminP',{},'lmaxD',{},'unitbox',{},'err',{});
for i = 1:size(cs,1)
    [exe,kind,dom,lam] = cs{i,:};
    sk = kind;  if strcmp(exe,'hinf'),   sk = 'G';   end
    [PIE,tr] = ds_sys(sk,dom,lam,'a');
    o = struct('exe',exe,'kind',kind,'dom',dom,'lam',lam,'status','error','certified',NaN,'eta',NaN, ...
               'relres',NaN,'gam',NaN,'gamstar',tr.gam,'ndv',NaN,'t',NaN,'X',[],'lminP',NaN,'lmaxD',NaN, ...
               'unitbox',NaN,'err',NaN);
    t0 = tic;
    try
        if strcmp(exe,'stab'),  [~,X,info] = PIETOOLS_stability(PIE,[],'P');    gam = NaN;
        else,                   [~,X,gam,info] = PIETOOLS_Hinf_gain(PIE,[],'Q');
        end
        o.t = toc(t0);
        o.status = info.status;     o.certified = info.certified;   o.gam = gam;    o.X = X;
        o.eta = info.hist(end).eta;     o.relres = info.hist(end).relres;   o.ndv = info.hist(end).ndv;
        o.unitbox = isfield(info,'unitbox') && ~isempty(info.unitbox);
        if o.unitbox,   o.err = info.unitbox.err;   end
        % The returned P on the domain of the PIE (1-D, stability)
        if strcmp(exe,'stab') && size(dom,1)==1 && ~isempty(X) && o.certified
            D = PIE.T'*X*PIE.A + PIE.A'*X*PIE.T;
            o.lminP = gal(X);   o.lmaxD = -gal(-D);
        end
    catch ME
        o.t = toc(t0);  o.status = ['error: ',ME.message];
    end
    out(end+1) = o; %#ok<AGROW>
    fprintf('  [%s %d] %s %s %s lam/lam* %.4g: %s cert %d eta %.1e relres %.1e gam %.8g (gam* %.8g) ndv %d, %.1f s; unitbox %d err %.1e; lmin P %.4e lmax D %.4e\n', ...
            tag,i,exe,kind,mat2str(dom),lam/tr.lamstar,o.status,o.certified,o.eta,o.relres,o.gam,tr.gam,o.ndv,o.t, ...
            o.unitbox,o.err,o.lminP,o.lmaxD);
end
save(fullfile(fileparts(mfilename('fullpath')),'..','results',['ue_',tag,'.mat']),'out','cs');
fprintf('## ue_run %s done %s, peak %.2f GB\n',tag,char(datetime('now')),ds_peak());
end

function lam = gal(P)
% least Rayleigh quotient of (P+P')/2 on the Legendre subspace of degree 24
Ps = 0.5*(P + P');
S = pie2piesim(piess(Ps,Ps));
M = pie_disc(S.T,24);   M = (M + M')/2;     lam = min(eig(M));
end
