function ds_vpa_cases(H)
% DS_VPA_CASES(H) the cases of DS_VPACHECK (results/vpa.csv): wrong and
% correct certificates of the 1-D sweeps in version a, against version c.
% MMP, 12/03/2026.
l1 = pi^2;      % lam* of the Dirichlet heat on an interval of length 1
c = {'stab','D',[2 3],1.5*l1,'a';    'stab','D',[2 3],1.5*l1,'c';
     'stab','D',[2 3],0.9*l1,'a';    'stab','D',[10 11],0.9*l1,'a';
     'stab','D',[10 11],0.9*l1,'c';  'stab','D',[10 11],1.5*l1,'a';
     'stab','D',[0 10],0.9*l1/100,'a';
     'hinf','G',[2 3],0,'a';         'hinf','G',[5 6],0,'a';
     'hinf','G',[10 11],0,'a';       'hinf','G',[10 11],0,'c'};
ds_vpacheck(H,c,'vpa');
end
