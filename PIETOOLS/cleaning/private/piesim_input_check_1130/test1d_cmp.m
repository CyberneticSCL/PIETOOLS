function test1d_cmp()
A = load('t1d_head.mat');  B = load('t1d_new.mat');
fid = fopen('test1d_cmp.txt','w');
fprintf(fid,'head file: %s\nnew file:  %s\n', A.w, B.w);
nr = 0; ns = 0;
for ex = 1:41
    f = sprintf('e%d',ex);  a = A.R.(f);  b = B.R.(f);
    if isfield(a,'err') || isfield(b,'err')
        ea = ''; eb = '';
        if isfield(a,'err'), ea = a.err; end
        if isfield(b,'err'), eb = b.err; end
        fprintf(fid,'1D ex %2d: head err [%s] | new err [%s] | same error %d\n', ex, ea, eb, strcmp(ea,eb));
    else
        same = isequaln(a.s,b.s) && isequaln(a.g,b.g);
        nr = nr+1;  ns = ns+same;
        fprintf(fid,'1D ex %2d: n0 %d nL2 %d nw %d nu %d: identical %d\n', ex, a.info, same);
    end
end
fprintf(fid,'ran in both %d, identical %d\n', nr, ns);
fclose(fid);
end
