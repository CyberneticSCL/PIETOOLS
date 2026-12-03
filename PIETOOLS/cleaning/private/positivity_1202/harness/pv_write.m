function pv_write(file,rows)
% PV_WRITE(FILE,ROWS) appends the struct array ROWS (fields as PV_CASE) to
% the CSV FILE, writing the header when FILE does not exist.
% MMP, 12/02/2026.
if isempty(rows),   return,     end
f = fieldnames(rows);
new = ~exist(file,'file');
fid = fopen(file,'a');
if new,     fprintf(fid,'%s\n',strjoin(f',','));    end
for i = 1:numel(rows)
    c = cell(1,numel(f));
    for j = 1:numel(f)
        v = rows(i).(f{j});
        if ischar(v),       c{j} = ['"',strrep(v,'"',''''),'"'];
        elseif islogical(v), c{j} = sprintf('%d',v);
        else,               c{j} = sprintf('%.10g',v);
        end
    end
    fprintf(fid,'%s\n',strjoin(c,','));
end
fclose(fid);
end
