function ds_write(file,rows)
% DS_WRITE(FILE,ROWS) appends the struct array ROWS (fields as DS_ROW) to
% the CSV FILE, writing the header when FILE does not exist. As pv_write
% of positivity_1202. MMP, 12/03/2026.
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
