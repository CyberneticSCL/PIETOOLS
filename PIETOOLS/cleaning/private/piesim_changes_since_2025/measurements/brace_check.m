% Semantics of the brace assignments used in PIESIM_input_check at HEAD
c = {1};
try, c{1,2:3} = 0; fprintf('c{1,2:3}=0 : ok, numel %d\n', numel(c)); catch e, fprintf('c{1,2:3}=0 : ERROR %s\n', e.message); end
u = {1};
try, u{2:3} = 0; fprintf('u{2:3}=0   : ok, numel %d\n', numel(u)); catch e, fprintf('u{2:3}=0   : ERROR %s\n', e.message); end
v = {1};
try, v{2:2} = 0; fprintf('v{2:2}=0   : ok, numel %d\n', numel(v)); catch e, fprintf('v{2:2}=0   : ERROR %s\n', e.message); end
