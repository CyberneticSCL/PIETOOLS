% check_files: checkcode on the edited library files (no execution of the
% index, whose tail asks for input), and a call of each plate example with
% its PIE dimensions, 12/01/2026.
root = 'C:/Users/mpeet/OneDrive/Documents/GitHub/PIETOOLS/PIETOOLS';
cd(root); pietools_path_update;
fs = {'PIETOOLS_examples/examples_PDE_library_PIETOOLS.m', ...
      'PIETOOLS_examples/Examples_Library/2D/PIETOOLS_PDE_Ex_2D_Plate_Eq.m', ...
      'PIETOOLS_examples/Examples_Library/2D/Hinf_Gain_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged.m', ...
      'PIETOOLS_examples/Examples_Library/2D/Hinf_Optimal_Observer_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output.m', ...
      'PIETOOLS_examples/Examples_Library/2D/Hinf_Optimal_Controller_Examples/PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input.m'};
for i = 1:numel(fs)
    r = checkcode(fullfile(root,fs{i}),'-id');
    fprintf('CHECK %s: %d messages\n',fs{i},numel(r));
    for j = 1:numel(r),  fprintf('   line %d [%s] %s\n',r(j).line,r(j).id,r(j).message);  end
end
ex = {'PIETOOLS_PDE_Ex_2D_Plate_Eq','PIETOOLS_PDE_Ex_2D_Plate_Eq_Hinged', ...
      'PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Observed_Output','PIETOOLS_PDE_Ex_2D_Plate_Eq_with_Controlled_Input'};
for i = 1:numel(ex)
    try
        [PDE_t,st] = feval(ex{i},0,{});
        PDE = initialize_PIETOOLS_PDE(PDE_t,true);  PIE = convert_PIETOOLS_PDE(PDE);
        fprintf('CALL %s: PIE dim %s, T %s, st tier fields %d\n',ex{i},mat2str(PIE.dim),mat2str(size(PIE.T)),numel(fieldnames(st)));
    catch ME
        fprintf('CALL %s: ERROR %s\n',ex{i},ME.message);
    end
end
