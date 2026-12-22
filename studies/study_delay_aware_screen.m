function study_delay_aware_screen()
%STUDY_DELAY_AWARE_SCREEN  LQG designed for the airspeed and latency it meets.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root,'src','common'), fullfile(root,'studies'));
    if isempty(gcp('nocreate')), parpool('Processes', 6); end
    [r, d, U] = ndgrid([0.1 0.03 0.01], [0.005 0.010 0.020], [50 80]);
    n = numel(r);
    jobs = table(U(:), U(:), r(:), repmat("lqg", n, 1), zeros(n,1), d(:), d(:), ...
                 repmat(20250908, n, 1), repmat(3, n, 1), zeros(n,1), 'VariableNames', ...
                 {'U','U_design','r','kind','mu','delay','d_design','seed','nmodes','noise'});
    T = run_control_cases(jobs, struct('T', 60, 't_eval', 20, 't_gust', 53));
    writetable(T, fullfile(root,'studies','results','delay_aware_screen.csv'));
    disp(T(:,{'U','r','delay','rms_M','peak_M','sat','note'}));
    fprintf('DONE\n');
end
