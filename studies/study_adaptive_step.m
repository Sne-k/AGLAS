function study_adaptive_step()
%STUDY_ADAPTIVE_STEP  Is mu = 0.001 the best LMS step, or the edge of the grid?
%   Screening field only; the 0.001 rows repeat study_baselines_screen.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root,'src','common'), fullfile(root,'studies'));
    if isempty(gcp('nocreate')), parpool('Processes', 6); end
    [mu, d, U] = ndgrid([1e-4 3e-4 6e-4 1e-3], [0 0.010 0.020], [50 80]);
    n = numel(mu);
    jobs = table(U(:), repmat(50,n,1), repmat(0.3,n,1), repmat("adaptive",n,1), mu(:), d(:), ...
                 zeros(n,1), repmat(20250908,n,1), repmat(3,n,1), zeros(n,1), 'VariableNames', ...
                 {'U','U_design','r','kind','mu','delay','d_design','seed','nmodes','noise'});
    T = run_control_cases(jobs, struct('T', 60, 't_eval', 20, 't_gust', 53));
    writetable(T, fullfile(root,'studies','results','adaptive_step.csv'));
    disp(T(:,{'U','delay','mu','rms_M','peak_M','sat','note'}));
end
