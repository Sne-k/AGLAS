function study_baselines_final(U)
%STUDY_BASELINES_FINAL  Scheduled LQG against adaptive feedforward, 10 fields.
%
%   study_baselines_final(50), study_baselines_final(80)
%
%   Settings were chosen on the screening realisation (seed 20250908), which is
%   not reused here. 'scheduled' is the LQG redesigned for the airspeed and the
%   latency; it has no gust measurement. 'adaptive' keeps the 50 m/s, r = 0.3
%   design it started from, is told neither airspeed nor latency, and has a
%   perfect gust probe 10 m ahead.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root,'src','common'), fullfile(root,'studies'));
    if isempty(gcp('nocreate')), parpool('Processes', 3); end
    r20 = 0.03;  if U == 80, r20 = 0.1; end
    %        case                    controller   U_d  r     kind       mu     delay d_des modes noise
    rows = { "10 ms",                "baseline",  50,  0.3,  "lqg",     0,     0.010, 0,     3, 0
             "no delay",             "scheduled", U,   0.03, "lqg",     0,     0,     0,     3, 0
             "10 ms",                "scheduled", U,   0.03, "lqg",     0,     0.010, 0.010, 3, 0
             "20 ms",                "scheduled", U,   r20,  "lqg",     0,     0.020, 0.020, 3, 0
             "10 ms, not told",      "scheduled", U,   0.03, "lqg",     0,     0.010, 0,     3, 0
             "10 ms, 8 modes, noise","scheduled", U,   0.03, "lqg",     0,     0.010, 0.010, 8, 1
             "no delay",             "adaptive",  50,  0.3,  "adaptive",0.001, 0,     0,     3, 0
             "10 ms",                "adaptive",  50,  0.3,  "adaptive",0.001, 0.010, 0,     3, 0
             "20 ms",                "adaptive",  50,  0.3,  "adaptive",0.001, 0.020, 0,     3, 0
             "10 ms, 8 modes, noise","adaptive",  50,  0.3,  "adaptive",0.001, 0.010, 0,     8, 1 };
    all_rows = {};
    for s = 1:10
        for i = 1:size(rows, 1)
            all_rows(end+1,:) = [rows(i,:), {U, 20260000 + s}]; %#ok<AGROW>
        end
    end
    jobs = cell2table(all_rows, 'VariableNames', {'condition','controller','U_design','r', ...
             'kind','mu','delay','d_design','nmodes','noise','U','seed'});
    T = run_control_cases(jobs, struct('T', 60, 't_eval', 20, 't_gust', 53));
    writetable(T, fullfile(root,'studies','results',sprintf('baselines_final_%d.csv', U)));
    fprintf('DONE\n');
end
