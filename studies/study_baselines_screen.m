function study_baselines_screen(part)
%STUDY_BASELINES_SCREEN  Coarse screen of fixed controllers against adaptation.
%   One 60 s turbulence realisation, two airspeeds, four latencies. Finalists
%   are then compared over several realisations by STUDY_BASELINES_FINAL.
%   part = 1 runs 0 and 5 ms, part = 2 runs 10 and 20 ms.
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root,'src','common'), fullfile(root,'studies'));
    if isempty(gcp('nocreate')), parpool('Processes', 3); end
    delays = {[0 0.005], [0.010 0.020]};
    rows = {};
    for U = [50 80]
        for d = delays{part}
            for Ud = unique([50 U])
                for r = [0.3 0.1 0.03 0.01]
                    rows(end+1,:) = {U, Ud, r, "lqg", 0, d}; %#ok<AGROW>
                end
            end
            for mu = [0.001 0.003 0.01 0.03]
                rows(end+1,:) = {U, 50, 0.3, "integral", mu, d}; %#ok<AGROW>
            end
            for mu = [0.001 0.003]
                rows(end+1,:) = {U, 50, 0.3, "adaptive", mu, d}; %#ok<AGROW>
            end
        end
    end
    jobs = cell2table(rows, 'VariableNames', {'U','U_design','r','kind','mu','delay'});
    n = height(jobs);
    jobs.seed = repmat(20250908, n, 1); jobs.nmodes = repmat(3, n, 1); jobs.noise = zeros(n,1); jobs.d_design = zeros(n,1);
    T = run_control_cases(jobs, struct('T', 60, 't_eval', 20, 't_gust', 53));
    writetable(T, fullfile(root,'studies','results',sprintf('baselines_screen_%d.csv',part)));
    disp(T(:,{'U','U_design','r','kind','mu','delay','rms_M','peak_M','sat','note'}));
    fprintf('DONE\n');
end
