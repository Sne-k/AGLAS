function make_report_figures()
%MAKE_REPORT_FIGURES  Control figures for the report, written to results/.
%   control_gust.png        closed-loop response to the design gust
%   control_turbulence.png  ten-field comparison from study_baselines_final
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'src', 'common'));
    out = fullfile(root, 'results');

    cfg = aglas_config('baseline');  cfg.lqr.r_command = 0.3;
    fem = beam_fem(cfg);  md = modal_analysis(fem, cfg.fem.n_modes);
    P = plant_statespace(cfg, fem, md, control_surface(cfg, fem, md));
    base = lqg_design(cfg, P);
    t = (0:2e-4:6).';
    wg = gust_one_minus_cos(t.', cfg.gust.U_ds, cfg.gust.t_g).';
    pol = policy_search(cfg, P, base, t, wg, struct('verbose', false));
    ctrls = {struct('type','none'), base, ...
             mrac_design(cfg, P, base, struct('gamma', 0.5, 'sigma', 0.05)), pol.ctrl};
    names = {'open loop', 'LQG', 'LQG + MRAC', 'policy search'};
    col = [0.45 0.45 0.45; 0 0.45 0.70; 0.84 0.37 0; 0 0.62 0.45];
    ls = {'-', '-', '--', '-'};
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 380]);
    a1 = subplot(1,2,1); hold on; grid on;
    a2 = subplot(1,2,2); hold on; grid on;
    for i = 1:4
        r = closed_loop_sim(cfg, P, ctrls{i}, t, wg);
        plot(a1, t, r.moment/1e3, ls{i}, 'Color', col(i,:), 'LineWidth', 1.8);
        if i > 1, plot(a2, t, rad2deg(r.delta), ls{i}, 'Color', col(i,:), 'LineWidth', 1.8); end
    end
    xlim(a1, [0 3]); xlabel(a1, 'time [s]'); ylabel(a1, 'root bending moment [kN m]');
    legend(a1, names, 'Location', 'northeast'); title(a1, 'Load');
    yline(a2, -cfg.control.delta_max, ':', 'deflection limit', 'HandleVisibility', 'off', 'LabelHorizontalAlignment', 'right');
    xlim(a2, [0 3]); ylim(a2, [-22 6]); xlabel(a2, 'time [s]'); ylabel(a2, 'surface deflection [deg]');
    legend(a2, names(2:4), 'Location', 'east'); title(a2, 'Control surface');
    print(f, fullfile(out, 'control_gust.png'), '-dpng', '-r170');

    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1000 400]);
    conds = ["no delay", "10 ms", "20 ms", "10 ms, not told", "10 ms, 8 modes, noise"];
    labels = {'no delay', '10 ms delay', '20 ms delay', '10 ms, unknown', '10 ms, noise + 8 modes'};
    speeds = [50 80];
    for k = 1:2
        T = readtable(fullfile(root,'studies','results',sprintf('baselines_final_%d.csv', speeds(k))), ...
                      'TextType', 'string');
        subplot(1,2,k); hold on; grid on;
        for c = 1:numel(conds)
            cnd = conds(c);
            a = T.rms_M(T.controller == "scheduled" & T.condition == cnd);
            if cnd == "10 ms, not told", cnd = "10 ms"; end   % adaptation is never told
            b = T.rms_M(T.controller == "adaptive" & T.condition == cnd);
            h1 = plot(c - 0.13 + 0.05*linspace(-1,1,numel(a)), a, 'o', 'Color', col(2,:), 'MarkerSize', 5);
            h2 = plot(c + 0.13 + 0.05*linspace(-1,1,numel(b)), b, '^', 'Color', col(3,:), 'MarkerSize', 5);
            plot(c - 0.13 + [-0.1 0.1], mean(a)*[1 1], '-', 'Color', col(2,:), 'LineWidth', 2.5);
            plot(c + 0.13 + [-0.1 0.1], mean(b)*[1 1], '-', 'Color', col(3,:), 'LineWidth', 2.5);
        end
        set(gca, 'YScale', 'log', 'XTick', 1:numel(conds), 'XTickLabel', labels, 'XTickLabelRotation', 20);
        xlim([0.5 numel(conds)+0.5]); ylabel('root moment RMS [kN m]');
        title(sprintf('%d m/s', speeds(k)));
        legend([h1 h2], {'scheduled LQG, no gust sensor', 'adaptive feedforward, gust probe'}, 'Location', 'best');
    end
    print(f, fullfile(out, 'control_turbulence.png'), '-dpng', '-r170');
end
