function app = aglas_app(visible)
%AGLAS_APP  Interactive gust response and load alleviation explorer.
%
%   aglas_app          open the window
%   app = aglas_app('off')   build it hidden and return its handles, for tests
%
%   Change the wing, gust or controller on the left and press Run. Flutter is
%   on its own button because the p-k sweep takes several seconds. All numbers
%   come from AGLAS_ANALYSE and FLUTTER_PK, the same library the scripts use.

    if nargin < 1, visible = 'on'; end
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(root, 'src', 'common'));

    base = aglas_config('baseline');
    R = [];  playing = false;

    fig = uifigure('Name', 'AGLAS', 'Position', [60 40 1240 800], 'Visible', visible);
    main = uigridlayout(fig, [1 2], 'ColumnWidth', {310, '1x'});

    % ------------------------------------------------------------ inputs --
    left = uigridlayout(main, [18 2], 'ColumnWidth', {'1.5x', '1x'}, ...
                        'RowHeight', repmat({24}, 1, 18), 'RowSpacing', 5, 'Scrollable', 'on');
    h = struct();
    heading('Flight and gust');
    h.U     = number('Airspeed [m/s]',          base.flight.U_inf,    [15 200]);
    h.U_ds  = number('Gust peak [m/s]',         base.gust.U_ds,       [0.5 30]);
    h.t_g   = number('Gust duration [s]',       base.gust.t_g,        [0.2 6]);
    heading('Wing');
    h.L     = number('Semi-span [m]',           base.geom.L,          [4 20]);
    h.chord = number('Chord [m]',               base.geom.chord,      [0.6 4]);
    h.wall  = number('Spar wall [mm]',          1e3*base.geom.wall_t, [1 30]);
    h.E     = number('Young''s modulus [GPa]',  base.material.E/1e9,  [10 250]);
    h.zeta  = number('Structural damping [%]',  100*base.damping.zeta,[0.1 10]);
    heading('Controller');
    h.ctrl  = choice('Control law',    {'LQG', 'MRAC', 'None'});
    h.r     = number('LQR command weight',      0.3,                  [0.003 100]);
    h.delay = number('Command delay [ms]',      0,                    [0 50]);
    h.aero  = choice('Control-plant aero', {'quasisteady', 'unsteady'});
    h.run     = button('Run', @on_run);
    h.flutter = button('Flutter sweep', @on_flutter);
    h.play    = button('Animate wing', @on_play);
    h.reset   = button('Reset', @on_reset);

    % ------------------------------------------------------------ results --
    right = uigridlayout(main, [3 1], 'RowHeight', {'1x', 238, 56});
    tabs  = uitabgroup(right);
    t1 = uitab(tabs, 'Title', 'Response');
    g1 = uigridlayout(t1, [2 2]);
    ax.tip    = axes_in(g1, 'Tip deflection', 'time [s]', '[m]');
    ax.moment = axes_in(g1, 'Root bending moment', 'time [s]', '[kN m]');
    ax.delta  = axes_in(g1, 'Control surface deflection', 'time [s]', '[deg]');
    ax.fos    = axes_in(g1, 'Factor of safety along the span (open loop)', 'span [m]', '[-]');
    t2 = uitab(tabs, 'Title', 'Wing animation');
    ax.wing   = axes_in(uigridlayout(t2, [1 1]), 'Wing deflection (open loop)', 'span [m]', '[m]');
    t3 = uitab(tabs, 'Title', 'Flutter');
    g3 = uigridlayout(t3, [2 1]);
    ax.freq   = axes_in(g3, 'Frequency', 'airspeed [m/s]', '[Hz]');
    ax.damp   = axes_in(g3, 'Damping (instability above zero)', 'airspeed [m/s]', 'g [-]');
    h.table = uitable(right, 'ColumnName', {'Quantity', 'Value'}, 'RowName', {}, ...
                      'ColumnWidth', {330, 'auto'});
    h.notes = uitextarea(right, 'Editable', 'off');

    app = struct('fig', fig, 'h', h, 'ax', ax, 'tabs', tabs, 'run', @on_run, ...
                 'flutter', @on_flutter, 'play', @on_play, 'reset', @on_reset, ...
                 'result', @() R);
    on_run();
    if nargout == 0, clear app; end

    % ---------------------------------------------------------- callbacks --
    function cfg = read_inputs()
        cfg = base;
        cfg.flight.U_inf   = h.U.Value;
        cfg.gust.U_ds      = h.U_ds.Value;
        cfg.gust.t_g       = h.t_g.Value;
        cfg.time.t_end     = max(base.time.t_end, 3*h.t_g.Value);
        cfg.geom.L         = h.L.Value;
        % The spar box keeps its proportions to the chord.
        s = h.chord.Value / base.geom.chord;
        cfg.geom.chord     = h.chord.Value;
        cfg.geom.box_w     = s * base.geom.box_w;
        cfg.geom.box_h     = s * base.geom.box_h;
        cfg.geom.wall_t    = h.wall.Value / 1e3;
        cfg.material.E     = h.E.Value * 1e9;
        cfg.damping.zeta   = h.zeta.Value / 100;
        cfg.lqr.r_command  = h.r.Value;
        cfg.control.delay  = h.delay.Value / 1e3;
        cfg.aero.plant_model = h.aero.Value;
        cfg = aglas_derive(cfg);
    end

    function on_run(~, ~)
        playing = false;
        busy('Running ...');
        try
            R = aglas_analyse(read_inputs(), lower(h.ctrl.Value));
        catch err
            fail(err);
            return;
        end
        o = R.open;  c = R.control;
        cla(ax.tip);    plot(ax.tip, o.t, o.tip, 'LineWidth', 1.5);
        cla(ax.moment); hold(ax.moment, 'on');
        plot(ax.moment, c.t, c.moment_open/1e3, 'LineWidth', 1.3);
        plot(ax.moment, c.t, c.moment_closed/1e3, 'LineWidth', 1.6);
        legend(ax.moment, {'open loop', h.ctrl.Value}, 'Location', 'northeast');
        cla(ax.delta);  plot(ax.delta, c.t, c.delta_deg, 'LineWidth', 1.5);
        cla(ax.fos);    hold(ax.fos, 'on');
        plot(ax.fos, o.x, min(o.FoS_span, R.cfg.safety.fos_plot_cap), 'LineWidth', 1.6);
        yline(ax.fos, R.cfg.safety.fos_target, '--', 'target');
        yline(ax.fos, R.cfg.safety.fos_critical, '--', 'critical');
        ylim(ax.fos, [0 R.cfg.safety.fos_plot_cap]);
        draw_wing(find(abs(o.tip) == o.peak_tip, 1));
        h.table.Data = {
            'First bending frequency',              sprintf('%.3f Hz', o.freq_hz(1));
            'Semi-span mass',                       sprintf('%.1f kg', o.mass);
            'Peak tip deflection',                  sprintf('%.3f m', o.peak_tip);
            'Peak root stress',                     sprintf('%.1f MPa', o.peak_stress/1e6);
            'Minimum factor of safety',             sprintf('%.2f', o.min_FoS);
            'Peak root moment, open loop (control plant)',  sprintf('%.1f kN m', c.peak_open/1e3);
            'Peak root moment, controlled',         sprintf('%.1f kN m', c.peak_closed/1e3);
            'Peak load reduction',                  sprintf('%.1f %%', c.reduction_pct);
            'Time on the deflection limit',         sprintf('%.1f %%', c.saturated_pct)};
        if isempty(R.notes)
            h.notes.Value = 'Within the range where the model assumptions hold.';
        else
            h.notes.Value = R.notes(:);
        end
        idle();
    end

    function on_flutter(~, ~)
        busy('Sweeping airspeed ...');
        try
            cfg = read_inputs();
            fem = beam_fem(cfg);
            res = flutter_pk(cfg, fem, modal_analysis(fem, cfg.flutter.n_modes));
        catch err
            fail(err);
            return;
        end
        cla(ax.freq); plot(ax.freq, res.U, res.freq_hz, 'LineWidth', 1.3);
        cla(ax.damp); plot(ax.damp, res.U, res.g, 'LineWidth', 1.3);
        yline(ax.damp, 0, 'k-');  ylim(ax.damp, [-1 0.5]);
        if isnan(res.flutter_speed)
            msg = sprintf('No flutter found up to %.0f m/s.', cfg.flutter.U(end));
        else
            msg = sprintf('Flutter at %.1f m/s, %.2f Hz (incompressible theory).', ...
                          res.flutter_speed, res.flutter_freq_hz);
            xline(ax.damp, res.flutter_speed, '--');
        end
        title(ax.freq, msg);
        h.notes.Value = msg;
        tabs.SelectedTab = t3;
        idle();
    end

    function on_play(~, ~)
        if isempty(R), return; end
        if playing, playing = false; return; end
        playing = true;
        tabs.SelectedTab = t2;
        for k = 1:16:numel(R.open.t)
            if ~isvalid(fig) || ~playing, return; end
            draw_wing(k);
            drawnow;
        end
        playing = false;
    end

    function on_reset(~, ~)
        h.U.Value = base.flight.U_inf;     h.U_ds.Value = base.gust.U_ds;
        h.t_g.Value = base.gust.t_g;       h.L.Value = base.geom.L;
        h.chord.Value = base.geom.chord;   h.wall.Value = 1e3*base.geom.wall_t;
        h.E.Value = base.material.E/1e9;   h.zeta.Value = 100*base.damping.zeta;
        h.ctrl.Value = 'LQG';              h.r.Value = 0.3;
        h.delay.Value = 0;                 h.aero.Value = 'quasisteady';
        on_run();
    end

    % ------------------------------------------------------------ helpers --
    function draw_wing(k)
        o = R.open;
        lim = 1.15 * max(o.peak_tip, 1e-6);
        plot(ax.wing, o.x, o.w(k, :), 'LineWidth', 4);
        ylim(ax.wing, [-lim lim]);  xlim(ax.wing, [0 o.x(end)]);
        title(ax.wing, sprintf('Wing deflection (open loop), t = %.2f s, tip %.3f m', ...
                               o.t(k), o.tip(k)));
    end

    function busy(msg)
        h.run.Enable = 'off';  h.flutter.Enable = 'off';
        h.notes.Value = msg;   drawnow;
    end

    function idle()
        h.run.Enable = 'on';   h.flutter.Enable = 'on';  drawnow;
    end

    function fail(err)
        % Old curves next to new inputs would be mistaken for the new result.
        R = [];
        structfun(@cla, ax);
        h.table.Data = {};
        h.notes.Value = ['Could not compute this case: ' err.message];
        idle();
    end

    function heading(txt)
        l = uilabel(left, 'Text', txt, 'FontWeight', 'bold');
        l.Layout.Column = [1 2];
    end

    function e = number(txt, val, lims)
        uilabel(left, 'Text', txt);
        e = uieditfield(left, 'numeric', 'Value', val, 'Limits', lims, ...
                        'Tooltip', sprintf('%g to %g', lims));
    end

    function d = choice(txt, items)
        uilabel(left, 'Text', txt);
        d = uidropdown(left, 'Items', items);
    end

    function b = button(txt, fcn)
        b = uibutton(left, 'Text', txt, 'ButtonPushedFcn', fcn);
    end

    function a = axes_in(parent, ttl, xl, yl)
        a = uiaxes(parent);
        title(a, ttl); xlabel(a, xl); ylabel(a, yl); grid(a, 'on');
    end
end
