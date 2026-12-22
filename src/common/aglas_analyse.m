function R = aglas_analyse(cfg, controller)
%AGLAS_ANALYSE  Open-loop wing analysis and one closed-loop case, in memory.
%
%   R = AGLAS_ANALYSE(cfg)
%   R = AGLAS_ANALYSE(cfg, controller)     controller 'none', 'lqg' or 'mrac'
%
%   The computation behind the graphical interface, kept separate from it so
%   it can be tested without a window. It uses the same library calls as
%   pipeline stages 2, 3 and 6 but reads and writes no files.
%
%   R.open     tip deflection, stress and factor of safety from the analysis
%              pipeline (Kussner gust lag, wing in still air)
%   R.control  root moment with and without the controller, both from the
%              control plant so the comparison is like for like
%   R.notes    cell array of model-validity warnings that apply to the result

    if nargin < 2, controller = 'lqg'; end
    cfg = aglas_derive(cfg);
    R.cfg = cfg;
    R.notes = {};

    fem = beam_fem(cfg);
    md  = modal_analysis(fem, cfg.fem.n_modes);
    t   = 0:cfg.time.dt_out:cfg.time.t_end;
    wg  = gust_one_minus_cos(t, cfg.gust.U_ds, cfg.gust.t_g);
    [ts, ~, U_dof, info] = solve_modal_response(cfg, fem, md, t, wg, ...
                                                'kussner', cfg.gust.t_g/20);
    rec = recover_bending(cfg, fem, U_dof.');

    o.t        = ts(:);
    o.wg       = wg(:);
    o.x        = rec.x(:);
    o.w        = [zeros(numel(ts), 1), U_dof(:, fem.idx_w)];
    o.tip      = o.w(:, end);
    o.FoS_span = cfg.material.sigma_yield ./ max(max(abs(rec.stress), [], 2), eps);
    o.min_FoS  = min(o.FoS_span);
    o.peak_tip = max(abs(o.tip));
    o.peak_stress = max(abs(rec.stress(:)));
    o.peak_moment = max(abs(rec.moment(:)));
    o.freq_hz  = md.freq_hz(:);
    o.type     = md.type;
    o.mass     = cfg.section.m_total * cfg.geom.L;
    R.open = o;

    if ~info.linear_aero_ok
        R.notes{end+1} = sprintf(['Peak incidence change %.1f deg exceeds the %.0f deg ' ...
            'linear-aerodynamics limit: loads are an upper bound.'], ...
            info.d_alpha_deg, cfg.limits.max_delta_alpha);
    end
    if o.peak_tip > cfg.limits.max_tip_defl_frac * cfg.geom.L
        R.notes{end+1} = sprintf(['Tip deflection is %.0f %% of span, beyond the %.0f %% ' ...
            'small-deflection limit of the beam model.'], ...
            100*o.peak_tip/cfg.geom.L, 100*cfg.limits.max_tip_defl_frac);
    end
    if o.min_FoS < 1
        R.notes{end+1} = 'Stress exceeds yield: the linear result past this point is not physical.';
    end

    P    = plant_statespace(cfg, fem, md, control_surface(cfg, fem, md));
    if max(real(eig(P.A))) > 0
        R.notes{end+1} = sprintf(['The control plant is unstable at %.0f m/s; the ' ...
            'closed-loop comparison is not meaningful here.'], cfg.flight.U_inf);
    end
    dt   = 2e-4;
    tc   = (0:dt:max(6, 3*cfg.gust.t_g)).';
    wc   = gust_one_minus_cos(tc.', cfg.gust.U_ds, cfg.gust.t_g).';
    r0   = closed_loop_sim(cfg, P, struct('type', 'none'), tc, wc);
    switch lower(controller)
        case 'none', r1 = r0;
        case 'lqg',  r1 = closed_loop_sim(cfg, P, lqg_design(cfg, P), tc, wc);
        case 'mrac'
            base = lqg_design(cfg, P);
            r1 = closed_loop_sim(cfg, P, mrac_design(cfg, P, base, ...
                     struct('gamma', 0.5, 'sigma', 0.05)), tc, wc);
        otherwise
            error('aglas_analyse:controller', 'Unknown controller "%s".', controller);
    end
    c.t             = tc;
    c.moment_open   = r0.moment(:);
    c.moment_closed = r1.moment(:);
    c.delta_deg     = rad2deg(r1.delta(:));
    c.peak_open     = r0.peak.moment;
    c.peak_closed   = r1.peak.moment;
    c.reduction_pct = 100 * (1 - r1.peak.moment / r0.peak.moment);
    c.saturated_pct = 100 * r1.saturated.position;
    R.control = c;
end
