function T = run_control_cases(jobs, rec)
%RUN_CONTROL_CASES  Evaluate controllers in turbulence plus a discrete gust.
%
%   T = RUN_CONTROL_CASES(jobs, rec)
%
%   jobs is a table with one row per simulation:
%     U         airspeed flown [m/s]
%     U_design  airspeed the LQG (and the feedforward path model) is designed at
%     r         LQR command weight
%     kind      'none', 'lqg', 'integral' or 'adaptive'
%     mu        update gain of the integral or adaptive term
%     delay     command-to-surface latency [s]
%     d_design  latency the LQG is designed for [s]; 0 means unaware of it
%     seed      turbulence realisation
%     nmodes    structural modes in the simulated wing (design uses 3)
%     noise     1 to add sensor and probe noise
%
%   'integral' is a linear, fixed-gain leaky integral of root strain: the same
%   update law as 'adaptive' with one tap and a constant reference, so it uses
%   no gust measurement. 'adaptive' is filtered-x LMS on a probe 10 m ahead,
%   100 taps, leakage 1e-4 per update, starting from zero weights.
%
%   rec has fields T (record length), t_eval (start of RMS window) and t_gust
%   (arrival of a 10 m/s, 2 s one-minus-cosine gust), all in seconds. RMS is
%   taken over [t_eval, t_gust), the gust peak over the 6 s after t_gust.

    n = height(jobs);
    rms_M = nan(n,1); peak_M = nan(n,1); sat = nan(n,1); note = strings(n,1);
    J = table2struct(jobs);
    parfor i = 1:n
        try
            [rms_M(i), peak_M(i), sat(i)] = one_case(J(i), rec);
        catch err
            note(i) = string(err.identifier);
        end
    end
    T = [jobs, table(rms_M, peak_M, sat, note)];
end

function [rm, pk, st] = one_case(j, rec)
    cfg = aglas_config('baseline');
    cfg.lqr.r_command = j.r;
    fem = beam_fem(cfg);

    cd_ = cfg;  cd_.flight.U_inf = j.U_design;
    mdd = modal_analysis(fem, cfg.fem.n_modes);
    Pd  = plant_statespace(cd_, fem, mdd, control_surface(cd_, fem, mdd));
    base = lqg_design(cd_, with_delay(Pd, j.d_design));

    c = cfg;  c.flight.U_inf = j.U;  c.control.delay = j.delay;
    c.sensor.simulate_noise = j.noise > 0;
    md = modal_analysis(fem, j.nmodes);
    P  = plant_statespace(c, fem, md, control_surface(c, fem, md));

    dt = 2e-4;
    t  = (0:dt:rec.T).';
    ct = cfg;  ct.turb.seed = j.seed;
    [w, tw] = gust_von_karman(ct, rec.T + 1, cfg.time.dt_out);
    wg = interp1(tw(:), w(:), t, 'linear', 0) + ...
         gust_one_minus_cos(t.' - rec.t_gust, cfg.gust.U_ds, cfg.gust.t_g).' .* (t >= rec.t_gust);

    switch char(j.kind)
        case 'none',  ctrl = struct('type', 'none');
        case 'lqg',   ctrl = base;
        case 'integral'
            ctrl = base;
            ctrl.ff = feedforward_design(cd_, Pd, base, struct('adapt', true, ...
                        'mu', j.mu, 'leak', 1e-4, 'n_taps', 1));
            ctrl.ff.ref = ones(size(t));
        case 'adaptive'
            ctrl = base;
            ctrl.ff = feedforward_design(cd_, Pd, base, struct('adapt', true, ...
                        'mu', j.mu, 'leak', 1e-4));
    end
    o  = closed_loop_sim(c, P, ctrl, t, wg);
    ev = t >= rec.t_eval & t < rec.t_gust;
    gw = t >= rec.t_gust & t < rec.t_gust + 6;
    rm = sqrt(mean(o.moment(ev).^2)) / 1e3;
    pk = max(abs(o.moment(gw))) / 1e3;
    st = 100 * o.saturated.position;
end

function P = with_delay(P, T)
%WITH_DELAY  Append a first-order Pade model of an input delay to a plant.
%   exp(-s*T) ~ -1 + 2/(1 + s*T/2), one extra state driven by the command.
    if T == 0, return; end
    n = P.n_states;
    P.A  = [P.A, 2*P.B; zeros(1, n), -2/T];
    P.B  = [-P.B; 2/T];
    P.Bw = [P.Bw; 0];
    P.C  = [P.C, 2*P.D];     P.D  = -P.D;
    P.Cz = [P.Cz, 2*P.Dz];   P.Dz = -P.Dz;
    P.n_states = n + 1;
end
