function state = test_analyse(state)
%TEST_ANALYSE  The computation behind the graphical interface.

fprintf('\n-- interactive analysis --\n');

cfg = aglas_config('baseline');
state = aglas_assert(state, 'aglas_derive leaves an unedited configuration unchanged', ...
    isequal(aglas_derive(cfg), cfg), '');

% Editing geometry and rederiving must equal hand values, not stale ones.
c = cfg; c.geom.chord = 2; c.material.E = 50e9; c.geom.ea_frac = 0.4;
c = aglas_derive(c);
state = aglas_assert(state, 'derived fields follow an edited configuration', ...
    c.aero.semi_chord == 1 && abs(c.material.G - 50e9/2.66) < 1 && ...
    abs(c.aero.a_ea + 0.2) < 1e-12 && abs(c.section.EI - 50e9*c.section.I) < 1, '');

cfg.lqr.r_command = 0.3;
R = aglas_analyse(cfg, 'lqg');
state = aglas_assert(state, 'analysis reproduces the pipeline factor of safety', ...
    abs(R.open.min_FoS - 2.037) < 2e-3, sprintf('%.4f vs 2.037', R.open.min_FoS));
state = aglas_assert(state, 'analysis reproduces the documented LQG reduction', ...
    abs(R.control.reduction_pct - 52.9) < 0.1, sprintf('%.1f %%', R.control.reduction_pct));
state = aglas_assert(state, 'analysis reports the linear-aerodynamics limit', ...
    any(contains(R.notes, 'linear-aerodynamics')), '');
end
