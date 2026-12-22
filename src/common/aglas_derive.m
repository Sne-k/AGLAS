function cfg = aglas_derive(cfg)
%AGLAS_DERIVE  Recompute every configuration field that depends on another.
%
%   cfg = AGLAS_DERIVE(cfg)
%
%   Call this after changing any geometry or material field of a configuration
%   from AGLAS_CONFIG. Without it the shear modulus, aerodynamic reference
%   lengths and section stiffness keep describing the previous wing.

    cfg.material.G = cfg.material.E / (2 * (1 + cfg.material.nu));

    cfg.aero.semi_chord  = cfg.geom.chord / 2;
    cfg.aero.AR          = 2 * cfg.geom.L / cfg.geom.chord;   % full-wing aspect ratio
    cfg.aero.cl_alpha_2d = 2 * pi;                  % thin-airfoil value  [1/rad]
    % Distance from mid-chord to elastic axis, non-dimensional on semi-chord.
    % Positive aft. Theodorsen's 'a'.
    cfg.aero.a_ea = (cfg.geom.ea_frac - 0.5) / 0.5;

    cfg.section = section_properties(cfg);
end
