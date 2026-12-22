# AGLAS

Adaptive Gust Load Alleviation System. Aeroelastic analysis and gust load
alleviation control for a flexible aircraft wing, in MATLAB.

A slender wing is idealised as a clamped-root cantilever beam and discretised
with finite elements. The project computes its free-vibration characteristics,
its transient response to atmospheric gusts, the resulting stress and strain
fields, the factor of safety, the wall thickness needed to meet a safety
target, and the aeroelastic stability boundary. It then designs, tunes and
simulates a closed-loop controller that cuts the peak gust load in half.

Everything is plain MATLAB with no toolbox dependencies. The unsteady
aerodynamics needs only `besselj` and `bessely`; the turbulence model is
synthesised directly rather than through a filter design function; and the
Riccati, Lyapunov and controllability routines are written out rather than
taken from the Control System Toolbox. The analysis code also runs unmodified
under GNU Octave. Only the Simulink model needs Simulink.

## Quick start

Open-loop analysis, twelve stages plus the verification suite:

```matlab
run_aglas                    % verification suite, then all 12 stages
run_aglas('main')            % main pipeline only        (c1p ... c6p)
run_aglas('supplementary')   % supplementary only        (c1m ... c6m)
run_aglas('tests')           % verification suite only
```

`run_aglas('main')` and `run_aglas('supplementary')` still run the full
verification suite first and abort if any check fails; pass `false` as a
second argument to skip it, e.g. `run_aglas('main', false)`. The
supplementary pipeline reads the structural model and gust response written
by the main pipeline (`c3m`, `c4m`), so `run_aglas('supplementary')` on its
own only works after `run_aglas('main')` has been run at least once — for a
single self-contained run, use `run_aglas` or `run_aglas('both')`.

Closed-loop control, in Simulink:

```matlab
cd simulink
aglas_sim_setup      % design the controller
build_gla_model      % generate and open aglas_gla.slx
compare_simulink     % run it and check against the MATLAB reference
```

A full open-loop run takes about two minutes and writes `.mat` results to
`data/`, figures to `results/` and an animated GIF to `animation/`.

To change the wing, edit `src/common/aglas_config.m`. Nothing else hard-codes
a physical parameter.

To explore interactively, run `aglas_app` in `gui/`: change the wing, gust and
controller, and see the response, factor of safety, flutter boundary and an
animation.

![AGLAS interface](docs/report/gui.png)

A written report is in `docs/report/`.

## Results

Baseline wing: 10 m semi-span, 1.5 m chord, aluminium 2024-T3 box spar, under a
10 m/s one-minus-cosine gust of 2 s duration at 50 m/s.

### Structure and loads

| Quantity | Value |
|---|---|
| First bending frequency | 2.100 Hz |
| Second bending frequency | 13.149 Hz |
| First torsion frequency | 21.859 Hz |
| Peak tip deflection | 0.666 m, 6.7 % of span |
| Peak tip twist | 0.222 deg |
| Dynamic amplification factor | 1.041 |
| Peak root bending moment | 142.1 kN m |
| Peak root stress | 169.4 MPa, 49 % of yield |
| Minimum factor of safety | 2.037 |
| Wall thickness for a factor of safety of 2.5 | 11.42 mm, from 9.00 mm |
| Flutter speed | 314.8 m/s at 13.15 Hz |
| Divergence speed | 399.8 m/s |

### Gust load alleviation

A 25 % chord trailing-edge surface over 6.0 to 9.5 m of the semi-span, with a
20 degree deflection limit and a 150 deg/s rate limit.

The open-loop baseline in this table is 145.3 kN m rather than the 142.1 kN m
above. The analysis pipeline applies the Kussner gust-penetration lag but
models the wing in still air; the default control plant drops the Kussner lag
and instead includes quasi-steady aerodynamic feedback from the wing's own
motion, which is essential for a controller to be testable off its design
condition. The 2 % difference between them is the net of those two choices.

| Controller | Peak root moment | Reduction | Peak deflection |
|---|---|---|---|
| Open loop | 145.3 kN m | — | — |
| LQG | 68.4 kN m | 52.9 % | 17.9 deg |
| MRAC augmented | 71.8 kN m | 50.6 % | 17.2 deg |
| Policy search | 58.6 kN m | **59.6 %** | 20.0 deg |

With the unsteady control plant (`cfg.aero.plant_model = 'unsteady'`, see
below), which carries the Kussner lag as well as the wing's own circulation lag,
the open-loop peak is 141.2 kN m, within 0.6 % of the analysis pipeline, and
the ranking is unchanged:

| Controller | Unsteady, incompressible | Unsteady, compressible |
|---|---|---|
| Open loop | 141.2 kN m | 142.6 kN m |
| LQG | 69.4 kN m, 50.8 % | 69.4 kN m, 51.3 % |
| MRAC augmented | 71.7 kN m, 49.2 % | 71.8 kN m, 49.6 % |
| Policy search | 59.2 kN m, **58.1 %** | 59.8 kN m, **58.0 %** |

Under sustained von Karman turbulence the LQG cuts the root moment RMS from
30.0 to 14.1 kN m, a 53 % reduction, consistent with the discrete gust result.

The policy-search controller is the best of the three, but it buys that with
14 % more control effort and sits on the deflection limit where LQG leaves two
degrees unused. See the section on learned control below.

Figures are in `results/`.

## The model

**Structure.** Euler-Bernoulli beam elements with cubic Hermite interpolation
and consistent mass matrices, 20 elements by default. Each node carries
vertical deflection, bending rotation and torsional twist. Bending and torsion
are elastically uncoupled, because twist is measured about the elastic axis,
but are inertially coupled through the offset between that axis and the section
centre of gravity. That coupling is what makes bending-torsion flutter
possible; a bending-only beam cannot flutter at any speed.

**Aerodynamics.** Strip theory throughout. Gust loads use the Kussner indicial
function for gust penetration, evaluated by an exact recurrence. Flutter uses
Theodorsen's `C(k)` from Hankel functions, solved by the p-k method with
eigenvector-based mode tracking. The control plant uses the same strip theory
in the time domain, in one of two forms. The default is the quasi-steady limit,
C(k) = 1. The unsteady form realises C(k) with a two-state indicial lag (R.T.
Jones' fit to the Wagner function, or the compressible fit of Leishman and
Nguyen, AIAA J. 28(5), 1990), adds the apparent-mass terms and the Kussner gust
lag, and optionally applies Prandtl-Glauert compressibility. Its stability
boundary reproduces the p-k flutter result to 1 % (312 m/s and 13.21 Hz,
against 314.8 m/s and 13.15 Hz); with compressibility the boundary falls to
264 m/s.

One consequence is worth stating because it changes how the wing should be
thought about: **aerodynamic damping dominates structural damping.** The first
bending damping ratio is 0.30 in flight, not the 0.02 structural value. The
wing is far better damped in the air than the structural model alone suggests,
which limits how much any controller can add.

**Control.** An 8-state aeroservoelastic plant, three mass-normalised modes
plus a second-order actuator, or 18 states with the unsteady aerodynamic lags. LQG with an observer that estimates the gust as
a state alongside the structure, which is what turns the law from a purely
reactive loop into one with disturbance feedforward.

## Repository layout

```
run_aglas.m                     master runner for the open-loop pipeline
src/common/                     shared, verified library: structures,
                                aerodynamics, flutter, and control
src/main_pipeline/    c1p..c6p  wing, structure, gust response,
                                flutter, animation, stress
src/supplementary_pipeline/
                      c1m..c6m  gust models, mesh convergence, response
                                comparison, stress field, strain, sizing
simulink/                       closed-loop model, built by script
gui/                            interactive explorer, aglas_app
studies/                        scripts and results behind the controller
                                comparison (needs Parallel Computing Toolbox)
docs/report/                    project report, HTML source and PDF
tests/                          verification suite, 112 checks
docs/control-design-log.md      full control design record, including dead ends
data/                           generated .mat results
results/                        generated figures
```

## Verification

```matlab
addpath('tests'); run_all_tests
```

The same suite runs on GitHub Actions for every push to `main` and every pull
request (`.github/workflows/tests.yml`).

112 checks. The 76 physics checks are all against closed-form references rather
than previously recorded output; 7 check the unsteady control plant against
Theodorsen's `C(k)` and the p-k flutter boundary; the 14 control checks cover the Riccati,
Lyapunov and controllability routines against closed forms, and pin the
closed-loop results in the table above so a change to the controller cannot
silently move them; 10 cover the gust feedforward path and probe model; 5 cover the
interactive analysis. A suite that only compared against stored numbers would have locked in
the defects this code was written to remove.

| Check | Reference | Agreement |
|---|---|---|
| Cantilever bending frequencies | Euler-Bernoulli characteristic equation | 5e-6 % on mode 1 |
| Static tip deflection | `q*L^4/(8*EI)` | 4e-12 relative |
| Tip twist | `m*L^2/(2*GJ)` | 6e-15 relative |
| Root bending moment | `q*L^2/2` | 0.042 %, second-order convergent |
| Theodorsen `C(k)` | published tables, k = 0.1 to 1.0 | 8e-5 absolute |
| von Karman spectrum | its own -5/3 inertial slope | -1.6666 against -1.6667 |
| Divergence speed | `GJ*(pi/2L)^2/(c*e*cl_alpha)` | 0.026 % |
| Riccati solver | double integrator, `K = [1, sqrt(3)]` | residual 3e-15 |
| Lyapunov solver | scalar `A = -1, Q = 2`, `P = 1` | exact |
| LQG / MRAC / policy search | peak root moment reductions in the table above | reproduced to 0.1 % |

The Simulink model is checked separately against the MATLAB reference by
`compare_simulink`, and agrees to **0.003 %** on peak root moment and peak
command, and 0.007 % RMS over the waveform.

## Known limitations

These are properties of the model, not defects. The code warns at run time
when a result falls outside the range where its assumptions hold.

- **Incompressible aerodynamics.** Theodorsen theory is reliable below about
  Mach 0.3. The computed flutter speed is Mach 0.93 at sea level, so it is
  indicative rather than certifiable.
- **Linear aerodynamics.** A 10 m/s gust at 50 m/s is an 11.3 degree change of
  incidence, beyond the roughly 10 degrees over which lift stays proportional
  to incidence. Computed loads are an upper bound.
- **Strip theory.** No induced-flow correction and no tip relief, so loads near
  the tip are overestimated.
- **Linear beam theory.** Deflections assumed small. The code warns above 10 %
  of span; the baseline reaches 6.7 %.
- **Prismatic, unswept, untapered.** No sweep, taper or spanwise variation.
- **Clamped wing, no rigid-body motion.** The aircraft cannot pitch or plunge,
  which is where much of the published benefit of long-range lidar preview
  comes from. The preview sweep above is a statement about this wing, not
  about lidar in general.
- **The default control plant is quasi-steady.** It omits the `C(k)` phase lag
  and loses stability at about 216 m/s, well below the 314.8 m/s flutter speed.
  Use it for design well below that boundary. The unsteady plant reproduces the
  p-k boundary to 1 %, but the design-log experiments were measured with the
  quasi-steady one.
- **Compressibility is Prandtl-Glauert only.** The unsteady plant's
  compressible option scales lift slopes and lag rates with
  `beta = sqrt(1 - M^2)`, a linear subsonic correction that refuses to run
  above Mach 0.9. Its 264 m/s boundary is Mach 0.78, where transonic effects
  already matter; the apparent-mass terms stay incompressible.

## On learned control

LQG is exactly optimal, so there should be nothing to learn. It is optimal for
a different problem though: it minimises an integral quadratic cost on a linear
plant, while the structure is sized by the single largest moment and the real
loop has hard deflection and rate limits that LQR cannot represent.

Searching directly over four scales on the LQG gain, scored on the real
objective with saturation included, closes that gap and gives a 14 % further
reduction. It is not overfitted: tuned on one gust, it still wins by 9 to 21 %
on other gust durations, other amplitudes, continuous turbulence and an
off-design flight speed.

This is direct policy search, the derivative-free end of reinforcement
learning, and it is labelled as such rather than as deep RL. Deep RL would be
the wrong tool: the plant is known, low order and linear apart from two
saturations, so learning from scratch would spend orders of magnitude more
evaluations rediscovering what a Riccati equation gives in closed form. The
useful move is to start from that solution and search only over what it cannot
model.

## On the "adaptive" in AGLAS

The project is named for an adaptive system. The evidence here is
that a well-designed fixed controller does as well or better while the command
delay is short and known; adaptation gains as the delay grows or is unknown.

**Adaptive feedback (MRAC) does not earn its complexity.** MRAC is fully
implemented, as a Lyapunov-based augmentation of the LQG with normalisation,
sigma-modification and a parameter bound. It was evaluated against speed
variation, mass variation, control effectiveness loss, discrete gusts and
sustained turbulence. In every case it matched or underperformed the fixed-gain
LQG it augments. That is not a tuning failure: fixed-gain LQG is stable from
35 to 248 m/s and performs *better* at 80 m/s than at its 50 m/s design point,
because higher dynamic pressure hands it more control authority.

**Adaptive feedforward mainly buys tolerance.** Following Wildschek
et al. (AIAA 2006-6054) and Zeng et al. (JGCD 2010), a probe 10 m ahead of the
wing feeds an FIR filter that adapts online by filtered-x LMS
(`feedforward_design`, `ctrl.ff` in `closed_loop_sim`). It cuts turbulence
loads by about 75 to 80 % (63 to 70 % with noise and unmodelled modes), far
beyond the r = 0.3 LQG. So does an ordinary LQG
once it is redesigned for the airspeed and the command latency it will meet,
with a lower control weight and no gust sensor at all. Root moment RMS in
kN m, mean over ten turbulence fields not used for tuning:

| Condition | 50 m/s scheduled LQG | 50 m/s adaptive | 80 m/s scheduled LQG | 80 m/s adaptive |
|---|---|---|---|---|
| No delay | 3.57 | 3.44 | **2.45** | 3.43 |
| 10 ms delay, LQG told | 3.94 | 3.79 | 3.42 | 3.89 |
| 20 ms delay, LQG told | 4.47 | 3.92 | 5.01 | **3.85** |
| 10 ms delay, LQG not told | 5.25 | **3.79** | 59.4 (unstable) | **3.89** |
| 10 ms, sensor noise, 8-mode wing | 4.73 | 5.11 | 7.19 | 5.92 |

The r = 0.3 LQG designed at 50 m/s gives 16.8 and 16.0. Bold marks cases where
one side is lower in at least nine of the ten fields; the rest are ties within
the scatter. The adaptive controller is told neither the airspeed nor the
latency, so what it offers is insensitivity to a wrong model. A designer who
knows both, with a delay of 10 ms or less, gets the same or lower loads from the
simpler controller.

An earlier version of this section said adaptation beat every fixed
alternative at 80 m/s. That comparison never redesigned the LQG for 80 m/s, and
it was wrong.

Further cautions: the ten fields share one spectrum and differ only in phase, so
the true scatter is larger. The adaptive loop depends on the probe seeing the
same gust that reaches the wing (design log section 12.5), and its stability is
shown only by simulation. With leakage its weights end near zero, so it acts
as fast correction on root strain more than as a learned filter.

`docs/control-design-log.md` has the full evidence, every measurement and every
dead end.

## On gust preview

Doppler lidar can measure the gust 30 to 200 m ahead, and published load
alleviation designs are built around that warning time. A sweep of the
look-ahead distance (`probe_signal`, design log section 13) finds that on this
wing about 0.1 s of warning is all that helps:

| Look-ahead, 80 m/s | 0 m | 10 m | 25 m | 50 m | 100 m | 200 m |
|---|---|---|---|---|---|---|
| Fixed feedforward, frozen turbulence | -12 % | -55 % | -56 % | -55 % | -54 % | -54 % |
| Adaptive feedforward, frozen turbulence | -73 % | **-85 %** | -80 % | -74 % | -77 % | -70 % |
| Fixed feedforward, evolving turbulence (C = 1) | -12 % | -52 % | -46 % | -40 % | -35 % | -29 % |

Turbulence RMS against the r = 0.3 LQG, one turbulence field. Beyond about 10 m extra preview adds nothing even
with a perfect measurement, and once the gust evolves between sensor and wing
every extra metre costs performance. Timing is not the obstacle: with the
actuator limits removed, a perfect measurement taken at the wing itself cancels
99 % of the load, and a five times slower actuator still levels off at 10 m.
The fixed filters come from a linear design that ignores the deflection limit,
and they sit on it about 20 % of the time. Whether a preview controller designed
around the limit would gain more is untested.

## References

- Theodorsen, T. *General Theory of Aerodynamic Instability and the Mechanism
  of Flutter.* NACA Report 496, 1935.
- Bisplinghoff, R.L., Ashley, H. and Halfman, R.L. *Aeroelasticity.*
  Addison-Wesley, 1955.
- Hodges, D.H. and Pierce, G.A. *Introduction to Structural Dynamics and
  Aeroelasticity.* Cambridge University Press, 2nd ed., 2011.
- Wright, J.R. and Cooper, J.E. *Introduction to Aircraft Aeroelasticity and
  Loads.* Wiley, 2nd ed., 2014.
- Lavretsky, E. and Wise, K.A. *Robust and Adaptive Control.* Springer, 2013.
- EASA CS-25.341, discrete gust and continuous turbulence design criteria.
- MIL-HDBK-1797, von Karman and Dryden atmospheric turbulence models.
