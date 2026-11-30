# agents.md — `mola_imu_preintegration`

Minimal key insights for working in this repo. Keep this file short and in sync with the code.

## What this package is
A lightweight MOLA package (ROS 2, depends on MRPT 2.x) for IMU data manipulation, rough
calibration, gyro-based trajectory reconstruction for LiDAR deskew, and full on-manifold
preintegration (ΔR/ΔV/ΔP, covariance, bias Jacobians) with a gravity-in-map estimator built on it.
Everything is GTSAM-free: MRPT Lie algebra only.

## Layout
- `include/mola_imu_preintegration/` — public headers (namespace `mola::imu`).
- `src/` — implementations. `register.cpp` is an (empty) RTTI initializer.
- `tests/` — `mola_add_test(...)` per file; run via colcon/ctest.

## Core components
- `ImuIntegrator` + `incremental_rotation()` — gyro-only rotation preintegration,
  `ΔR ← ΔR · Exp((ω − b_g)·dt)`. Bias subtracted in IMU frame, then rotated to body via `sensor_pose`.
- `ImuTransformer` — moves raw readings to `base_link`: rotates ω/accel and applies the rigid-body
  lever arm `a_body = R·a_imu − α×t − ω×(ω×t)`. Stateful (one instance per IMU); uses EMA low-pass
  filters for α (finite-diff) and the centripetal ω, set by cut-off frequency (20 Hz default; per-sample
  factor from each reading's dt), or by the legacy per-sample `*_lpf_alpha` if > 0. Output `IMU_W*`
  channels stay full-bandwidth. Accel is converted to m/s² by `accel_scale` (0 = auto: units of g if
  the mean norm of the valid readings over their first 0.5 s is below 3, then frozen).
- `ImuAverager` — decimates a high-rate stream to one reading per period, the **average** of the
  period (ω and accel over finite readings; quaternion from the newest; stamp = batch mean). Keeping
  one raw reading instead aliases motor/propeller vibration into whatever consumes it. Apply
  `ImuTransformer` before it (raw rate), never after.
- `ImuInitialCalibrator` — at-rest bias + pitch/roll from averaged gravity; prefers IMU orientation
  quaternion when present. Accel bias is only observable along gravity unless orientation is used.
  Readiness can be a **time window** (`window_seconds`, opt-in: the class default 0 keeps the legacy
  sample-count rule), so it means the same averaging on any IMU rate; with a window set,
  `required_samples` degrades to a floor. `max_direction_dispersion` (also default 0, i.e. gate off)
  defers readiness while the buffered accel directions say the window is motion rather than gravity,
  released by `dispersion_timeout`. The shipped LO pipelines opt into both. `bias_gyro` is a plain mean: real rotation on a moving start, do not wire it
  into a preintegrator without a staticness gate.
- `ImuBiasTracker`: per-sensor-label gyro and accel bias, as random walks (a Kalman filter each),
  in the IMU SENSOR frame. Updated by standstill windows it detects itself (sliding window with
  running sums: gyro/accel RMS about their means, |accel| close to g, gyro mean within
  max(abs gate, k sigma) of the propagated estimate; at rest only the accel bias ALONG gravity is
  observable, relative to `gravity_magnitude`) and by external measurements (sensor frame; older
  ones de-weighted by the random walk). Offsets beyond the gate that agree with each other for
  `gyro_reacquire_time` in total (2 windows if "static" hints touch them), and within what the
  prior allows, mean the bias changed: covariance reset to the prior. Offsets within the gate but
  beyond k sigma inflate the covariance.
  Smooth low-vibration motion (slow turns, wide curves) passes as standstill from the IMU alone:
  `add_motion_hint()` vetoes windows; hints are point events holding forward (hint both ends of
  an increment; sources merged, a >10 s jump back is a clock jump); once any hint arrives readings
  wait for hints (up to `max_hint_latency`;
  `flush()` at the end), so late LiDAR odometry hints still count. Eigenvalue floors on the
  posterior; covariance growth capped at the prior; garbage readings and stamps ignored.
- `LocalVelocityBuffer` — time-keyed ring of v/a/ω/orientation; YAML (de)serialize; window queries.
- `trajectory_from_buffer()` — dead-reckons an SE(3) trajectory around `t=0` from one orientation
  anchor + one velocity anchor + IMU ω/accel. Specific force → coordinate accel via
  `ac_b = a_b + Rᵀ_ga·g_world`. Default rotation steps use the mean of the step's two gyro
  readings (trapezoidal), with ω interpolated at nodes between IMU stamps (t=0, anchors).
  `use_higher_order` uses jerk/α Taylor terms instead.

## Conventions / gotchas
- Frames: angular/linear quantities in body (`base_link`) frame; orientations are global,
  gravity-aligned. Gravity vector default `(0,0,-9.81)`; accel-at-rest reads `(0,0,+g)`.
- Quaternion YAML order is `[x,y,z,w]` (ROS/REP-103).
- `cov_gyro`/`cov_acc` are consumed by `ImuPreintegrator` (covariance propagation) and hence by
  `MapGravityEstimator`; `ImuIntegrator` still ignores them.
- `trajectory_from_buffer` uses the sample closest to the **latest** timestamp as the anchor and
  integrates forward+backward; if the buffer lacks the minimum anchors (one orientation, one
  velocity, one gyro and one accel sample) it returns an **empty trajectory** instead of throwing,
  so callers skip integration for that scan.
- `ImuTransformer::process()` finite-difference `dt`: below `MIN_SANE_DT` (0.1 ms, so IMUs up to
  10 kHz work) a sample is a near-duplicate timestamp and leaves the filter state and reference
  sample untouched; a negative dt or a gap over 1 s restarts the filters like the first sample.
  Never substitute a default dt: at a high IMU rate that silently rescales the angular acceleration.

- **ABI and versions**: shared libraries get the SOVERSION `MAJOR.MINOR` of `package.xml`, so a
  patch release must keep the ABI. Changing the layout of a public type (data members added,
  removed or reordered, virtual functions) or an exported signature needs a minor bump
  (`catkin_prepare_release --bump minor`): otherwise packages built against the previous patch
  release load the new library and silently corrupt memory (e.g. a struct grown by the library
  overruns the caller's stack copy).
- **Compatibility gates:** when code is gated by a header check, feature macro or version test (`__has_include`, `*_HAS_*`, `MRPT_VERSION >= ...`) only so it builds against dependency versions already released in the active ROS 2 distros, add it to "Compatibility gates" below (gate, dependency, first version with it, date). About once a month, check whether every active (non-EOL) ROS 2 distro ships that version (`ros/rosdistro` `<distro>/distribution.yaml`, then the binary sync); once all do, delete the fallback code and the entry.

## Full on-manifold preintegration + gravity-in-map estimation (2026-07)

Three additions, all GTSAM-free (MRPT Lie algebra only):

- `so3_jacobians.h` -- SO(3) right Jacobian `Jr` and its inverse, closed form
  with Taylor branches below 1e-4 rad. NOTE: `Jr` is NOT
  `mrpt::poses::Lie::SO<3>::jacob_dexpe_de()`, which returns the 9x3 Jacobian of
  the flattened rotation MATRIX w.r.t. the tangent vector: a different object.
- `ImuPreintegrator` -- real Forster preintegration: `dR`/`dV`/`dP`, the 9x9
  covariance (`[theta,v,p]` order), and the five first-order bias Jacobians, so
  a bias update needs no re-integration. `ImuIntegrator` stays as the cheap
  ROTATION-ONLY path (its name and docstring still oversell it, see
  `~/plans/800_imu.md`). Discretization is standard Euler-forward (reading held
  over the FOLLOWING dt, rotation taken at the step start), chosen over a
  midpoint rule because it keeps state, Jacobians and covariance mutually
  consistent; error is first order in dt, far below sensor noise at real rates.
  Inputs MUST already be body-frame (use `ImuTransformer`); an assertion
  enforces `sensor_pose` is unset or identity.
- `MapGravityEstimator` -- estimates the GRAVITY VECTOR IN THE MAP FRAME plus
  both IMU biases, over a sliding window of intervals, from preintegrated IMU
  aided by an external odometry's attitudes and velocities. Rearranging the
  delta definition, `g = (v_j - v_i - R_i dV_ij)/dt`, makes every interval a
  direct gravity measurement in which body acceleration CANCELS: unlike
  averaging accelerometers, it stays valid while moving arbitrarily. Unknowns
  are 9 scalars regardless of window length, so there are no attitude variables
  and no gauge to pin. `correction()` is the yaw-free rotation that levels the
  frame; `correction * R_odometry` is the gravity-consistent attitude.

Load-bearing details, do not "simplify" them away:
- QUALITY IS REPORTED, NOT GATED. `Result::converged` means only "usable": enough intervals in the
  window and an invertible information matrix. It says nothing about accuracy; that is the earned
  `pitch_sigma`/`roll_sigma`, which the consumer must use as the weight of whatever constraint it
  builds. A former `max_tilt_sigma_deg` parameter filtered results internally and its 3 deg default
  silently disabled the estimator on real MEMS hardware, where honest per-window tilt sigmas of
  several degrees are normal under vehicle motion; it was REMOVED (feature macro
  `MOLA_IMU_PREINTEGRATION_MAP_GRAVITY_UNGATED_CONVERGENCE`), and `load_from()` warns if a stale
  config still sets it. Do not reintroduce an internal quality threshold.
- A SHORT WINDOW is confidently wrong, not merely uncertain. Until enough intervals accumulate the
  solution is pulled by the |g| soft constraint and the bias priors, and that pull is a BIAS the
  linearized covariance cannot see, so the earned sigma understates the error: measured on Oxford
  Spires, error/sigma runs ~3.6 over the first 100 s and settles at ~1.2 after ~130 intervals.
  `min_intervals_for_convergence` is the knob for this, and it is a data-quantity precondition, not
  the accuracy gate removed above. Do not try to fix this with an initial guess: Gauss-Newton
  reaches the same minimum from any starting point (verified, including an upside-down one), so
  seeding changes the iteration count and nothing else.
- The two residuals live in the public static `gravity_residual()` / `rotation_residual()`, used by
  BOTH the solver and `test-map-gravity-estimator`, so the analytic Jacobians are checked against
  numerical differentiation of the very code that ships. The rotation-residual Jacobian in
  particular is subtle enough that a wrong one still passes every end-to-end recovery test.
- The zero-anchored BIAS PRIORS and the |g| soft constraint are what keep the
  problem conditioned. Accel bias is only separable from a tilt given ROTATION
  EXCITATION; on a straight, level, constant-attitude run the two are
  indistinguishable and the prior is all that bounds the answer.
- The INTERVAL-COVERAGE GUARD (`min_interval_coverage`, default 0.95) rejects
  an interval whose IMU samples do not span it. A partial delta attributed to a
  whole interval corrupts the constraint SILENTLY; this exact bug cost a long
  debugging session in `mola_mapper`.
- Rejecting an interval is always safe here (the unknowns are global, so
  nothing is left unconstrained), unlike a full-state formulation which needs
  fallback priors.
- `ImuIntegrationParams::cov_gyro`/`cov_acc` are continuous-time noise
  DENSITIES (not per-sample covariances); consumers scale them by the sample
  period. They default to `DEFAULT_GYRO_NOISE_DENSITY` / `DEFAULT_ACCEL_NOISE_DENSITY`
  (1.7e-4 rad/s/sqrt(Hz), 2.0e-3 m/s^2/sqrt(Hz)), an industrial-grade MEMS
  datasheet figure. They used to default to IDENTITY (sigma=1, ~1000x worse
  than any real sensor), which made every "earned" sigma enormous and stopped
  the estimator from ever reporting convergence. Field deployments commonly
  inflate the datasheet density several-fold to absorb vibration.

See `~/plans/801_lio_imu_preintegration_gravity.md` for the design and status.

## Build & test
Standard MOLA/colcon build (see root MOLA repo). Tests are plain executables that return non-zero
on failure and use MRPT `ASSERT_*` macros.

## Style
clang-format-14 (`scripts/formatter.sh`); American spelling; no one-line `if`; one variable per
declaration; anonymous namespaces over `static`; avoid em dashes.

## Active improvement plan
See `~/plans/800_imu.md` for the in-progress review (math gaps, missing `ImuTransformer` tests,
covariance/Jacobian TODOs). Keep that doc's checkboxes updated as work lands.

## Compatibility gates

None.
