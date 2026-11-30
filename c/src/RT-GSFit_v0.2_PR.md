# RT-GSFit v0.2.0: restructure the codebase and update the PCS interface

## Summary

- **New layout:** C code is in `c/`; Python code is in `python/rtgsfit`.
- **No Python needed to build.** The Makefile's `utility/mdsplus_const_to_file.py` step is replaced by a C tool, [`c/tools/write_preshot.c`](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/c/tools/write_preshot.c), which reads the preshot straight from MDSplus:
  ```sh
  make -C c SHOT=99000230 RUN_NAME=PRESHOT10
  ```
- **Breaking for the PCS:** source paths, `rtgsfit()` arguments, the MDSplus preshot layout and the capture format have changed. See the [PCS checklist](#pcs-checklist).
- **Same algorithm:** each call still does a least-squares fit, a finite-difference Poisson solve with a free-boundary correction, then finds the magnetic axis, x-points and boundary. Across six ST40 cases (11089, 14211 and 14816 at 30 and 100 ms), plasma current agrees with GSFit within 5e-5; the largest axis-position difference is 0.76 mm.
- **GSFit-style names** (`psi`, `fit_dof`, `MAG_AXIS`, `XPT`, …), with every node, shape and unit defined in one [data dictionary](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/documentation/data_dictionary.md).

## C changes

### Build

| v1 | v2 |
|---|---|
| `src/`, `src/Makefile` | `c/src/`, `c/Makefile` |
| `utility/mdsplus_const_to_file.py` (Python) | `c/tools/write_preshot.c` (C) |
| `constants.h` + generated `constants.c` | `preshot.h` + generated `preshot_sizes.h` and `preshot_data.c` |
| `lib/librtgsfit.so` | `c/build/librtgsfit.so` |

```sh
make -C c SHOT=<pulse> RUN_NAME=<run>   # read the preshot from MDSplus, then build
make -C c PRESHOT_FILE=<file>           # or from a preshot file written by Python
make -C c test                          # C unit tests (no preshot needed)
```

- **Requires:** C11 compiler, GNU make, `cmp` (diffutils), OpenBLAS with CBLAS/LAPACKE, NetCDF-C, and the MDSplus C library for the `SHOT=` route.
- **Source list changed** (e.g. `gradient.c` → `finite_difference.c`). Simulink builds should compile all of `c/src/*.c` and link `-lnetcdf`.
- `ARCH_FLAGS` defaults to `-march=native`; override it when building for a different machine.
- One preshot is compiled in at a time, so run one build at a time per checkout.

### Stored preshots

`SHOT`/`RUN_NAME` select the preshot, not the pulse being controlled. The v2 preshots are in `RTGSFIT` pulse `99000230`:

| Run | For | Difference |
|---|---|---|
| `PRESHOT10` | `st40_tepcs`, pulses ≥ 12551 (current campaign) | Includes the MCVC power supply, which also drives the lower merging-compression coil (MCB) from pulse 12551 |
| `PRESHOT11` | `st40_tepcs`, pulses < 12551 | No MCVC input; otherwise identical |
| `PRESHOT09` | `st40_magrun16` and PPAC, all pulses | Coil currents from `PSU2COIL`, so one preshot covers both coil eras |

- `PRESHOT10`/`PRESHOT11` were built by GSFit from the pulse 14922 machine description, `PRESHOT09` from pulse 14816.
- C checksums: `PRESHOT09` `510DB799`; `PRESHOT10`/`PRESHOT11` `431C9A97`.
- `COIL:MATRIX` is stored in the same orientation as v1's `COIL_MATRIX`, so the PCS reads it unchanged; `PRESHOT10`'s equals `RUN10`'s.
- `PRESHOT09`/`10`/`11` are the finalized names for the three preshots; the earlier v2 draft names `PRESHOT06`/`07`/`08` are superseded. The earlier schema used `SIZES:N_MEAS`, `MEAS:NAMES` and `COIL:SIGNALS`; the final schema uses `SIZES:N_FIT_TARGET`, `CONSTRAINT:MAG_SIGNALS` and `COIL:COIL_SIGNALS`. `PRESHOT04`/`05` also have `COIL:MATRIX` transposed.
- v2 can't read the v1 runs (`RUN10`, `RUN19`, …); those runs and `BEST` are unchanged.

### `rtgsfit()` arguments

See [`rtgsfit.h`](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/c/src/rtgsfit.h) and the full [v1 → v2 mapping](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/documentation/manual.md#113-rtgsfit-arguments).

| v1 | v2 |
|---|---|
| `lcfs_err_code` output | **Return value**: `int32_t` status bitmask (bits 1–32 unchanged; new bits for size and fit errors) |
| `meas_pcs` | `mag_signal`: the PCS magnetic signals, in `PRESHOT.CONSTRAINT:MAG_SIGNALS` order (pairs with `coil_signal`, see below) |
| `flux_norm`, `flux_total` | `psi_norm`, `psi` |
| `coef` | `fit_dof` |
| `chi_sq_err` | `chi_sq_magnetic` |
| `meas_model` | `constraint_reconstructed`. **Different meaning:** unweighted physical values, including the coil contribution |
| `lcfs_r`, `lcfs_z`, `lcfs_n` | Removed (always zero in v1); the boundary is computed offline |
| — | New outputs: `j_phi`, `constraint_measured`, `chi_sq_total` |

- Every array is followed by its `int32_t` length, checked on every call. Masks and integer outputs are `int32_t`.
- Keep `psi_norm` and `mask` between calls, as before. A failed call leaves them unchanged.
- `rtgsfit_get_sizes()` and `rtgsfit_get_preshot_checksum()` check buffer sizes and which preshot is compiled in.
- No memory allocation or file I/O. Not re-entrant: call from one thread, with OpenBLAS limited to one thread.

### Preshot layout and units

Preshot nodes are now grouped (`PRESHOT.SIZES`, `GRID`, `COIL`, `CONSTRAINT`, `FIT`, …). Sizes are compile-time enums, so there are no variable-length arrays.
Array descriptions list dimensions in C/Python order, e.g. `GRID:G_COIL` has `Dimensions: (SIZES.N_GRID, SIZES.N_COIL)`. MATLAB sees the axes in reverse order.

| v1 size | v2 size |
|---|---|
| `N_SENS_PCS` | `N_MAG_SIGNAL`: PCS magnetic signals passed to `rtgsfit()` (56 for ST40) |
| `N_MEAS` | `N_FIT_TARGET`: constraint + regularisation rows (72 for ST40) |
| `N_COEF` | `N_FIT_DOF`: fitted unknowns |
| — | `N_CONSTRAINT`: length of the constraint outputs |

- The PCS signals come in two kinds with matching names: `mag_signal` (`CONSTRAINT:MAG_SIGNALS`, v1 `SENS_NAMES`; magnetic sensors, mapped to constraints by `CONSTRAINT:REPLACEMENT` inside `rtgsfit()`) and `coil_signal` (`COIL:COIL_SIGNALS`, as in v1; mapped to PF coil currents by `COIL:MATRIX` before the call). Each list of names sits beside the matrix it labels. Earlier v2 drafts called `mag_signal` `meas`.
- Flux is total poloidal flux in **Wb** (COCOS 13), not Wb/rad.
- Fitted DOFs have names and units. Not all are currents; e.g. `FF_PRIME_MU0` is the FF′ amplitude divided by μ0.

### Capture file

- [`rtgsfit_capture_write()`](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/c/src/capture.h), part of `librtgsfit.so`, writes every call's inputs and outputs to a NetCDF-4 file after the pulse. PCS passes the settings/source/version strings, timing flag, `N_TIME`, and only the four `INPUT` and 23 `OUTPUT` arrays (plus timing arrays when enabled). The writer derives dimensions and embeds the full preshot, including its capture metadata, from the library; PCS does not need to supply either.
- The file includes the preshot, so `rtgsfit post-process` can compute diagnostics and store results without the solver, a compiler or the original database.
- Keep failed calls too. Log `j_phi` directly: by the time `rtgsfit()` returns, `psi_norm`/`mask` have moved on to the next iteration, so it can't be recomputed later.
- v1 captures and `py-files/write_data_to_mdsplus.py` are gone. Update the PCS logger and after-pulse import together.

## Python changes

- **Install:** `pip install "git+https://github.com/tokamak-energy/rtgsfit@v0.2.0"` (Python ≥ 3.11). An installed package compiles the C library under `~/.cache/rtgsfit/`, not in site-packages.
- **CLI:** `rtgsfit` builds preshots, replays pulses, post-processes captures and generates the data dictionary.
- **Settings:** JSON presets checked against a schema and overridable with `--set a/b=value`. The settings used are saved with every result.
- **Readers and writers:** analytic, FreeGSNKE, GSFit/ST40 and MDSplus inputs; local NPZ, C preshot and MDSplus outputs. MDSplus runs include RT-GSFit version, Git commit (blank outside a Git checkout), installed packages, host, user, Python version and UTC write time in `CODE_VERSION`. Database access uses `mdsthin`.
- **Data dictionary:** one definition generates the docs and the `RTGSFIT.csv` that [`standard_utility`](https://tokamak-devlin.tokamak.local/gitlab/physics/diagnostics_analysis/standard_utility) needs to write to MDSplus.
- **Offline diagnostics** (nothing added to the real-time loop): boundary outline and shape, area/volume, poloidal field, strike points, divertor legs, per-sensor residuals. Failed slices are flagged, not presented as equilibria.

### ST40 replays: two input modes

| Mode | Inputs | Preshot | Use |
|---|---|---|---|
| `st40_magrun16` (default) | Processed magnetics (`MAG` RUN16) and coil currents (`PSU2COIL`), the same inputs GSFit uses | Stored `PRESHOT09` | Compare with GSFit |
| `st40_tepcs` | Raw PCS digitiser counts (`TEPCS`), calibrated with the pulse's PCS gains | Stored `PRESHOT10` / `PRESHOT11` | Estimate what the PCS would have computed |

- `st40_tepcs` uses `PRESHOT10` by default. Before pulse 12551, add `--set preshot/rtgsfit_mdsplus/run_name=PRESHOT11`.
- Like the PCS, `st40_tepcs` reads each channel's last digitiser sample before every 50 µs cycle, counting samples rather than using the stored times (one digitiser's stored clock drifts by up to 34 µs). By default it replays every 1 ms from 6 ms, the whole milliseconds at which the PCS reads its inputs.
- Apart from the offset/drift subtraction, which the PCS added after the November 2025 campaign, its inputs at the live read times match that campaign's live RT-GSFit inputs exactly for 183 of the 213 pulses reproduced. In the other 30 the PCS read some channels one sample (10 µs) later (workbench example 02).
- Older pulses lack some PCS correction settings; `st40_tepcs` then warns and applies calibration gains only.
- The [rtgsfit_workbench](https://tokamak-devlin.tokamak.local/gitlab/physics/diagnostics_analysis/rtgsfit_workbench) examples pick the preshot by pulse automatically.

### PPAC

[`RtgsfitReplay`](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/python/rtgsfit/ppac.py) lets the automated post-pulse analysis (PPAC) replay new pulses:

- Runs `st40_magrun16` with the stored `PRESHOT09` (no GSFit needed) from 6 to 350 ms in 1 ms steps, compiling in its own directory so parallel jobs don't clash. 6 ms is when the PCS's first RT-GSFit step reads its inputs.
- Writes `RTGSFIT/RUN01_POST`, linked to `BEST` by default. A run with missing inputs is flagged and never linked to `BEST`.
- Registering it in PPAC is a separate change.

## Testing

| What | Result |
|---|---|
| [CI on `9384cf8`](https://github.com/tokamak-energy/rtgsfit/actions/runs/45378052039) (Rocky Linux 8, Python 3.13): C unit tests, Ruff, clang-format, offline pytest, replay from a wheel install | ✅ 174 passed, 77 skipped (network, figure and timing tests) |
| ST40 on the TE network, both modes (`--te-network --figures`) | ✅ 73 passed |
| Current working tree: `pytest --te-network` | ✅ 234 passed, 20 skipped |
| `PRESHOT09` / `PRESHOT10` / `PRESHOT11` read back from MDSplus; BEST remains `RUN19`; C-only build from MDSplus | ✅ |
| Example 01 PCS mock: PRESHOT10, C-only build, NetCDF capture/readback, local processing and plots | ✅ 17 code cells, 295 C calls (260 successful), 7 plots; MDSplus write skipped |
| Example 02: rebuild and compare against stored PRESHOT10; C build from preshot file | ✅ all 61 nodes identical; checksum `431C9A97` |

The offline tests cover the analytic solution, a v1 reference, FreeGSNKE reconstructions, settings, preshot migration, capture round trips, post-processing, library reloading and the PPAC class.

ST40 cases, run in both modes (each repeats ten iterations at a fixed time):

| Pulse | Preshot (`st40_tepcs`) | 30 ms | 100 ms |
|---|---|---|---|
| 11089 | `PRESHOT11` | Limited | Limited |
| 14211 | `PRESHOT10` | Limited | Limited |
| 14816 | `PRESHOT10` | Limited | Diverted |

In `st40_magrun16`, RT-GSFit and GSFit agree on topology, plasma current (5e-5 relative), magnetic axis (0.8 mm) and boundary flux (1.2 mWb). Each run writes comparison figures to a new `tests/figures/<UTC time>/`.

**Combined run not yet verified here:** the whole TE-network suite in one go (`pytest --te-network --figures --timing --require-freegsnke`).

## Not included

- The faster sine-transform Poisson solver.
- Negative plasma current.

## PCS checklist

This PR doesn't change any PCS code. The PCS update needs to:

- [ ] Create `v0.2.0` release.
- [ ] `config-ci.yml`: release `v0.1.0` → `v0.2.0`, preshot `runName` `RUN10` → `PRESHOT10`.
- [ ] `pss/initialise_rtgsfit.m`, `startup.m` and the preshot reader (`mds_get_rtgsfit.m`): new paths, node names and signal order, e.g. `PRESHOT:SENS_NAMES` → `PRESHOT.CONSTRAINT:MAG_SIGNALS`, `PRESHOT:N_SENS_PCS` → `PRESHOT.SIZES:N_MAG_SIGNAL`, `PRESHOT:N_MEAS` → `PRESHOT.SIZES:N_FIT_TARGET`, `PRESHOT:COIL_SIGNALS` → `PRESHOT.COIL:COIL_SIGNALS`. `PRESHOT.COIL:MATRIX` keeps v1's orientation, so no transpose is needed.
- [ ] Bus sizes (`ST40PCS_Data.m`, `bus_settings.m`, `bus_settings3.m`): `RTGSFIT_N_sens_PCS` (56) is now `N_MAG_SIGNAL` and `RTGSFIT_N_meas` (72) is now `N_FIT_TARGET`. Renaming the bus variables to match is optional but avoids confusing v1's `N_meas` with the old v2 `meas`.
- [ ] `set_ert_compilation.m` and the Simulink block: new source list, `-lnetcdf`, new arguments and sizes. Regenerate the model code rather than editing it.
- [ ] Check `PRESHOT10`'s sensor and coil selection before the campaign.
- [ ] After the pulse, call `rtgsfit_capture_write()` with `n_time = istep` (the number of calls buffered). For `settings_json`, pass `INFO_SETTINGS` (the compiled JSON text from `PRESHOT.INFO:SETTINGS`) unless PCS overrode the settings. Pass one descriptor per buffer: four solver inputs and 23 outputs, plus two timing descriptors if enabled. No preshot descriptors or MDSplus re-read. See [Calling the writer from PCS](https://github.com/tokamak-energy/rtgsfit/blob/rtgsfit_v2/documentation/manual.md#calling-the-writer-from-pcs) for the argument list, C example and buffer shapes.
- [ ] Switch the after-pulse import to `rtgsfit post-process`; install the matching `standard_utility`.
- [ ] Bound the RT-GSFit thread's loop with `istep < N_iter`. This fixes an existing PCS bug; see [below](#existing-pcs-bug-rt-gsfit-thread-can-write-past-its-buffers).
- [ ] Integration build, timing on the real-time target, and an end-to-end check: pulse → capture → MDSplus.

### Existing PCS bug: RT-GSFit thread can write past its buffers

This PR doesn't cause this, but the v0.2 PCS MR rewrites the same loop (to buffer the capture fields instead of `rtgsfit_bus`), so it is the natural place to fix it. Line numbers refer to [`st40pcs_double_threaded_main.c`](https://tokamak-devlin.tokamak.local/gitlab/st40/ops/pcs/-/blob/f46d2c01d70d52fa5a8c049ef64dbb9eabd7db39/model/ST40PCS/src/st40pcs_double_threaded_main.c) on PCS `master` at `f46d2c01`.

**How the two threads count iterations**

- `main()` sizes each thread's buffers from the stop time (lines 614–620): `float shot_duration = t_stop - t_start`, then `N_iter[FAST_THREAD_ID] = shot_duration / MDL_DT_CYCLE_S` and `N_iter[RTGSFIT_THREAD_ID] = shot_duration / MDL_DT_RTGSFIT_S`. Both are truncated to `int`, and `shot_duration` is single precision.
- `fast_cycle()` runs exactly `N_iter[FAST_THREAD_ID]` steps, because its loop checks `istep < N_iter` (line 236). Each step calls `AdvanceTaskCounters()` and then posts the RT-GSFit semaphore when the 1 ms task counter is 0 (line 309). The counter starts at 0 and is advanced before the check, so the posts happen on fast steps 19, 39, 59, …, giving `N_iter[FAST_THREAD_ID] / 20` posts in total.
- `rtgsfit_cycle()` allocates `N_iter[RTGSFIT_THREAD_ID]` rows for `timestamps`, `rtgsfit_bus_array`, `rtgsfit_time`, `t10`, `t20` and `t21`. However, its loop (line 490) is only `while (model_has_no_error && fast_is_running)`: it has **no `istep < N_iter` check**, so it relies on `fast_is_running` turning false at the right moment.

**What goes wrong**

The first statement in the loop body writes `timestamps[istep][RTGSF_T_START]` (line 492), before the thread waits in `sem_wait()` (line 495). After RT-GSFit has handled its last trigger, `istep == N_iter`. If the fast thread is still running when RT-GSFit gets back to the top of its loop, RT-GSFit writes one `struct timespec` (16 B) past the end of `timestamps`. It then blocks in `sem_wait()` until the fast thread finishes, sets `fast_is_running = false` (line 328) and makes its final post (line 359). Only then does RT-GSFit wake up and leave the loop.

Whether the fast thread is still running then depends on how many fast steps remain after the last post. That in turn depends on how `t_stop` rounds to `float`:

| `t_stop` (s) | As `float` | Fast steps | Posts | RT-GSFit rows | Fast steps after last post | Result |
|---|---|---|---|---|---|---|
| 3.40 (current PSS setting) | 3.4000000954 | 68000 | 3400 | 3400 | 0 | The last post is on the last fast step. The fast thread then sets `fast_is_running = false` within microseconds, long before RT-GSFit finishes its step, so no overrun in practice. This is safe only because of that timing. |
| 0.60 | 0.6000000238 | 12000 | 600 | 600 | 0 | Same as 3.40 |
| 0.70 | 0.6999999881 | 13999 | 699 | 699 | 19 (950 µs) | RT-GSFit gets back to the top of its loop with up to 950 µs of fast steps left and writes `timestamps[699]`: **out of bounds** |

- `pss_phase_D.m` passes `t_stop` with `sprintf('%.2f', t_stop)`. For the 500 such values from 0.01 to 5.00 s, 242 behave like 0.70: `float` rounds them slightly down, so the fast step count is 20 × posts + 19.
- The PSS tree has `t_stop = 3.4` for pulses 13000, 14000, 14816, 14922 and 14926, so the bug is latent: it isn't triggered with today's settings, but changing `t_stop` (e.g. for a short test run) can trigger it.
- The out-of-bounds write is undefined behaviour. A 16 B write past a heap block can corrupt the neighbouring allocation or glibc's chunk header. That can show up later as wrong data or as an abort in `free()` during cleanup, well away from the cause.
- `rtgsfit_bus_array[istep]` (line 515) is not overrun today, because the number of posts never exceeds `N_iter[RTGSFIT_THREAD_ID]` for these stop times. But this holds only because two independent `float` → `int` truncations happen to agree. Changing `MDL_DT_RTGSFIT_S`, the Simulink rate or the task-counter phase could produce one more post than there are rows. The whole per-cycle copy (52 kB for `rtgsfit_bus`, about 63 kB per call for the v0.2 capture fields) would then also be written past the end.

**Fix in the v0.2 PCS MR**

Bound the RT-GSFit loop in the same way as `fast_cycle()`:

```c
while (model_has_no_error && fast_is_running && (istep < N_iter))
```

- This stops RT-GSFit only once every row is full, i.e. after the last expected trigger, so no stored cycle is lost. An unexpected extra post just stays on the semaphore.
- It protects every array indexed by `istep`, including the new v0.2 capture buffers.
- With the bound, RT-GSFit can start its post-loop work (computing timing differences and writing the capture) up to 950 µs before the fast loop ends. This is at the very end of the PCS run, so it can't affect the pulse.
- Pass `istep`, not `N_iter`, as `N_TIME` to `rtgsfit_capture_write()`, as `rtgsfit_data_to_netcdf()` already does (line 537). The file then holds only the cycles that ran.
- Optional: compute `N_iter[RTGSFIT_THREAD_ID]` from the fast count (`N_iter[FAST_THREAD_ID] / 20`, with 20 = `MDL_DT_RTGSFIT_S / MDL_DT_CYCLE_S`), so the buffer length and the number of posts come from one calculation.

### Open interface discussion: where should signal mapping live?

`rtgsfit()` accepts magnetic signals and PF coil currents, but the v2 preshot also carries
`CONSTRAINT:REPLACEMENT` (applied inside the solver) and `COIL:MATRIX` (used by the Python input
reader and capture/post-processing code to map coil signals to PF coil currents). These matrices
describe how machine- and PCS-specific channels become RT-GSFit's magnetic-signal and coil-current
inputs. Should that mapping instead live entirely in the PCS or another input-adapter layer, leaving
RT-GSFit to consume only constraint values and PF coil currents?

This is a design question, not a v0.2 schema change: keep the current preshot contract for this
migration. `COIL:MATRIX` is stored in v1's orientation, so the PCS reads it as before. Revisit moving
either mapping only as a coordinated
follow-up, since it would affect the preshot, capture, input readers and post-processing contracts.
