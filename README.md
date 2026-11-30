STEVE: One-Dimensional Modeling of Regenerable CO2 Removal
MATLAB model of the Simulation Testbed for Exploration Vehicle ECLSS (STEVE) zeolite-13X sorbent bed, developed for ASEN 6116: Spacecraft Life Support Systems, Fall 2026, University of Colorado Boulder.
The code simulates an 80-minute adsorption period followed by 80 minutes of thermal-vacuum desorption. The principal comparison is a nominal 8 SLPM inlet flow versus an off-nominal 6 SLPM reduced-airflow case.
> **Research model, not a flight-qualified digital twin.** This is a one-dimensional, bed-only model with deliberately simplified thermal, valve, and vacuum-pump physics. Read [Model limitations](#model-limitations) before interpreting results.
Quick start
1. Requirements
MATLAB (the project was developed/run using MATLAB R2025b; other releases have not been verified).
MATLAB's built-in ODE, plotting, and table functions (`ode15s`, `odeset`, `readtable`, `writetable`, etc.). The joint-sampling routine does not require Statistics and Machine Learning Toolbox.
The final, consolidated `.m` files, extracted from their ZIPs and placed on the MATLAB path, plus the compact experimental CSVs listed below.
Sufficient memory and disk space for high-resolution runs; 90 cells are recommended for an initial check, 180 for the reported comparisons, and 360 for the finer grid study.
Important: Do not try to run the repository directly from ZIP archives. Extract the scripts. Several historical packages contain different versions of functions with identical names. Use the final versions of each function in one working model folder; do not put all historical/backup directories on the MATLAB search path.
2. Organize the repository
Recommended layout (rearrange an existing repository to match, or update the MATLAB working directory accordingly):
```text
steve-model/
├── README.md
├── model/                            # Final, consolidated MATLAB source files
│   ├── run_steve_integrated_full_cycle.m
│   ├── run_steve_reduced_airflow_study.m
│   ├── run_steve_calibrated_grid_convergence.m
│   ├── run_steve_repeated_cycles.m
│   ├── run_steve_parameter_sensitivity.m
│   ├── run_steve_joint_uncertainty.m
│   ├── run_steve_joint_confirmation.m
│   ├── steve_sensitivity_full_cycle.m
│   ├── steve_joint_case.m
│   ├── steve_fast_desorption_solve.m
│   ├── steve_late_breakthrough.m
│   ├── steve_parameters.m
│   ├── steve_*.m                    # Other model/RHS, physics, and helper files
│   ├── test_steve_*.m               # Available tests
│   ├── validate_steve_*.m           # Experimental comparisons
│   ├── steve_cycle3_measured_1min.csv
│   ├── STEVE_cycle3_full_reference_1min.csv
│   └── STEVE_20220122_cycles2to7_1min.csv
├── docs/                             # Report, slides, references (optional)
├── figures/                          # Selected figures (optional)
└── archive/                           # Superseded code/ZIPs; NOT added to MATLAB path
```
The directory above is a suggested structure, not an assertion about the exact organization of this GitHub repository. The code locates reference CSVs relative to its own `.m` files, so the three named CSVs should be beside the MATLAB drivers unless you intentionally change their paths.
Required compact input datasets:
File	Use
`steve_cycle3_measured_1min.csv`	January 20, 2022 cycle-3 operating conditions and adsorption calibration reference; required by the full-cycle driver.
`STEVE_cycle3_full_reference_1min.csv`	January 20 full-cycle measured temperature comparison; required by `validate_steve_full_cycle`.
`STEVE_20220122_cycles2to7_1min.csv`	January 22 hot-bed cycles 2–7; required by the held-out comparison and joint-study scoring.
The original large raw experimental files (`20220120.csv`, `20220122.csv`, etc.) are not necessary to run the MATLAB model with these compact reference exports. If you publish raw datasets, verify that you have permission to redistribute them. Files over GitHub's 100 MB file limit must not be committed to ordinary Git; use an approved repository/data-hosting solution or Git LFS as appropriate.
3. Open MATLAB in the model folder
In MATLAB, set the Current Folder to the directory containing the consolidated `.m` files and the three reference CSVs. For example:
```matlab
cd('C:\path\to\steve-model\model')   % Replace with your actual path

% Confirm MATLAB is using the intended function versions:
which -all run_steve_integrated_full_cycle
which -all steve_fast_desorption_solve
which -all steve_parameters

% Confirm the required CSVs are available:
assert(isfile('steve_cycle3_measured_1min.csv'))
assert(isfile('STEVE_cycle3_full_reference_1min.csv'))
assert(isfile('STEVE_20220122_cycles2to7_1min.csv'))
```
`which -all` should identify the single intended implementation of each function. If it finds old copies in other folders, remove those folders from the MATLAB path or change your Current Folder.
4. Verify the core functions
Run the solver's inexpensive unit/smoke tests before starting expensive simulations:
```matlab
test_steve_energy_rhs
test_steve_energy_budget_identity
test_steve_full_cycle_switch
test_steve_desorption_rhs

% If included in the consolidated repository:
test_steve_late_breakthrough
```
Tests should finish without MATLAB errors. Do not disable a failed test or relax conservation tolerances to make a run pass. The optional `test_steve_fast_desorption_90` compares against a previously saved 90-cell reference and may need that checkpoint before it can run.
5. Run nominal adsorption + desorption
For a quick functional check (coarse grid, not a reportable convergence result):
```matlab
quick = run_steve_integrated_full_cycle(30, 23, ...
    struct('qMax',5.952,'kLDF',0.020), 8);
```
For the project's calibrated, nominal 180-cell full cycle:
```matlab
nominal = run_steve_integrated_full_cycle(180, 23, ...
    struct('qMax',5.952,'kLDF',0.020), 8);
```
Arguments are, in order: number of axial cells, maximum effective prescribed regeneration power (W), an optional adsorption-parameter override structure, and adsorption inlet flow (SLPM). The current full-cycle runner also supports an optional fifth `fastDesorption` argument; the standard commands above do not require it.
The main full-cycle script saves a uniquely named `results_full_cycle_.../` folder beside the source. Expect PNG figures, a summary CSV, and an `integrated_full_cycle_results.mat` file.
6. Run the reduced-airflow fault scenario
```matlab
faultStudy = run_steve_reduced_airflow_study(180, 8, 6);
faultStudy.caseSummary
faultStudy.conservation
```
This runs two matched 160-minute cycles while changing only inlet flow during adsorption. Results are saved in a `results_reduced_airflow_8_vs_6SLPM_N180/` folder (including figures, CSVs, and `reduced_airflow_study.mat`).
Interpretation: A 6-SLPM case passes less air and CO2 through the bed. It may delay breakthrough and lower pressure drop but still remove less total CO2 over 80 minutes. This is a simulated fault, not a measured 6-SLPM fault validation.
Optional: Reproduce the additional analyses
These commands assume the corresponding final add-on files have been extracted into the same working model folder. Run them after the core driver is working. Some high-resolution analyses take substantially longer than the quick start.
Experimental comparison
```matlab
% January 20 cycle 3: model against the full-cycle reference data
jan20 = validate_steve_full_cycle(nominal);

% January 22 hot-bed cycles 2–7: unchanged-input cross-day comparison
% Uses the 23-W nominal result (no new parameter fitting)
test_steve_20220122_reference
jan22 = validate_steve_20220122(nominal);
```
The January 22 analysis reuses January 20-calibrated conditions. It is a cross-day check, not a perfectly condition-matched validation. Experimental downstream CO2 and pressure signals during desorption are not verified measurements of the modeled vacuum exhaust port and should not be presented as such.
Grid convergence: 90, 180, and 360 cells
```matlab
gridStudy = run_steve_calibrated_grid_convergence([90 180 360]);
gridStudy.caseSummary
gridStudy.changes
```
This computes full cycles at both 8 and 6 SLPM, reusing verified saved cases when available. Integrated quantities changed by roughly 0.5% from 180 to 360 cells, but late outlet CO2 at minute 80 changed by approximately 12–15%; do not claim that late breakthrough is grid-independent.
Repeated-cycle behavior
```matlab
cyclic8 = run_steve_repeated_cycles(180, 5, 8);
cyclic8.summary
cyclic8.changes

cyclic6 = run_steve_repeated_cycles(180, 5, 6);
```
The repeated-cycle analysis idealizes the vacuum-to-adsorption repressurization and carries spatial sorbent loading and thermal states between cycles. Cyclic repeatability under these assumptions is not experimental durability validation.
One-at-a-time parameter sensitivity
```matlab
% Run baseline equivalence test before using the sensitivity worker:
test_steve_sensitivity_baseline_90

sens90 = run_steve_parameter_sensitivity(90, 8, 0.10);
sens90.caseSummary
sens90.sensitivities

% Higher-resolution screen (optional):
sens180 = run_steve_parameter_sensitivity(180, 8, 0.10);
```
This varies `qMax`, `kLDF`, effective hydraulic diameter, and prescribed regeneration heating power individually by +/-10%.
Joint parameter study and 180-cell confirmation
```matlab
joint90 = run_steve_joint_uncertainty(90, 20, 8, 0.10, 20261129);
joint90.summary
joint90.descriptiveSpread

confirm180 = run_steve_joint_confirmation(joint90, 180, 8);
confirm180.fineSummary
confirm180.gridComparison
```
The seed (`20261129`), 20-sample count, +/-10% half-width, flow, and grid define this reproducible Latin-hypercube scenario ensemble. The input ranges are hypothetical; the descriptive P05/P95 of these cases are not experimentally justified uncertainty intervals or confidence bounds. Do not use them as class-method experimental error bars.
Model overview
The computational bed uses a one-dimensional axial discretization with a stiff MATLAB ODE solver (`ode15s`), coupling:
Mass/species conservation: gas-phase CO2 advection and uptake/release by the zeolite.
Adsorption: temperature- and CO2-partial-pressure-dependent Langmuir equilibrium plus linear-driving-force (LDF) uptake kinetics.
Momentum: packed-bed flow resistance using an Ergun-type relation with a calibrated effective hydraulic diameter.
Thermal response: gas/sorbent and wall sensible-energy equations, gas advection, conduction and prescribed wall heating.
Nominal bed length is about 0.508 m, with 0.1105 kg of zeolite 13X. The calibrated parameters used in the fault and sensitivity studies are:
Parameter	Calibrated/assumed value
Adsorption inlet flow	8.0 SLPM (6.0 SLPM fault case)
Inlet CO2 concentration	Approximately 0.2914 vol%
Langmuir capacity `qMax`	5.952 mol/kg
LDF rate `kLDF`	0.020 s^-1
Effective hydraulic diameter	1.184 mm (fitted resistance; not measured bead size)
Regeneration pressure boundary	20 Torr
Prescribed maximum wall heating	23 W (effective model input, not heater electrical draw)
Adsorption/desorption durations	80 / 80 min
The heating model's 23 W effective input must not be confused with the laboratory heater's approximately 120 W electrical setting.
Where results are written
Output folders are generated beside the `.m` driver files, not necessarily in the shell's current directory. Typical output artifacts are:
`results_full_cycle_.../`: full-cycle plots, `integrated_full_cycle_summary.csv`, `integrated_full_cycle_results.mat`.
`results_reduced_airflow_.../`: matched 8-versus-6 SLPM comparison, figures, CSV tables, `reduced_airflow_study.mat`.
`results_calibrated_grid_convergence_.../`: grid comparisons, figures, summary and change tables.
`results_repeated_cycles_.../`: cycle-by-cycle summaries and checkpoint MAT files.
`results_parameter_sensitivity_.../`: parameter sweeps, checkpoints, plots, summary tables.
`results_joint_uncertainty_.../` and `results_joint_confirmation_.../`: sampled cases and confirmation summaries.
`results_20220122_holdout_.../`: experimental cross-day comparison plots and error metrics.
For a clean Git repository, keep generated result folders, large `.mat` checkpoints, and temporary files out of version control unless they are deliberately published as reproducibility artifacts. For example, the following patterns are reasonable in `.gitignore`:
```gitignore
results_*/
**/results_*/
*.asv
*.autosave
.DS_Store
```
Do not ignore your required compact experimental CSV files.
Troubleshooting
Symptom	What to check
`Unrecognized function or variable`	Have all final `.m` dependencies been extracted? Is MATLAB pointed at the consolidated model folder? Check `which -all functionName`.
Missing reference CSV	The exact compact CSV filename must be next to the MATLAB source functions (or update file paths in the source).
Different results from those reported	Verify grid resolution, 8-versus-measured inlet SLPM, 23-W effective heating, the exact `.m` version, calibration overrides, and reused MAT checkpoints.
Large runtime at 360 cells	Use the final `steve_fast_desorption_solve.m` (accuracy-fixed version), and verify a 90-cell run before large simulations.
A restarted study reuses older outputs	Many drivers resume from MAT checkpoints. Move or delete the corresponding generated `results_*` folder only if you intend to recompute with changed code/parameters.
A conservation test fails	Stop and inspect the error. Do not relax solver/ledger tolerances to hide it.
The full-cycle implementation audits modeled CO2 and total-molar balances and a simplified Cp-based sensible-energy ledger. Passing these checks demonstrates internal numerical consistency, not a complete physical first-law validation.
Model limitations
One-dimensional, approximately uniform packed-bed flow; no resolved radial gradients, channeling, or full apparatus pressure network.
Simplified thermal behavior; external heat loss and adsorption/desorption enthalpy are omitted from the reported baseline.
Instantaneous pressure switch to the 20 Torr regeneration boundary; no resolved vacuum-pump, valve, or depressurization dynamics.
No explicit humidity competition or progressive water contamination of the zeolite.
23 W is a fitted/effective thermal prescription, not a prediction of real heater electrical energy.
Sorbent uptake, regeneration exhaust and residual loading are calculated states; they have not all been measured independently.
Some quantitative late-breakthrough results remain sensitive to spatial-grid resolution.
