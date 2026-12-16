# ML, Firth and Jeffreys in binomial regression: simulation

## Files
- `run_windows.bat`: Windows launcher that runs a scheme and then its summaries
- `run_slurm.sh`: SLURM job-array template, one setting per task
- `sim_functions.R`: links, exact scores, l_J, LP separation check, estimators with multistart search and polishing, predicted first-order bias, profile confidence sets, one replicate
- `sim_run.R`: runs a scheme in parallel and saves every replicate to `results/<scheme>/raw_<setting>.rds`
- `sim_summarise.R`: writes CSV summaries to `results/<scheme>/`

## Usage
Run all commands below from `sim/`.
```
Rscript sim_run.R main quick          # smoke test, writes to results_quick/
Rscript sim_run.R main                # one scheme on all cores of this machine
Rscript sim_run.R all                 # all five schemes
Rscript sim_run.R bias_n R=500        # override replicates
Rscript sim_run.R main task=17        # one setting only (cluster job arrays)
Rscript sim_run.R all list            # number of settings per scheme
Rscript sim_summarise.R all
```
Requires `brglm2` and `detectseparation`. Finished settings are skipped, so an interrupted run resumes. Each results folder records a fingerprint of the code and options, and a run with different code or options stops rather than mixing old and new output, so start a changed run in a new or empty folder. Each setting has its own L'Ecuyer-CMRG stream, so the simulated data do not depend on the number of cores, the order of the settings or whether they run as separate jobs. The fitted estimates can still differ slightly between platforms or package versions, because floating-point differences can change which root a solver reaches. Each run writes `sessionInfo.txt` to its results folder.

## Follow-up: multiple roots and cauchit ML (stage 2)
After the main scheme has finished, run this from the `sim` folder, or open it in RStudio and source it (it finds its own folder):
```
Rscript stage2_multiplicity.R
```
It reads `results/main/`, replays each setting's random stream to regenerate the data sets in which more than one Firth root was found, and refits only those. It also re-maximizes the cauchit log-likelihood from 24 starting values for three groups of data sets (the 10 largest ML errors per setting, those with several Firth roots, and 20 random others). It needs the same R version as the original run. The replay is checked against the stored event rate, separation flag and Firth estimate of every regenerated data set, and the counts of failures are printed and written to `results/stage2/replay_check.csv`. These must be zero. Outputs in `results/stage2/` are `multiplicity_by_link.csv` (the table for the paper), `multiplicity_by_link_n_separation.csv`, `detected_multiplicity.csv`, `multiplicity_by_dataset.csv`, `cauchit_ml_summary.csv` and `cauchit_ml_check.csv`. A test run on the quick output is `Rscript stage2_multiplicity.R dir=results_quick all_reps`.

Then, for the cauchit summaries of Section 7:

```
Rscript stage3_cauchit.R
```

It reads the stored replicates in `results/main/` and `results/rare/` and refits nothing, so it takes a minute or two. Part A summarizes the upper tail of the estimation errors in every cauchit setting of the main study (`results/stage3/tail_errors.csv`, and the Firth to Jeffreys ratios in `tail_ratios.csv`). Part B gives the Wald diagnostics for the rare-event cauchit settings with an event rate of 2% (`results/stage3/rare_wald.csv`). A test run on the quick output, which has no cauchit settings, is `Rscript stage3_cauchit.R dir=results_quick link=cloglog`.

### On Windows
Windows cannot fork, so the run uses a socket cluster with one worker per core, minus one. Its results are identical to a forked run on Linux, checked on the same settings.
1. Install the packages once, in R: `install.packages(c("brglm2", "detectseparation"))`.
2. Double-click `run_windows.bat`, or from a Command Prompt in this folder:
   ```
   run_windows.bat main quick     # smoke test, under a minute
   run_windows.bat all            # full run, then the summaries
   ```
   The batch file finds the newest R under `C:\Program Files\R`. Edit its `RS` line if R is installed elsewhere.
3. Progress goes to `sim_log_<scheme>.txt`. Each finished setting adds a "done" line.

Keep the machine from sleeping during the run (Settings > System > Power). If the run stops, start it again: finished settings are skipped.

### On a cluster
`run_slurm.sh` runs one setting per array task. Submit it like this:
```
sbatch --array=1-240 --export=SCHEME=main run_slurm.sh
```
After all tasks finish, run `Rscript sim_summarise.R main`. For SGE or PBS, pass the array index the same way, as `task=$SGE_TASK_ID` or `task=$PBS_ARRAY_INDEX`.

### Run time
All schemes use n in {30, 40, 50, 60, 70, 80, 90, 100, 200, 300, 400, 500}. Edit `n_grid` in `sim_run.R` to change this.

Typical timings are 0.2 to 1 s per replicate, up to about 2 s for cauchit and heavy-tailed designs at large n. The estimated total is about 100 CPU hours. On 40 cores that is about 2.5 to 3 hours. The slowest single settings take under 1.5 hours, which sets the floor when each setting runs as its own job.

| Scheme | Settings | R |
|---|---|---|
| main | 240 | 1000 |
| sensitivity | 240 | 200 |
| rare | 120 | 1000 |
| bias_n | 60 | 2000 |
| heavy | 120 | 1000 |

## Schemes
| Scheme | Settings | R | Purpose |
|---|---|---|---|
| main | p 3/5, low/high separation, 5 links (240) | 1000 | Section S5 comparison, with profile sets and the reflection check |
| sensitivity | as main (240) | 200 | 20 starts and standardized design versus the default search (referee R1) |
| rare | logistic event rate 2%/5%, p 3, 5 links (120) | 1000 | Rare events and calibration in the large. At n = 30 and a 2% rate about half of the data sets have no events |
| bias_n | p 3, low separation, 5 links (60) | 2000 | n x empirical bias versus the first-order prediction, eq. (5) (referee R4) |
| heavy | Cauchy continuous covariates, p 3, both designs, 5 links (120) | 1000 | Outlying design points and multiple roots |

Non-logit intercepts match the logistic marginal event rate. They are saved in `settings.rds`. Covariates are regenerated in every replicate. Only rank-deficient designs are redrawn, and the redraws are counted. Constant-response data sets are kept.

## Estimators
- **ML**: `glm.fit`, polished. NA when the LP check finds separation.
- **Firth and Jeffreys**: `brglmFit` with `type = "AS_mean"` and `"MPL_Jeffreys"`.
- **Starts**: brglm2's default start (retried with half steps if it fails). This records what the software itself returns. There are also random starts on the scale of the design columns.
- **Random starts**: solved directly, alternating damped Newton and damped Fisher scoring (the quasi-Fisher update that brglm2 uses). The two have different basins of attraction. A path is abandoned only if it is running off, meaning its residual has not halved over 20 iterations while ||beta|| more than doubled.
- **Polishing**: every candidate is finished by Newton steps on the numerical Jacobian, with Fisher scoring as the fallback, both with step halving.
- **Acceptance**: a candidate is kept if max|U| (1 + ||beta||) < 1e-6. There is no bound on coefficient size. Jeffreys candidates also need a negative definite Hessian of l_J.
- **Selection**: the candidate with the largest l_J.
- **Default-start outcome**: recorded as `selected`, `other_root` or `failed`.

## Profile confidence sets (coefficient d2)
- **Definition**: {psi : 2 [obj(beta_hat) - obj_pr(psi)] <= chi2_1(0.95)}, with obj = l_J for Jeffreys and obj = l for ML. ML sets use non-separated data only.
- **Grid**: every component contains a local maximum of the profile, which is the d2 coordinate of a local maximum of obj. The grid therefore includes the d2 coordinates of every maximum the search found.
- **Walk**: the profile is walked outwards from beta_hat with warm-started nuisance maximization. Each grid point is also started from the other local maxima. The range doubles until the statistic exceeds the cutoff at both ends. Lemma S4 makes the set compact, so failure to close is reported as `open`.
- **Components**: sign changes are refined with uniroot. Each component is recorded, with their number and hull.
- **Higher maximum**: if the profile exceeds obj(beta_hat), the cutoff uses the higher value and the case is flagged (`higher_max`). This also checks the root search.
- **Validation**: Example 1 at t = 60 gives [-0.0292150, 0.1104736] U [0.6895636, 4.6621569], matching the set verified in exact arithmetic.

## Output files
| File | Content |
|---|---|
| coef_summary.csv | Per coefficient: bias with Monte Carlo SE, relative and median bias, SD, mean model SE and their ratio, RMSE with MC SE of the MSE, mean and median absolute error, probability of underestimation, largest estimate, Wald coverage with MC SE, misses on each side, median width, coverage bounds C/N and (C+N-S)/N |
| setting_summary.csv | Separation, constant responses, redraws, failures, multiplicity, brglm2 default-start outcomes, calibration in the large (overall and separated) |
| paired_firth_jeffreys.csv | Paired Firth minus Jeffreys differences in squared error, absolute error and estimate, with MC SEs |
| profile_summary.csv | N, S, C, coverage with MC SE and failure bounds, hull coverage, percentage multi-component, open, failed, higher maximum, median length |
| bias_prediction.csv | n x empirical bias with MC SE, n x mean predicted first-order bias, standardized difference |
| reflection_check.csv | cloglog fits versus reflected log-log fits (y' = m - y, mirrored starts). Equivariance gives zero difference |
| sensitivity_check.csv | Percentage of data sets where 20 starts change the selected root or raise l_J, and where the standardized design changes the estimate |

Coefficient and profile summaries are given for all, separated and non-separated data sets. ML is summarized on non-separated data sets only.

## Caveats
- Results by separation status are conditional on a data-dependent event.
- The search cannot guarantee the global choice among roots. The sensitivity scheme measures how often more starts change it.
- Wald SEs use the expected information at the estimate.
- Predicted bias is evaluated at the true parameter for each generated design and then averaged.

## Check before a full run

`Rscript test_distinct.R` (a few seconds) checks the rule that decides when two candidate roots are the same: two candidates are one root when every coordinate agrees to within a relative tolerance of 1e-5, and the one with the larger l_J is kept. An earlier version divided each coordinate by max(1, |b_j|) before rounding, which made every coefficient of absolute value above 1 look the same and could merge distinct roots. Results produced with that version should be discarded.

## Preserving existing results

The archive may contain completed runs and their original fingerprints. Move the existing
results directory to a backup name before a new run with the revised code. For a quick
test, preserve `results_quick/` separately. Formatting changes alter script hashes, so
existing fingerprints must not be edited or bypassed. Existing raw replicates can still
be read by the summarisation and follow-up scripts without rerunning estimation.
