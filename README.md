# Code for "Existence and multiplicity of roots of Firth's adjusted score equations in binomial regression"

Run every script from the repository root, or open it in RStudio and run it there (the scripts find the repository themselves). Results are printed under headings that name the
result in the paper (for example "Table S2 and Section S2.9: roots, brglm2 and logistf"); files are written to `output/`.

| Script | Reproduces | Run time | Needs |
|---|---|---|---|
| `R/firth_core.R` | shared functions (sourced by the others) | – | brglm2, nleqslv |
| `R/sec3_existence.R` | §3, Section S1.4, Table S1 (endometrial data) and the radius of Remark S2 | ~3 min | brglm2, nleqslv, detectseparation |
| `R/sec4_examples.R` | Example 1, t⋆ and Figure 1, Example 2, the comparison of root-selection rules (§4.3), Sections S2.4 and S2.9, Table S2, and the profile set for Example 1 at t = 60 (§8, Section S5.2) | ~1 min | brglm2, logistf (optional) |
| `R/sec4_search.R` | random designs (Section S2.10, Table S3) | hours (full); `FIRTH_QUICK=TRUE` for a test | nleqslv, parallel, detectseparation (exact separation check) |
| `R/sec5_pseudo.R` | §5.1, Sections S3.5–S3.6 and Table S4 | ~2 min | brglm2, nleqslv |
| `R/sec6_examples.R` | Example S1 and Sections S3.3, S3.4 (including the bounds on the cauchit log-likelihood) and S4.4 | <1 min | brglm2, nleqslv, detectseparation |
| `R/figures.R` | Figure 2, Figures S1–S6 | <1 min | ggplot2, dplyr, tidyr, patchwork; `results/` |
| `python/exact_proofs.py` | exact-arithmetic proofs of Section S2, and the large-t check of Section S2.9 | ~20 min; `--skip-slow` omits S2.3 | Python 3 with sympy, numpy and mpmath |
| `python/interval_classC.py` | interval-arithmetic proof for the class C design (Section S2.5) | ~1 min | mpmath |
| `sim/sim_run.R`, `sim/sim_functions.R`, `sim/sim_summarise.R` | simulation, §7 and Section S5 | ~100 CPU hours; see `sim/README.md` | brglm2, detectseparation |
| `sim/stage2_multiplicity.R` | consequences of multiple roots, selection rules and the cauchit ML check (planned additions to §4.3, §7 and Section S5) | under an hour on a few cores; needs `results/main/` | brglm2, detectseparation |
| `sim/stage3_cauchit.R` | upper tail of cauchit estimation errors and rare-event Wald diagnostics (§7 and Section S5) | a minute or two; needs `results/main/` and `results/rare/` | none beyond base R |
| `sim/test_distinct.R` | test of the rule that merges duplicate candidate roots in the simulation | seconds | none beyond base R |

`results/` holds the simulation summaries (`main/`, `rare/`, `bias_n/`, `sensitivity/`, each with
`coef_summary.csv` and `setting_summary.csv`) written by `sim/sim_summarise.R`, so that §7 and the
figures can be checked without rerunning the simulation.

Seeds: `R/sec4_search.R` uses seed 2026, with a separate seed for each data set so that the counts do
not depend on the number of worker processes; the simulation uses `base_seed = 20261124` with one
L'Ecuyer-CMRG stream per setting. Software versions are listed in Section S6 of the Supplementary Material.

The part headings printed by each script use the current numbering of the Supplementary Material.
Comments inside some scripts, carried over from the original separate scripts, may refer to an earlier numbering.
