# ARCHERY — development

Working branch: the R package and the simulation benchmark used to validate it.

```
archery/      R package, v0.1.0
simulation/   generator, power, tie-break resolver, null calibration
```

```r
remotes::install_github("<you>/ARCHERY", ref = "development", subdir = "archery")
```

## No patient data, and none belongs here

This branch carries no cohort data, no applied analysis and no results from any
real dataset. Keep it that way: **a branch is not a privacy boundary.** If this
repository is ever made public, every branch and the whole commit history become
visible at once. Anything committed here is committed for good unless the
history is rewritten.

Applied analyses belong in a separate private repository, with cohort data
excluded there too.

## Simulation benchmark

No data needed — everything is generated. See `simulation/README.md` for the
file map, runtimes and full results. `res3.R`, `pow2.R`, `restart2.R` and
`calib*.R` save after every cohort and skip work already present in their
`.rds`, so they survive being interrupted.

```bash
cd simulation
Rscript bench.R 10 bench_a.rds revolver,archery,archery_r,oracle 54,100 0,2,4,6
Rscript calib.R && Rscript calib2.R && Rscript calib3.R
Rscript fig_calib.R
```

## Method findings these runs established

**1. Detection power at n = 54** is 0.175 (95% CI 0.09–0.32) at half a swapped
pair and 0.75 (0.60–0.86) at three-quarters, from 40 cohorts per cell against a
40-cohort null threshold. A cohort this size is uninformative about subgroups
below roughly three-quarters of a swapped pair. **A G = 1 result is not evidence
of homogeneity.**

**2. The Stage 1 null is not calibrated.** On simulated cohorts with one true
group, every null sits about 6 ΔBIC points below the observed statistic's own
distribution, so p-values come out too small:

| condition | n | mean p | bias | KS vs Uniform |
| --- | --- | --- | --- | --- |
| tree data, parametric bootstrap | 40 | 0.226 | **−6.13** (−7.69, −4.56) | p < 0.00001 |
| tree data, PL linear extensions | 16 | 0.290 | −4.72 (−7.86, −1.59) | p = 0.008 |
| tree data, within-patient permutation | 16 | 0.271 | −5.45 (−8.74, −2.17) | p = 0.022 |
| one Plackett–Luce population, same bootstrap | 40 | 0.453 | **−1.10** (−3.77, +1.57) | p = 0.136 |

The permutation null assumes no Plackett–Luce and is biased identically, so the
two nulls are one null. On data genuinely from one PL the same bootstrap is not
rejected; tree versus PL differs by −5.03 points (p = 0.002). **The resampling
is correct; the model is not.** Each null destroys patient-level variation in
ordering tendency, which tree-structured cohorts carry even with one group, and
a second component absorbs it — at separation 0 the forced G = 2 fit improves
the likelihood while recovering no partition (ARI 0.000).

So the bootstrap's null — orderings are exchangeable draws from one PL
population — is strictly stronger than the scientific null that there are no
trajectory subgroups, and a significant ΔBIC cannot separate them.
**Stage 1 as implemented is closer to a goodness-of-fit test for Plackett–Luce
than a test of subgroup existence.** The fix is a one-component null carrying
patient-level random effects; designed, not yet implemented or tested.

**3. Estimated tie-break resolvers buy nothing.** Three consensus estimators
capture 0%, 3% and −2% of the 17.1-point oracle gap, with CIs excluding the
2.7-point detectable floor. The oracle's advantage is order information, not
tie-break consistency, and any fixed rule biases the fitted backbone toward
itself. Uniform tie-breaking stays.

### Rules these impose

- At least **500 replicates** for any reported p-value or null threshold, and at
  least 40 null cohorts for a simulated detection rate. A 95th percentile of
  ΔBIC came out at −31.3, −25.8 and −32.7 from 15, 20 and 40 null cohorts.
- At least **64 Monte Carlo tie-break draws** for a single cohort, with the
  Monte Carlo standard error reported beside the statistic. Within-cohort SD
  across draws is 8.1–9.9 points, so 16 draws leave ±2.0 and 64 leave ±1.0.
- **Identical EM settings** for the observed fits and every null replicate. The
  G = 2 EM is under-converged — at 4 restarts against 16 its log-likelihood
  improves in 160 of 160 paired draws — but the bias cancels only if both sides
  match.
- Do not present the two nulls as independent corroboration.

## Known issues

- None of the rules above are enforced in code. Monte Carlo averaging is not
  mandatory, the Stage 1 → Stage 2 tie-resolution path is still present, and
  tiers have not been replaced by ancestry constraints.
- The `testthat` suite (6 files, 101 assertions) covers unit behaviour only.
  Nothing tests statistical validity; `simulation/calib*.R` are the closest
  thing and are not wired into `testthat`.
- `R/genome-trees.R` holds the hg38 arm table, a Newick parser and two tree
  walks, split out of a former cohort-specific loader. The loader itself has
  been removed, so there is no worked example of building package inputs from
  raw caller output.
- A generator bug was fixed at `simulation/sim.R:108`: a negative block size was
  clamped to zero without restoring the invariant that sizes sum to the number
  of events, so ~2.4% of draws placed events named `NA`. Every tree-based run
  swallowed it, because `earliest()` uses `split()`, which drops NA groups. No
  result changes; the pooled bias agrees across the halves run before and after
  the fix (−5.39 and −6.62, Welch p = 0.46).
