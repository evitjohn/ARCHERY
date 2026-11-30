# ARCHERY simulation benchmark

Simulator and benchmark for ARCHERY. Needs R >= 4.2 with `archery` 0.1.0,
`dynamicTreeCut`. No cohort data required: everything is generated.

## Files

### Simulator and shared code

| File | What it does |
| --- | --- |
| `sim.R` | The generative model. `sim_cohort(n, G, sep, par, seed)` returns a cohort in the `dl.rds` format the analysis pipeline reads; `sim_summary()` gives the calibration statistics; `default_par()` holds the tuned parameters. |
| `conc.R` | Calibrates ordering noise against an observed cohort's pairwise order concordance. |
| `bench_fns.R` | Shared functions (partial orders, linear extensions, ARI, tree accuracy), sourced by every resolver and power script. |

### Pipeline benchmark

| File | What it does |
| --- | --- |
| `bench.R` | Benchmark driver. `Rscript bench.R <reps> <out.rds> <arms> <ns> <seps>`. Arms: `revolver`, `archery`, `archery_r`, `oracle`. |
| `figs.R` | Builds the three figures in `fig/`. |

### Tie-break resolver

| File | What it does |
| --- | --- |
| `res_test.R` | First resolver comparison. **Superseded — do not quote.** One linear-extension draw per replicate, so its arm differences are inside the draw noise. |
| `res_test2.R` | Variance-corrected resolver comparison: dBIC averaged over 5 tie-break draws per dataset, draw seeds shared across arms, paired sign tests. |
| `res3.R` | Six-arm resolver test: `none`, `current` (one-pass PL consensus), `bootstrap` (25 patient-resample-averaged alphas), `shrunk` (lambda 0.5 toward uniform), `percomp` (per-component alphas from a G=2 fit), `oracle`. REPS=15, NMC=5, seps 0/0.5/0.75/1 at n=54. 56 of 60 cohorts completed; sep=1 has 11 of 15 reps. |
| `score3.R`, `score3b.R` | Scoring for `res3.rds`: per-arm null thresholds, paired gains with t-test CIs and sign tests, share of the oracle gap, minimum detectable effect. |
| `consist.R` | Does the oracle gain come from *consistency* or *correctness*? Arms `none`, `fixed_rand` (an arbitrary fixed order), `reversed` (the true order inverted), `oracle`. 20 reps, NMC=5, seps 0/0.75. |
| `fig_resolver.R`, `fig_resolver.png` | Two-panel figure: paired dBIC gain by arm with 95% CIs and the detectable-effect floor; detection rate vs separation with Wilson intervals. |

| `calib.R` | Is the Stage 1 null calibrated? Simulates one-group cohorts, runs the pipeline's own observed statistic and two PL nulls on each, and tests the p-values for uniformity. |
| `calib1b.R` | Extends `calib.R`'s tree-data bias estimate from 16 cohorts to 40, null A only. |
| `calib2.R` | Adds the third null the pipeline offers and `calib.R` omitted: the within-patient permutation null, which assumes no PL. Same cohorts and seeds, so T_obs is reused. |
| `calib3.R` | Generates the observed cohort from ONE Plackett-Luce population, so the bootstrap's null model is exactly true. Separates model misspecification from plug-in bias. |
| `fig_calib.R`, `fig_calib.png` | Two-panel calibration figure: QQ plot of p-values for all four conditions, and each null's bias with 95% intervals. |

### Detection power

| File | What it does |
| --- | --- |
| `pow.R`, `pow2.R` | Power at n=54 for `none` and `oracle` only, NMC=8, 40 reps per separation, seps 0/0.5/0.75. `pow2.R` resumes `pow.R` by skipping `(sep, rep)` cells already in `pow.rds`. |
| `powscore.R`, `powscore2.R` | Scoring for `pow.rds`: 40-cohort null thresholds with bootstrap CIs, Wilson detection intervals, paired none-vs-oracle with McNemar, and the raw-BIC tabulation. |
| `restart.R` | EM-restart sensitivity. Re-runs the `none` arm at restarts 12/16, iters 120, inner 30 on the same seeds and draw seeds as `pow.R`, re-estimating the null threshold under the same settings so the comparison is internally calibrated. |

`.rds` and `.log` files from the runs behind the doc's figures and tables are
included.

## Reproducing

    Rscript bench.R 10 bench_a.rds revolver,archery,archery_r,oracle 54,100 0,2,4,6   # ~40 min
    Rscript bench.R 10 bench_b.rds revolver,archery,archery_r,oracle 200 0,2,4,6      # ~50 min
    Rscript bench.R 12 bench_floor.rds archery,archery_r,oracle 54,100 0,0.25,0.5,0.75,1,1.5
    Rscript res_test2.R                     # ~25 min
    Rscript res3.R    ; Rscript score3.R ; Rscript score3b.R    # ~3 h
    Rscript consist.R                       # ~1 h
    Rscript pow.R 40 8; Rscript pow2.R      # ~3 h, resumable
    Rscript powscore2.R
    Rscript restart.R                       # ~2 h, resumable
    Rscript figs.R ; Rscript fig_resolver.R

`res3.R`, `pow2.R` and `restart.R` save after every cohort and skip cells
already present in their `.rds`, so they survive being killed and restarted.

## Three results these runs established

**1. Estimated tie-break resolvers buy nothing.** Pooled over the 41 cohorts
with true two-group structure, paired gain in dBIC over uniform tie-breaking,
as a share of the oracle's gain in the same cohorts:

| variant | gain | 95% CI | share of the oracle gap |
| --- | --- | --- | --- |
| current (one-pass PL consensus) | +0.05 | -1.9 to +2.0 | 0% |
| bootstrap (25 resamples) | +0.45 | -1.4 to +2.3 | 3% |
| shrunk (lambda 0.5) | -0.31 | -2.0 to +1.4 | -2% |
| oracle | +17.1 | +13.1 to +21.2 | 100% |

Paired SE 0.97, so the minimum detectable effect at 80% power is 2.7 dBIC
points, or 16% of the gap. All three CIs exclude that: this is a real
negative, not an underpowered one. `percomp` was rejected as circular — it
gains +28.1 dBIC at sep=0 in 15 of 15 *null* cohorts with ARI 0.00, inflating
its own threshold to +16.6 and ending with less power than the oracle.

**2. The oracle's advantage is correctness, not consistency.** At sep=0.75,
n=54, 20 cohorts per arm:

| arm | dBIC gain | detection | change in Kendall tau of the fitted ordering |
| --- | --- | --- | --- |
| fixed random order | +4.2 (+1.7 to +6.7) | 14/20 | -0.065 (-0.092 to -0.038) |
| reversed true order | -1.8 (-4.9 to +1.4) | 5/20 | -0.173 (-0.202 to -0.143) |
| oracle | +22.8 (+17.9 to +27.8) | 20/20 | +0.119 (+0.099 to +0.139) |
| none (reference) | 0 | 5/20 | 0 |

A merely *consistent* rule gains nothing and detects exactly as often as
uniform, so consistency is not the mechanism. An arbitrary fixed order buys
about 18% of the oracle's gain — the same magnitude the three estimated
consensuses delivered, which is what they were in fact buying. But any fixed
rule biases the fitted backbone ordering toward itself (-0.065 to -0.173 tau).
Since the backbone ordering with calibrated uncertainty is ARCHERY's primary
output, uniform tie-breaking stays, with the statistic averaged over draws.
If a fixed rule is ever adopted, the null must be re-derived under that same
rule: the per-arm thresholds here differ by up to 8 dBIC points.

**3. BIC alone has no power at this cohort size.** 40 cohorts per cell,
threshold = 95th percentile of dBIC over 40 null cohorts, dBIC averaged over
8 draws:

| separation | uniform | oracle |
| --- | --- | --- |
| 0 (null) | 2/40 = 5% | 2/40 = 5% |
| 0.5 of a swapped pair | 7/40 = 17.5% (9-32%) | 31/40 = 78% |
| 0.75 of a swapped pair | 30/40 = 75% (60-86%) | 40/40 = 100% |

But dBIC = BIC(1) - BIC(2) is **negative in every uniform-arm cohort at every
separation** (best cohort at sep=0.75: -8.9). BIC as a model-selection
criterion therefore picks one component always. Every power figure above is
the power of a *calibrated test* — dBIC referred to a simulated null — not
the power of BIC. The method must be described as a bootstrap LRT with dBIC
as its statistic, and its validity rests on the null being correctly
specified. In simulation that null is exact by construction, so the 5%
type-I error is guaranteed rather than demonstrated; on real data the
bootstrap's calibration is still untested.

**4. The Stage 1 null is not calibrated, and the model is why.** Simulated
cohorts with ONE true group; p-values must be Uniform(0,1) under a correct null.

| condition | n | mean p | null mean minus observed statistic | KS vs Uniform |
| --- | --- | --- | --- | --- |
| tree data, parametric bootstrap (the pipeline's) | 40 | 0.226 | **-6.13** (-7.69, -4.56) | p < 0.00001 |
| tree data, PL-weighted linear extensions | 16 | 0.290 | -4.72 (-7.86, -1.59) | p = 0.008 |
| tree data, within-patient permutation | 16 | 0.271 | -5.45 (-8.74, -2.17) | p = 0.022 |
| one Plackett-Luce population, parametric bootstrap | 40 | 0.453 | **-1.10** (-3.77, +1.57) | p = 0.136 |

On tree-generated data every null sits about 6 dBIC points below the observed
statistic's own distribution under the truth, so p-values are too small. The
within-patient permutation null assumes no PL and is biased identically (-0.07
against the parametric null, CI -1.35 to +1.22): the two nulls are one null.
When the data genuinely come from one PL the same bootstrap is not rejected,
and tree against PL differs by -5.03 points (p = 0.002). **The resampling is
correct; the model is not.**

Each null destroys patient-level variation in ordering tendency, which
tree-structured cohorts carry even with one group, and a two-component mixture
absorbs it: at separation 0 the forced G = 2 fit improves the likelihood while
recovering no partition (ARI 0.000). So the bootstrap's null -- orderings are
exchangeable draws from a single Plackett-Luce population -- is strictly
stronger than the scientific null that there are no trajectory subgroups.
**Stage 1 as implemented is closer to a goodness-of-fit test for Plackett-Luce
than a test of subgroup existence.** A borderline real-data p-value corrects
upward by the same amount, but that correction is a property of the method
applied to one dataset's tree statistics, not of the method. The durable fix is a one-component null
carrying patient-level random effects.

## Warnings carried over from these runs

**Single draws are useless for fine comparisons.** A single linear-extension
draw per patient carries 7-11 dBIC points of noise, larger than any
difference between arms. `bench.R` and `res_test.R` draw once per replicate
and are reliable only for large effects (REVOLVER cluster inflation,
transfer-learning tree degradation, the detection floor to within about 0.25
of a swapped pair). Fine-grained comparisons need the `res_test2.R` design:
average over draws, share draw seeds across arms, compare paired within
replicate.

**Null thresholds need far more replicates than feel sufficient.** The
95th percentile of dBIC under the null was -31.3 from 15 null cohorts, -25.8
from 20, and -32.7 from 40. The 20-cohort estimate was 6.8 points too strict,
which moved five cohorts across the detection line and produced two
contradictory power figures (0.53 and 0.25) for the same arm and the same
averaging. Use at least 40 null cohorts for a simulation threshold and at
least several hundred replicates for a p-value quoted on real data.

**Report the Monte Carlo error of the statistic.** The within-cohort SD of
dBIC across tie-break draws is 8.1-9.9 points, so the MC standard error of
one cohort's statistic is about 8.2/sqrt(M). Sixteen draws give +/- 2.0
points, which is wider than the effect the resolver test can resolve. For a
single real cohort, where there is no averaging over replicates, use at least
64 draws (+/- 1.0) and report the MC SE alongside the statistic.

**A silent NA in the generator, found by a script that took a different path.**
`sim.R` clamped a negative block size to zero without restoring the invariant
that block sizes sum to the number of events, so in about 2.4% of draws the
cumulative index ran past the end of `ordered_ev` and placed events named NA
(0.11% of in-alphabet rows, roughly one patient per two cohorts). Every
tree-based run swallowed it, because `earliest()` builds its event list with
`split()`, which drops NA groups; `calib3.R` crashed on it only because it read
item sets straight from the event table. Fixed at `sim.R:108` by trimming from
the last non-empty block, with a `stopifnot` so it cannot regress. The fix
consumes no RNG, so unaffected cohorts are bit-identical, and the pooled bias
estimate agrees across the two halves (-5.39 for cohorts 1-16 under the old
code, -6.62 for 17-40 under the new, Welch p = 0.46). The lesson is to validate
`sim_cohort`'s output directly rather than rely on downstream tolerance.

**Watch for non-monotone power.** In a real-data power run with an alphabet of
22 events, swapping the top 8 ranks with the bottom 8
gives mean dBIC -27.7, *worse* than swapping the top 6 with the bottom 6
(-15.4). Power that falls as separation grows points to an identifiability
problem at near-complete rank reversal, not to noise.
