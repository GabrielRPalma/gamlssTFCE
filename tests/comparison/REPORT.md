# Smith vs Freedman-Lane vs label permutation in gamlssTFCE: 128-electrode comparison

Produced by `tests/comparison/compare_permutation_schemes.R` with gamlssTFCE 0.3.0
(2026-10-01). Everything below is reproducible from that script; raw outputs
are in `tests/comparison/output/` (`results.rds`, `*.csv`, `*.png`).

## Set-up

* **Scalp.** 128 electrodes on a 90 mm sphere (Fibonacci layout over the
  upper 85 %), 17 mm nearest-neighbour spacing, neighbours within 30 mm
  (3-8 per electrode, median 7). Area weights from
  `compute_electrode_areas()`.
* **Subjects.** 40 per dataset; `group` and `sex` Bernoulli(0.5), `age`
  N(60, 5). Every electrode carries a `sex` effect (0.3) and an `age`
  effect (0.2 unless stated).
* **Signal.** A contiguous 12-electrode cluster around the vertex.
* **Model.** `y ~ group + sex + age`, family fixed per scenario (so the three
  schemes see the same observed statistics), TFCE E = 0.5, H = 2.
* **Schemes.** `permutation_method = "smith"` (residualised tested columns
  shuffled, reduced fit cached; the default), `"freedman_lane"`
  (PIT-residual exchange, both models refitted) and `"labels"` (subject-level
  label shuffle; `"pair"` for interactions). Same data, same seed.
* **Two tiers.** Single datasets at 500 permutations (S1-S10) on 10 workers,
  and 20 replicate datasets at 100 permutations for FWER / power (S1-S5).

| Scenario | Design |
|---|---|
| S1 null | no group effect anywhere |
| S2 cluster | group effect 0.8 on the cluster |
| S3 confound null | age shifted +1 SD in group 1, age effect 0.6, no group effect |
| S4 confound signal | S3 plus group effect 0.8 on the cluster |
| S5 interaction null | group 0.8 and sex 0.8 main effects everywhere, no group x sex |
| S6 interaction signal | S5 plus group x sex = 1.0 on the cluster |
| S7 gamma cluster | GA family (log link), group effect 0.5 on the cluster |
| S8 strong cluster | group effect 1.5 on the cluster |
| S9 strong confound | S8 with the S3 age confound |
| S10 strong interaction | S5 plus group x sex = 2.0 on the cluster |

## 1. Speed (128 electrodes, 500 permutations, 10 workers)

| Scenario | Smith | Freedman-Lane | labels |
|---|---|---|---|
| S1 null (main effect) | 12.8 s | 22.8 s | 11.6 s |
| S2 cluster (main effect) | 11.1 s | 21.1 s | 10.5 s |
| S3 confound null | 10.7 s | 21.3 s | 10.8 s |
| S4 confound signal | 10.7 s | 21.4 s | 10.9 s |
| S5 interaction null | 11.1 s | 21.5 s | 20.1 s |
| S6 interaction signal | 10.7 s | 20.8 s | 19.7 s |
| S7 gamma cluster | 13.0 s | 25.7 s | 13.1 s |
| S8 strong cluster | 10.5 s | 20.2 s | 10.2 s |
| S9 strong confound | 10.3 s | 20.6 s | 10.7 s |
| S10 strong interaction | 10.7 s | 20.8 s | 19.8 s |

Smith costs one GAMLSS fit per electrode per permutation for every kind of
effect, so it matches label shuffling for main effects and is about half
the cost of both other schemes for interactions (where label shuffling must
refit the no-interaction model too). Freedman-Lane is about twice Smith
throughout. The replicate tier (100 permutations) shows the same ratios:
2.6 s / 4.7 s / 2.4 s for main effects and 2.7 s / 4.7 s / 4.2 s for the
interaction.

## 2. Single 128-electrode datasets, 500 permutations

The observed LRT and TFCE maps are identical under the three schemes in
every scenario (the Smith re-parametrisation reproduces the package LRT to
machine precision), so all differences below are differences in the null.

**Decisions (significant electrodes at 0.05):**

| Scenario | Smith sig (true / false) | FL sig (true / false) | labels sig (true / false) | n true |
|---|---|---|---|---|
| S1 null | 0 | 0 | 0 | 0 |
| S2 cluster | 1 (1 / 0) | 1 (1 / 0) | 1 (1 / 0) | 12 |
| S3 confound null | 0 | 0 | 0 | 0 |
| S4 confound signal | 1 (1 / 0) | 1 (1 / 0) | 1 (1 / 0) | 12 |
| S5 interaction null | 0 | 0 | 0 | 0 |
| S6 interaction signal | 0 | 0 | 0 | 12 |
| S7 gamma cluster | 1 (1 / 0) | 2 (1 / 1) | 1 (1 / 0) | 12 |
| S8 strong cluster | 11 (11 / 0) | 11 (11 / 0) | 11 (11 / 0) | 12 |
| S9 strong confound | 12 (12 / 0) | 12 (12 / 0) | 12 (12 / 0) | 12 |
| S10 strong interaction | 4 (4 / 0) | 4 (4 / 0) | 4 (4 / 0) | 12 |

The significant sets coincide across all three schemes in every scenario,
with the single exception of one extra electrode under Freedman-Lane in the
Gamma scenario (p = 0.045, adjacent to the cluster).

**P-value agreement and null width:**

| Scenario | Spearman Smith vs FL | Spearman Smith vs labels | max abs diff p, Smith vs FL / labels | null q95 Smith / FL / labels | min p Smith / FL / labels |
|---|---|---|---|---|---|
| S1 null | 0.94 | 0.87 | 0.07 / 0.03 | 1029 / 956 / 935 | 0.29 / 0.24 / 0.26 |
| S2 cluster | 0.98 | 0.95 | 0.06 / 0.03 | 1061 / 956 / 956 | 0.024 / 0.014 / 0.014 |
| S3 confound null | 0.81 | 0.77 | 0.04 / 0.05 | 1148 / 853 / 1004 | 0.17 / 0.12 / 0.12 |
| S4 confound signal | 0.92 | 0.90 | 0.05 / 0.05 | 1141 / 847 / 1030 | 0.006 / 0.014 / 0.010 |
| S5 interaction null | 0.82 | 0.82 | 0.01 / 0.13 | 1077 / 1083 / 972 | 0.90 / 0.91 / 0.77 |
| S6 interaction signal | 0.91 | 0.91 | 0.02 / 0.15 | 1077 / 1058 / 1007 | 0.57 / 0.59 / 0.44 |
| S7 gamma cluster | 1.00 | 0.87 | 0.07 / 0.03 | 926 / 747 / 859 | 0.024 / 0.020 / 0.018 |
| S8 strong cluster | 1.00 | 0.98 | 0.05 / 0.03 | 1067 / 956 / 1008 | 0.002 / 0.002 / 0.002 |
| S9 strong confound | 0.92 | 0.91 | 0.04 / 0.05 | 1193 / 850 / 1035 | 0.002 / 0.002 / 0.002 |
| S10 strong interaction | 0.94 | 0.94 | 0.04 / 0.17 | 1065 / 1040 / 1007 | 0.012 / 0.012 / 0.016 |

Cluster p-values in the strong scenarios: S8 median 0.002 (Smith) / 0.004
(FL) / 0.002 (labels); S9 0.002 / 0.004 / 0.002 with every cluster electrode
below 0.05 under all three; S10 0.30 / 0.34 / 0.24 with 4 cluster electrodes
below 0.05 under all three.

Figures: `pvalue_scatter.png` (Smith vs each of the others, and FL vs
labels, per scenario), `null_distributions.png`, `topoplots.png`.

## 3. Replicated datasets, 20 per scenario, 100 permutations

| Scenario | Method | FWER (any false positive) | cluster power (fraction of 12) | any true detected | mean secs |
|---|---|---|---|---|---|
| S1 null | Smith | 0.05 | - | - | 2.6 |
| S1 null | FL | 0.00 | - | - | 4.6 |
| S1 null | labels | 0.00 | - | - | 2.4 |
| S3 confound null | Smith | 0.00 | - | - | 2.7 |
| S3 confound null | FL | 0.00 | - | - | 4.8 |
| S3 confound null | labels | 0.00 | - | - | 2.5 |
| S5 interaction null | Smith | 0.10 | - | - | 2.7 |
| S5 interaction null | FL | 0.10 | - | - | 4.7 |
| S5 interaction null | labels | 0.10 | - | - | 4.2 |
| S2 cluster | Smith | 0.05 | 0.125 | 0.80 | 2.6 |
| S2 cluster | FL | 0.05 | 0.150 | 0.80 | 4.6 |
| S2 cluster | labels | 0.05 | 0.133 | 0.70 | 2.4 |
| S4 confound signal | Smith | 0.00 | 0.063 | 0.60 | 2.7 |
| S4 confound signal | FL | 0.00 | 0.058 | 0.60 | 4.8 |
| S4 confound signal | labels | 0.00 | 0.067 | 0.60 | 2.4 |

Paired across the same datasets, the minimum p-value of Smith correlates at
0.91-0.99 with both other schemes in every scenario. With 20 replicates the
standard error of an FWER estimate is about 0.05, so 0.00, 0.05 and 0.10
are all compatible with the nominal 0.05.

## What the comparison shows

1. **All three schemes reach the same decisions on these scalps.** The
   significant-electrode sets coincide in every scenario (one extra
   Freedman-Lane electrode in S7 apart); p-value maps are rank-correlated at
   0.77-1.00 and never differ by more than 0.17 at any electrode; the
   replicate-level minimum p-values are correlated at 0.91-0.99; and
   type-I error is controlled at the scalp-wide level by all three (at most
   1 of 20 null datasets for main effects, 2 of 20 for the interaction null
   under every scheme).

2. **Smith behaves like Freedman-Lane where the two are supposed to differ
   from label shuffling.**
   * *Interactions (S5, S6, S10).* Label shuffling (`"pair"`) breaks the main
     effects along with the interaction and so computes its permuted LRTs on
     data without main effects. Smith and Freedman-Lane both keep the main
     effects in the null model and give the same, wider null (95th
     percentile about 1070 vs 970-1010) and the same, larger p-values (S5
     minimum p 0.90 / 0.91 vs 0.77; S10 cluster median 0.30 / 0.34 vs 0.24).
     They agree with each other to within 0.04 at every electrode.
   * *Confounded covariate (S3, S4, S9).* Label shuffling destroys the
     group-age correlation in the permuted data. Smith residualises the
     group column on age before shuffling it, so the permuted regressor is
     orthogonal to age by construction; in these data that gives the widest
     null of the three (95th percentile 1140-1190 vs 850 for Freedman-Lane
     and 1000-1035 for labels) and slightly larger null p-values (S3
     minimum p 0.17 vs 0.12). Decisions were unchanged: the strong cluster
     is fully recovered by all three.
   * *Plain main effects (S1, S2, S8).* Nulls essentially coincide; Smith
     is marginally wider than the other two (95th percentile about 1050 vs
     950-1000).

3. **Smith is the cheap one.** One fit per electrode per permutation for
   main effects *and* interactions: the same cost as label shuffling for
   main effects, half the cost of label shuffling for interactions, and half
   the cost of Freedman-Lane throughout. Like Freedman-Lane, its null depends
   on `seed` only, not on `n_cores`.

## Caveats

* One generating model per scenario and 20 replicates: fine for spotting
  gross disagreement, too few to resolve FWER differences smaller than about
  0.05 or power differences smaller than about 0.1.
* The effect sizes with 40 subjects give low TFCE power at 128 electrodes
  (S2, S4, S6, S7 detect 1-2 of 12 cluster electrodes); the strong scenarios
  (S8-S10) show agreement when the signal is clear.
* Families were fixed rather than selected, to keep the observed maps
  identical across schemes; family selection adds the same cost to all.
* The Smith residualisation uses the reduced fit's working weights, which
  are constant for the `NO` and log-link `GA` families used here; the
  weighted/unweighted distinction only matters for families such as `NBI`.

## Recommendation

Keep `"smith"` as the default: it reproduces the other two schemes'
decisions, carries the covariate protection and the correct interaction null
of Freedman-Lane, runs at the speed of label shuffling (and twice as fast as
either alternative for interactions), and is independent of `n_cores`. Use
`"freedman_lane"` when a response-scale residual exchange is specifically
wanted (e.g. to report both), and `"labels"` when the design is incomplete
across electrodes, which both residual-based schemes reject.

## 6. Native fit engine (0.4.0)

The whole study was rerun with `fit_engine = "native"`
(`GAMLSSTFCE_CMP_ENGINE=native`, 10 workers, 12 replicates; outputs suffixed
`_native`). Everything above was produced by the default `"gamlss"` engine.

**Agreement.** In all 30 scenario x method cells of the single 128-electrode
runs the two engines gave the same number of significant electrodes, the
same true and false positives, the same minimum p-value and the same 95 %
quantile of the null. On the 180 replicate runs the two studies share (12
replicates x 5 scenarios x 3 methods) the minimum p-value was identical in
every run. TFCE is a step function of the LRT map, so deviance differences
at the level of gamlss's convergence tolerance only matter when they move a
statistic across a threshold of the height grid.

**Speed (single runs, 500 permutations, 10 workers, seconds).**

| Scenario | Smith gamlss / native | FL gamlss / native | labels gamlss / native |
|---|---|---|---|
| S1 null (main effect) | 12.8 / 1.00 | 22.8 / 0.74 | 11.6 / 1.46 |
| S2 cluster (main effect) | 11.1 / 0.27 | 21.1 / 0.71 | 10.5 / 1.53 |
| S5 interaction null | 11.1 / 0.27 | 21.5 / 0.72 | 20.1 / 2.71 |
| S7 gamma cluster | 13.0 / 0.44 | 25.7 / 1.26 | 13.1 / 1.72 |
| S8 strong cluster | 10.5 / 0.27 | 20.2 / 0.72 | 10.2 / 1.57 |

(S1 is the first run of the session and includes starting the workers.)
Smith gains most, about 40x, because with every electrode native its whole
permutation loop runs in compiled code; Freedman-Lane (about 28x) still
builds the pseudo-response in R, and labels (about 7x) still rebuilds the
design matrix in R for every fit. The replicate tier (100 permutations)
went from 2.6 / 4.7 / 2.4 s to 0.24 / 0.55 / 0.49 s.

The scenarios use the `NO` and `GA` families. `TF`, which the native engine
fits by reproducing gamlss's algorithm rather than by maximising an
unbounded likelihood, has its own study in `dev/compare_native_tf.R`.

