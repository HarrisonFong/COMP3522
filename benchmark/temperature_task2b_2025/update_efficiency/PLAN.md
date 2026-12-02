# Temperature revision frequency, final accuracy and benefit

2026-11-19 HKT. User-requested extension of the corrected Task 2b temperature
benchmark. No database writes, downloads, slide edits or rainfall changes.

## Fixed scope and question

Use only the committed parent `cases.csv` and `revision_pairs.csv`, with the
existing 2025 Headquarters HKT [00:00, next 00:00) targets, GFS nearest and
bilinear spatial methods and retrospective HKO/GFS vintage selection. For
each variable and target date require the complete chronological D7 to D1
path. There are six daily opportunities after the initial D7 prediction.
Revisions here mean numerical forecast changes, not bulletin publications,
GFS run frequency, measured computation costs or intra-day revisions.

Questions:
1. Which product combines fewer numerical revisions with lower D1 MAE?
2. How much absolute error is removed per opportunity and per changed value?
3. In a historical display-policy replay, what happens if small changes are
   withheld until the candidate differs sufficiently from the last display?

## Definitions fixed before the extension calculations

- Primary common-precision comparison: round all seven forecasts, for every
  product, to integer Celsius with half-away-from-zero rounding; do not round
  observations. Count changes and evaluate losses on this same rounded path.
  This is an analyst-created common display convention, not a claim about
  the products' original publication conventions.
- Native-precision sensitivity: evaluate original values and count every
  numerical change greater than 1e-10 C. Also report native adjacent changes
  >=1 C as descriptive substantial changes. Do not divide the full native
  gain by only the >=1 C count and call it per-update benefit.
- Joint primary outcomes: mean changes per target (0 to 6) and final D1 MAE
  (C), both smaller is better. Show sample Pareto dominance, not an arbitrary
  error/count ratio or a claimed unique optimum. MAE/count rewards a larger
  denominator; MAE*count can reward never updating.
- RevisionGain = |old-observed| - |new-observed|. All-opportunity mean includes
  unchanged values. Net path gain = D7 absolute error minus D1 absolute error.
  Gain per changed forecast = sum of all gains / number of changes, using the
  matching precision path; unchanged gains are zero. This ratio is undefined
  if there are no changes. Counts/ratios are recomputed inside resamples.
- Report both initial and final MAE, gain magnitude, improved/tied/worsened
  shares conditional on a change, and gain per total absolute revision.
  More recoverable initial error and different conditional subsets prevent
  interpreting a larger per-change gain as causal or universally superior.

## Predeclared display-policy replay

On original-precision paths, initially display D7. At each next daily
opportunity display the candidate only when its absolute difference from the
last displayed value is >=tau (and is a numerical change). Fixed tau grid:
0, 0.5, 1 and 2 C. Include never updating (hold D7). No observation is used in
the decision. A withheld D1 value remains withheld; no forced final refresh.
The comparison reference is tau=0 for the same product, date and variable.
Report changes saved and the paired change in final MAE. This is a
retrospective exploratory display policy, not a retrained forecasting model,
an optimized threshold, evidence of historical adoption, or compute savings.

## Uncertainty and verification

2,000 paired circular calendar-block bootstrap draws, seed 3522, blocks of
7 days primary and 14 days sensitivity. All products and all leads for a
target move together. Report paired differences rather than infer them from
overlap of marginal CIs. Intervals are marginal, without multiple-comparison
adjustment or selection/retraining uncertainty. No equivalence or acceptable
MAE-loss margin has been chosen. A CI crossing zero is not proof of no cost.

Check all source path keys, truth, HKT bounds, source revision arithmetic,
complete dates, telescoping identities, common rounding, tau=0 identity,
hold-D7 identity and withheld-value behavior. Independently recompute key
aggregates and sample bootstrap CIs with a separate implementation. Hash
sources before and after. Preserve parent results and rainfall publication.

Inherited limits: three-hour GFS temperature reconstruction is a proxy for
daily extrema; true historical public availability is unverified; selected
products have different forecast ages; one station and one year; retrospective
exploration after earlier results were seen. No agency-wide superiority claim.
