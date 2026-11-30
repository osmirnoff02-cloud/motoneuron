# 0.8.0 — six-topic integration and conservative ring adenylates

This release packages the user-approved reduced numerical acceptance. It is a conditional research model, not a calibrated healthy human motor neuron. Shipping these functions does not close their remaining scientific criteria.

## Delivered functions and remaining work

| Plan ID | Delivered implementation | Numerical evidence and boundary | Next task and completion criterion |
| --- | --- | --- | --- |
| N03.2.1 | G7 transport donor-reaction 2.5, K4, 21 spatial contrasts and 6 ledgers; R3.2 stable gradient arithmetic | Corrected donor-weighted ATP/ADP/AMP reactions; four R3 120 s references and direct R3.2 + S1 short runs. Full spatial G7 is open; aggregate membrane/reaction owners remain. G4 K2/K4/K8 did not meet all tree-reduction criteria; K5b passed. | F08-01: local channels/organelles and geometry convergence; close only on the original spatial and refinement gates. |
| N06.2.3 | Redox v3, schema 3, conservative energy adapter and resource-carbon parent | Mobile-water adenylate balance preserved in the documented R3 load histories. Heavy fuel deficit has a finite confirmed domain. TDP synthesis and clearance equations are retained. | F08-02: ATP-demand limit, deficit/restoration and recovery; complete paired solver/restart and resource-balance criteria in the deferred rows. |
| N06.2.4 | Mitochondrial renewal with fixed reference coefficients and independent mitochondrial/NDPK switches | Four amount balances and AA exchange controls are archived; soma capacity ends near 0.727 in both loads, failing physiological thresholds despite numerical conservation. | F08-03: matched-duration rest, AA × mito × NDPK and recovery; explain capacity drift with matched controls before claiming stability. |
| N07.2.1 | Nuclear pore/Ran transport, optional 1 µM competitor, analyzers A1–A3; S1 positive somatic NDPK initialization | 12 somatic settings × 4 short modes; long NCT stationarity is not established. | F08-04: the deferred NCT contexts and 168/672 h preparation; require the original time-window, GTP and strict-pair criteria. |
| N11.1.1 | lysosome-host/1.1 chemical core v2: 7 physical variables and 14 ledgers | Optional joint integration and the accepted part of load-3; no claim that the full host tracer or mitochondrial-AA queue is connected. | F08-05: host tracer and mito-AA ownership; close with explicit host mass accounting and control comparisons. |
| N11.1.3 | endolysosome-host/1 and branch/module 3.0.0: 19 physical variables, 34 ledgers; aggregate_early, observer, off | Early aggregate coupling is tested. E5/K_late limitation remains; population count/volume does not yet drive pumps and pH. | F08-06: population-to-pump/pH and cargo competition; demonstrate a common ATP/ion budget and negative controls. |

The complete [28-row handoff](DEFERRED_0.8.0.md) preserves original names, failures and continuation information. Numerical acceptance is complete only for the selected release scope; human calibration remains open.

## Evidence belongs to its actual revision

**R3.2 + S1:** 48 direct short trajectories, including 12 real restarts, 4,727 state variables (including counters), and 162–163 compiled Numba nopython kernels. Maximum scaled normal/strict difference: 3.1484e-8. Restart/continuous maximum: 1.0114e-7, against 3e-5. Maximum relative mobile adenylate residual: 1.0494e-15; GTP residual: 4.428e-13 µM. A run's implementation identity is separate from its execution/trajectory hash. Fresh positive somatic NDPK states use S1; incompatible old positive-capacity checkpoints must not be silently relabeled.

**R3, transport v2.5:** four 120 s rest trajectories (BDF and Radau, normal and tight tolerances), 190 common times and all six comparisons. Maximum bidirectional scaled difference: 1.098e-6 at a 3e-5 tolerance. The two 72 h loads each have 5,029 stored times and 5,094 checked full-RHS evaluations. Repeated/continuous load adenylate residuals are 2.2001e-14 / 1.0365e-13. These are not 72 h validation of R3.2 + S1.

The [acceptance receipt](../results/six-topic/reduced_release_acceptance.json), [R3 baselines](../results/six-topic/reduced_release_baselines.json), [joint manifest](../results/six-topic/joint_manifest.json) and [joint comparisons](../results/six-topic/joint_short_results.json) identify the actual evidence. Source hashes refer to the original signed research files; [export provenance](../provenance/six_topic_evidence.json) separately identifies public copies. Research-only paths are provenance, not promises that full historical trajectories are bundled.

## What changed in ring adenylates

![ATP, ADP and AMP in four rings over 120 seconds of rest](../results/six-topic/rest120_rings.png)

R3 with donor-reaction transport v2.5, Burley/Ziller WT20_2 K4 conditional geometry, no stimulation, BDF rtol 1e-8 and atol 1e-10. Concentrations are µM; ring 1 is nearest the soma. Distal ADP remains positive: minimum 1.460229 µM at 37 s and 1.729611 µM at 120 s. The earlier v2.4 negative-ADP counterexample is retained in the [historical v2.4 failure record](../results/six-topic/v24_original_results.json); this fix distributes coupled conversions using available donors instead of declaring a negative pool acceptable. CSVs: [ATP](../results/six-topic/rest120_ATP.csv), [ADP](../results/six-topic/rest120_ADP.csv), [AMP](../results/six-topic/rest120_AMP.csv).

## Negative results and applicability boundary

Both 72 h loads reduce soma mitochondrial capacity to approximately **0.727 of its reference**. The project requires a minimum ≥0.95, endpoint ≥0.98, and an acceptable plateau; these physiological criteria fail. Amount conservation passes. A same-duration matched resting control is still needed before attributing the decline specifically to stimulation. The T300 rest example also has falling capacity despite accepted mass accounting; see [its first 24 h record](../results/six-topic/mito_capacity_T300_24h.json).

Under carbon supply ×0.25 and HK activity ×0.5, mobile adenylates become predominantly AMP. After 21 h 1 min following each arm's own 300 s preparation, ATP is 95.28% of the total in the full-supply model control, whereas AMP is 99.556% under deficit. Conservation of ATP+ADP+AMP does not imply retained phosphorylation energy or adequate ATP. Some implied distal ATP amounts fall below one molecule per compartment: a deterministic concentration then has a limited physical interpretation.

**BDF:** the signed tight prelude reaches absolute time 83,800 s (83,500 s after preparation); process-average ATP is 1.72814e-7 µM. A near-empty-pool RHS failure and subsequent positive-threshold work are preserved. **Radau:** independent positive-threshold continuation was admitted from the same 83,800 s state, but a completed 24 h deficit/recovery result is not part of this release acceptance. Neither method is described here as having completed that deferred endpoint. [Prelude](../results/six-topic/prelude.json) · [Original failure](../results/six-topic/original_failure.json) · [Molecular equivalents](../results/six-topic/molecular_counts_21h.json).

Other archived numerical failures, K2 limitations and E5 findings remain negative evidence. No measured healthy human motor-neuron trajectory for these exact protocols is included. The 95%/98% lines are project criteria, and full supply is a model control.

## Reproduce the release interface

Follow [the clean-install instructions](SIX_TOPIC_RUNNING.md). The public interface performs the full SciPy RHS with genuine Numba JIT; it does not substitute an electrical trace or replay a stored trajectory. Reference archives and export checks are provided separately. No biology was refitted during packaging.

The [NCT A1–A3 analysis readers](../tools/nct_analyzers/README.md) are shipped as a separate read-only library. Their original 18-check acceptance used historical research trajectories; four self-contained synthetic checks were rerun on the public export. Their GTP-budget support does not extend to the new mitochondrial/resource blocks; `not_supported` and incomplete-window `not_assessed` results are preserved.

## Additional numerical panels

The standalone G6 record includes the [720-attempt plan](../results/six-topic/g6_full_plan.json), [full result table](../results/six-topic/g6_full_g6.json), [passport](../results/six-topic/g6_full_passport.json) and [outcome classification](../results/six-topic/g6_full_outcomes.json): 696 trajectories, 24 physical-domain refusals and 420 control pairs. Na-density redistribution can exceed the available channel budget in the documented long/branched geometries; gain heuristics are not direct mechanistic proof. The [G5 panel](../results/six-topic/g5_full_g5.json) reports 140/140 with its iterative-solver precision caveat. [Lysosome approved criteria](../results/six-topic/criteria_approved.json), [review](../results/six-topic/c2r3_review.json) and [joint organelle panel](../results/six-topic/organelle_screen_final.json) retain their own scopes.


## Clean public-export checks

On Windows with Python 3.12 and the pinned dependencies, the public positive-NDPK smoke and restart trajectories matched their signed R3.2 + S1 references byte for byte. The initial full RHS matched exactly. Restart versus an independent 10 ms interval gave a maximum scaled difference of 1.02106e-7. The new public R3.2 + S1 120 s rest run agreed with the historical R3 reference within 2.59314e-7 across 190 common times and all 4,727 states (tolerance 3e-5). This is a new cross-revision numerical comparison, not a reassignment of the historical evidence.

Conservative 4,715 → 4,727 migration preserved all 101 downstream states and counters; corrupted connection metadata and time were rejected, and the migrated state continued in a fresh process. A historical checkpoint with a different configuration was also rejected rather than relabeled. See the [machine-readable clean validation receipt](../provenance/six_topic_validation.json).
