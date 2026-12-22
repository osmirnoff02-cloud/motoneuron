# Study records and analysis definitions

[Study and interpretation](README.md) · [Input settings](data/protocol.json) · [Block ledger](data/blocks.csv) · [Reference values](data/reference.json)

## Protocol and provenance

The archived series was completed on 22 December 2026 with the MN01.1 S2 Q5 configuration, native Kv7 conductance 2 nS. Time zero is the accepted 12 h resting checkpoint of the same background. The interventions act after that checkpoint. The source and continuation build identifiers and the original rest seal are in the protocol. The series was authorized for preliminary exploration while a separate recovery test was pending.

The BDF relative and absolute tolerances were 1e−8 and 1e−10. Maximum step was 300 s except for blocks 8 and 20 (150 s). From block 148 the solver accumulated three local amino acid counters relative to block origin. From block 306 this representation covered ten local and somatic counters. Physical totals were restored at the boundary. The end-state criterion stayed at 1e−7. This numerical change left the model equations, inputs and tolerances intact. The accepted records have 578 checks per block and zero rejected steps. Those statements concern the archived calculation only.

| Blocks | New work | Count |
| --- | --- | ---: |
| 1–18 | Six delivery profiles to hours 48, 72 and 96 | 18 |
| 19–140 | Extend control to day 28, form three deficits, branch four times from the day 14 double deficit | 122 |
| 141–344 | Extend control to day 42 and five isolated delivery profiles from day 4 to day 42 | 204 |
| 345–360 | Extend production deficit alone from day 14 to day 30 | 16 |

The [ledger](data/blocks.csv) records parent, start and end hours relative to perturbation, two intervention multipliers, solver step limits in seconds, steps, rejected steps and seal digest. Parent 0 is the saved common checkpoint. Count each shared prefix once. The longest course is 42 days. The sum is 8,784 model hours.

[extract.py](extract.py) documents extraction from the original native archive using NumPy. For each block it checks sealed file hashes, ancestry, grid and continuity of the selected variables. It also checks the completion receipt against the reports. The function writes only to a new directory. The public analysis begins after extraction. The file digests identify the source records but cannot establish their correctness without the archive. No native trajectories, private runtime, or new model release are included.

## Compact inputs

- [inputs.json](data/inputs.json) contains the receipt digest, ordered block paths, six achieved exposure summaries under B, and per-arm summaries. The arm named transport changes the STMN2 delivery parameter. The four restore arms start with both deficits. The isolated suffix is the target residual axonal ratio. It is neither the loss fraction nor the delivery multiplier.
- Daily rows are endpoints, including day zero. Relative values divide each sample by the untreated sample at the same model time. Nuclear TDP uses the intact soluble pool times its nuclear fraction. The precursor and capacity columns refer to TARDBP and TDP-43. The productive nuclear RNA column refers to STMN2. Cryptic pool and control retain their native internal scale. Their difference is signed and has no concentration or biofluid interpretation.
- Each window stores trapezoidal means across the previous 24 h, extrema of the axonal ratio and its mean exposure, using a five-minute grid including both endpoints. Injuries store the minimum and maximum over 48 h, the mean in the first 24 h and the full 48 h mean. Each window is a separate virtual observation. B uses the native sample times over hours 48–96. No injury perturbs the integrated trajectory.
- The below90 and belowHalf lists store inclusive intervals of five-minute sample indices after the switch, starting at zero. They record violations of 90% of concurrent control and of halfway recovery from the switch deficit. Halfway tests require a positive initial deficit. Tiny initial deficits may be numerical.
- [protocol.json](data/protocol.json) reports selected numeric settings from the configuration. The pairs give relative TARDBP input then delivery. Times with the suffix s are in seconds, concentrations marked uM in µM and lengths marked aa in residues. Gains, powers, ratios and fractions are dimensionless. These are transferred or assumed settings in a computational motor neuron. A parameter appearing in a configuration does not prove it controls a particular trajectory. In particular, distinguish the nuclear module's 7,200 s STMN2 protein half-life setting from the older somatodendritic parameter. Matched human cell time courses are needed to test the settings.

## Experimental context

The source links are included in [reference.json](data/reference.json). Human Figure 7 fate percentages are in the order regrowth, stall and fragmentation. Positive length summaries include sample counts and numbers reaching each threshold. These are axon counts, not numbers of independent cultures. Rescue groups remain descriptive. Figure 1A pairs approximate full-length STMN2 mRNA and lysate protein percentages. Figure 1D pairs TDP-43 and STMN2 staining percentages. Missing observations are null. Figure 2D values are ratios to control from a separate chip assay. The model uses its own day 13–14 window. No matching culture age or equivalent treatment intensity was assumed.

## Reading the outputs

[results.json](report/results.json) is machine-readable. [daily.csv](report/daily.csv) provides a flat table of all daily readouts.

- Anchors retain the reported percentages as fractions. Normalized values adjust each differentiation for rounding before interpolation.
- Each grid or injury entry has 250 and 500 µm results. For each distance the nine rows use powers 0.5, 1, 2 for fate, each with powers 0.5, 1, 2 for length. Within a row the ratios are regrowth, positive length, conditional reach and their structural contact estimate (regrowth times reach). Counts give numbers passing three and four criteria, respectively. Margins 0.10, 0.05, 0.20 correspond to 90%, 95%, 80% of control. These are sensitivity choices. All scored outcomes must clear the cutoff together.
- A window outside [0, 1] is unscored, even for a tiny overshoot. This affects the first production window ending on day 2 and eight isolated two-day windows. There is no clipping. In 24 h assays the growth and length arrays are relative to control in ascending power order. Positive length uses the 24 h reference only.
- Sustained times use the first sample after the last failure, provided the remaining observations are complete. A missing starting assay or a later gap prevents a sustained claim. A last-sample failure gives no crossing. Missing times are null. The 24 h outcomes use the lowest ratio across the three shapes. Day 14 is the switch, counted once in the rank panel.
- Panels report within-day Spearman correlations using average ranks for ties and exact stored values before rounding. The four marker means are compared with two outcomes in each panel. The list of excluded arms and each marker's span help identify incomplete coverage and numerical ties. The axonal ratio is an input to both outcomes. Independent paired compartment measurements and injury outcomes would test the assumed link.
