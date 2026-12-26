# What we want to test with a virtual motor neuron

[Motoneuron](../README.md) · [Published simulations](../experiments/README.md) · [Experimental data requests](../DATA_REQUESTS.md)

**If we correct an RNA processing error, how much function returns?** A motor neuron may recover its ability to fire a single impulse while its axon terminal still struggles to send a series of signals. We want to find out where recovery stalls and which measurements could tell us why.

We use simulations to study amyotrophic lateral sclerosis (ALS). The model still needs calibration against matched human motor-neuron data. It cannot establish whether a treatment works in people.

## What the published simulations tell us

The [0.11.0 release](RELEASE_0.11.0.md) includes these earlier simulations. The numbers describe specific model scenarios.

| Simulation | What happened in the model | What remains open |
| --- | --- | --- |
| [02 · KCNQ2 and firing](../experiments/tdp43-kcnq2-threshold/README.md) | Halving TDP-43 production for four weeks increased KCNQ2 exon 5 skipping from 1.0% to 6.9%. The current needed to trigger a spike fell by only 1–2% in the two Kv7 scenarios. | Would correcting the splicing error change spontaneous firing? |
| [03 · STMN2 recovery](../experiments/tdp43-stmn2-recovery/README.md) | When TDP-43 production returned to baseline after a week at half production, STMN2 returned to control levels within two weeks. | Would transport along the axon recover on the same schedule? |
| [04 · Nuclear leakage](../experiments/tdp43-nuclear-leak/README.md) | After four weeks with a tenfold increase in passive permeability to TDP-43, nuclear levels were about 8% below control while cytoplasmic levels reached 2.14 times control. | Could a brief disturbance cause lasting nuclear TDP-43 loss? |

## Three questions we want to test first

**These are proposed experiments.** Each requires a stable starting state and a protocol verified for the model version under test.

### 1. Can correcting KCNQ2 splicing restore the firing pattern?

[Joseph and colleagues](https://pubmed.ncbi.nlm.nih.gov/41174170/) measured electrical responses in human motor neurons derived from induced pluripotent stem cells. We want to compare the direction of change in both resting voltage and spontaneous firing with their results.

We will compare three conditions — normal TDP-43, reduced TDP-43, and reduced TDP-43 with partial correction of KCNQ2 exon 5 skipping. We will follow the response from correctly spliced RNA to Kv7 channels at the cell surface, the potassium current they carry (M-current), resting voltage and spontaneous spikes.

**What would change our view?** If the current recovers but voltage and firing remain abnormal, restoring the Kv7 current alone is insufficient under those conditions. If every group is silent, firing rate cannot distinguish the groups.

### 2. When does correcting UNC13A restore repeated release?

[Keuss and colleagues](https://pubmed.ncbi.nlm.nih.gov/43015463/) studied UNC13A splice correction and synaptic function. In our proposed model, UNC13A levels already influence how many vesicles are available for release. The more informative prediction is how long neurotransmitter release takes to recover once the protein returns.

We will compare immediate correction of UNC13A splicing with correction after 72 hours, alongside an untreated deficit and an unaffected control. We will track UNC13A protein in the cell body and axon terminal, then compare release on the first pulse with total release over five identical pulses delivered directly to the terminal. A separate test will start the impulse in the cell body.

**First simulation.** [UNC13A splice correction after a deficit](../experiments/unc13a-splice-correction/README.md) ran this comparison in MN01.3. Release returned above 90% of control between two and three days after correction. In this model release follows terminal protein by construction, so the result does not yet answer the question for human neurons.

**Where could recovery stall?** If protein returns to the cell body alone, we would check delivery to the terminal. If the first response recovers while total release stays low, we would examine vesicle recycling and energy supply. If direct stimulation works but stimulation from the cell body fails, we would check whether the impulse reaches the terminal. Muscle force requires a separate measurement.

### 3. Can a brief calcium load leave a lasting nuclear transport defect?

[Yamashita and colleagues](https://pubmed.ncbi.nlm.nih.gov/23250437/) linked calcium entry to calpain-mediated cleavage of TDP-43 in a mouse model. We hypothesize that damage to nuclear pores by calpain could prolong the loss of nuclear TDP-43 after the calcium load ends.

We will apply the same brief AMPA receptor stimulus with and without the proposed effect of calpain on nuclear pores. We will include unstimulated controls and check that calcium exposure matches between the two stimulated conditions. After 24 hours, we will compare intact TDP-43 in the nucleus and cytoplasm separately, then examine their ratio.

**Why measure both compartments?** Experiment 04 shows that the ratio can fall sharply even when the nucleus retains most of its TDP-43. If protecting the pores preserves nuclear TDP-43 at comparable calcium exposure, this pathway warrants further study. A difference within numerical uncertainty would weaken that explanation for this stimulus.

## Further questions

- Could loss of nuclear TDP-43 function destabilize **ATAD3A** messenger RNA before aggregates increase? The feedback loop described by [Wang and colleagues](https://pubmed.ncbi.nlm.nih.gov/43126131/) raises a second question. Could mitochondrial DNA release then drive further TDP-43 aggregation? This step requires additional mechanisms.
- Would restoring chloride export through **KCC2** also restore the ability of inhibitory input to suppress firing?
- Does restoring **STMN2** improve delivery to the terminal? Could impaired lysosomal transport linked to **TMEM106B** limit recovery?
- If stronger **GPX4** activity reduces iron-dependent lipid damage, does the terminal sustain repeated release for longer?
- Why might **motor neurons differ in vulnerability** to the same load? We want to compare measurements from vulnerable spinal motor pools with those from the oculomotor nucleus and Onuf’s nucleus.

## How to challenge these predictions

We will compare each intervention with a control from the same starting state, check drift and material balances, and repeat key comparisons with a smaller time step. We will distinguish prevention from recovery after a documented deficit and reserve independent measurements for testing predictions.

The most useful data would follow **RNA, protein and function over time** in the same cell system, including conditions where function did not recover. Please [open an issue](https://github.com/osmirnoff02-cloud/motoneuron/issues) with a public dataset link, figure or protocol and the relevant cell type and time points. Keep patient records and confidential data out of public issues.
