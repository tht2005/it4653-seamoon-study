# Reproducing the study: every number, and the command that gives it

This is the technical side of the repository. [README.md](README.md) introduces the project in
plain words; [results/FACTS.md](results/FACTS.md) holds every number with its interval and its
source file.

A reproducibility study of **SeaMoon** (Lombard, Grudinin and Laine), done as the IT4653 course
project. SeaMoon predicts how a protein moves from a protein-language-model embedding of its
sequence alone. We reproduced it, then asked four questions its own paper leaves open, each with
the control that makes the answer mean something.

Everything here is ours and MIT-licensed. No code, weights or data of anybody else's are
bundled: `env/setup.sh` clones the SeaMoon repository at the commit we used, and `data/fetch.sh`
downloads the public inputs from Zenodo. See `NOTICE` for attribution.

## The answers, in one table

A test protein **succeeds** when the best of the 3 predicted motions has a normalised error
below 0.6 — SeaMoon's own criterion, scored by SeaMoon's own `evaluate`. There are **1,121 test
proteins**, so one percentage point is 11.21 of them. Every arm is **three seeds (8, 9, 10)**,
every interval is a **95% percentile bootstrap over the proteins** (10,000 draws, paired, RNG
seed 0), and an effect counts as real when its interval excludes 0.

| # | Question | Answer | Effect | The command |
|---|---|---|---|---|
| 0 | Do the released weights give the published 452? | **No: 449.** Within 3 proteins, but 7 cross the line | — | `src/eval_released.py` |
| 1 | Does removing the test proteins' relatives from training cost more than removing as many rows at random? | **Yes, by both rules** — and the two rules cannot be told apart | sequence **−59.3 proteins** [−7.14, −3.45] pp · structure **−48.3** [−6.18, −2.47] pp | `src/score_exp1.py` |
| 2 | What does the network reach when its input carries no information? | **A floor of 151.3 proteins** — half of what physics reaches. The paper's "over 100" is reproduced | the embedding is worth **−290.7 proteins** [−28.84, −22.96] pp | `src/score_exp2.py` |
| 3 | Do the loss's three freedoms matter, with the relatives in training and without them? | **All three do, on both lists** | full list: permutation **−58.7**, sign flip **−29.3**, reflection **−30.3** proteins · without the relatives: **−63.0**, **−67.3**, **−21.7** | `src/score_exp3.py` |
| 4 | Does restricting the output to a protein's 20 softest elastic modes beat normal mode analysis? | **Yes on all five of its verdicts** | beats the best single soft mode by **+34.0**; the restriction is worth **+269.7**; the gate **+126.3**; the embedding inside the restriction **+36.7**; it loses **63.7** fewer proteins to pruning than SeaMoon | `src/score_exp4.py` |

**What the four add up to.** SeaMoon's lead over physics lives almost entirely in test proteins
that have a close relative in training: at TM ≥ 0.9 the full-list model scores 85.0 against
normal mode analysis's 56, while below TM 0.5 every arm scores 42 to 44 against 41. A network of
the same shape fed pure noise still reaches 151 proteins from length and coverage alone. And a
model that may only mix 20 physical modes gives up 119 proteins against SeaMoon but loses far
less when the relatives are removed — 26 proteins against 90.

**One comparison the paper does not make.** SeaMoon's score fits a rotation to the true motion;
the paper's physics baseline is scored without one. With the same fitted rotation the best of the
3 softest modes succeeds on **510** proteins against SeaMoon's 449 (`results/FACTS.md`, section 2),
and physics is ahead in every similarity group but the closest (`figures_r/tex/fig2_tm_groups_b.png`).

**`results/FACTS.md` is the single source for every number**: each one with its interval, its
seeds and the result file it is read from. Where this README and that file ever disagree, that
file wins; where it and a result file disagree, the result file wins.

## What is here

```
README.md              the project in plain words, with pictures
REPRODUCE.md           this file
LICENSE  NOTICE        ours MIT; SeaMoon MIT; the data CC BY 4.0, with attribution
check_scrub.sh         the scan that keeps server paths, host names and keys out of this tree
env/     setup.sh, requirements.txt
data/    fetch.sh      Zenodo 13833309: the split lists, the embeddings, the released weights
lists/                 the four published splits and the four pruning lists we built (text)
src/                   every model, driver, scorer and check, plus src/tests/
launchers/             the shell scripts that ran them: an H100 node, then an MI250 node
results/               every per-protein CSV we publish, the scorer outputs, FACTS.md, and
                       figure_values/: every value that a figure draws
figures_r/             the figures at paper size: R scripts, pictures, captions (figures.md lists them)
figures_slides/        the same results drawn for a 16:9 slide, and the two animations in landscape
```

`src/` in detail:

| File | What it is |
|---|---|
| `enm.py` | the elastic network: springs between Cα atoms closer than a cutoff, its modes and the stiffness of a motion |
| `elastic_loss.py` | SeaMoon's loss plus an elastic-energy penalty (a subclass; the upstream file is untouched) |
| `modes_model.py` | experiment 4's model: the same trunk, but the output is a mix of the 20 softest modes, with an optional gate |
| `train_modes.py` | trains and evaluates that model |
| `run_train_ext.py` | the driver for every SeaMoon training here: a GPU memory cap, the penalty, the random input |
| `eval_run.py` | evaluates a finished SeaMoon run on the 1,121 test proteins the way the released weights were evaluated |
| `exp2_random_emb.py` | experiment 2's random input, and the rule behind it, in the docstring |
| `exp2_precompute_rand.py` | writes those random matrices to disk once per seed |
| `modes_precompute.py` | the 20 softest modes of all 17,177 samples |
| `nma_ceiling.py` | the physics ceiling: the best mix of the k softest modes, fitted to the true motion |
| `build_lists.py` | the pruned training lists and their size-matched random controls |
| `score_exp1.py` … `score_exp4.py` | the four scorers; each prints its own rule, the per-seed counts, the intervals and the verdicts |
| `figure_values.py`, `figure_values_slides.py` | write every value that a figure draws to `results/figure_values/`, read out of the scorer outputs and checked against their tables, so a picture cannot drift from the numbers |
| `export_motion_data.py` | runs the trained experiment 4 model on the 10 proteins SeaMoon bundles and writes the coordinates and the predicted move that the drawing and the animations show |
| `tests/` | the tests that gate all of it |

## Getting it running

```bash
export ROOT=<a folder with 60 GB free>     # never this repository: runs and inputs live there
bash env/setup.sh cuda                     # or: rocm, or: cpu for the tests only
bash data/fetch.sh all                     # lists + weights + 33.8 GB of embeddings
cd "$ROOT" && venv/bin/python -I scripts/tests/test_enm.py scripts code/seamoon/data_test/training_data 10
```

`setup.sh` clones SeaMoon at **57ff0b5**, builds a virtual environment with the pinned versions
(`env/requirements.txt`), and copies `src/` and `launchers/` into `$ROOT/scripts`. Everything
afterwards runs from `$ROOT`.

**On an AMD card this matters:** every launcher gives each run its own MIOpen database on local
disk. On a shared network filesystem MIOpen cannot take its lock and every run dies in its first
minute with `Db lock has failed to lock`.

## Reproducing each number

The cheap ones first. Times are for the machines named in `results/FACTS.md`.

### Nothing but a CPU and the result files (seconds)

```bash
python3 -I src/score_exp1.py results <seamoon>/utils                      # experiment 1
python3 -I src/score_exp2.py results <seamoon>/utils                      # experiment 2
python3 -I src/score_exp3.py results <seamoon>/utils                      # experiment 3
python3 -I src/score_exp4.py results <seamoon>/utils results/nma_ceiling_test_rc10.csv
# every value that a figure draws, from the scorer outputs and the per-protein files
python3 -I src/figure_values.py        results <seamoon>/utils results/nma_ceiling_test_rc10.csv results/figure_values
python3 -I src/figure_values_slides.py results <seamoon>/utils results/nma_ceiling_test_rc10.csv results/figure_values
```

**The figures** are drawn in R (ggplot2) from `results/figure_values/` alone; the R scripts compute
nothing. They are in `figures_r/tex/` and `figures_slides/tex/` beside their pictures, and each is
run from its `tex/` folder with `Rscript <name>.R`. They source the author's own ggplot2 style file
(`figstyle.R`), which is not part of this repository, so they are here to show how each picture is
built from the value files, not to run as they stand.

The drawing and the animations need a trained checkpoint of the experiment 4 model (any of the
gated runs) and nothing downloaded: `src/export_motion_data.py <weights .pt> $ROOT/code/seamoon
$ROOT/code/seamoon/data_test/training_data results/figure_values` runs it on the CPU over the 10
proteins SeaMoon bundles and writes the coordinates, the true motion, the model's move and the
physics move that `figures_r/tex/fig5_space.R` and the two `anim_motion` scripts draw.

`<seamoon>` is `$ROOT/code/seamoon`, cloned by `setup.sh`; the scorers read two of its published
files, the authors' per-protein normal-mode results and the test-to-train similarity table. Each
scorer prints the rule it applies before it prints a number, and prints `PROVISIONAL` instead of
a verdict until all three seeds of both arms are present. They are pure Python — no numpy.

The outputs in `results/score_exp*_2026-12-27.txt` are exactly what these commands print.

### The tests (two minutes on a CPU, one of them wants a GPU)

```bash
cd "$ROOT"
D=code/seamoon/data_test/training_data          # the 10 proteins SeaMoon bundles
venv/bin/python -I scripts/tests/test_enm.py          scripts "$D" 10
venv/bin/python -I scripts/tests/test_modes_model.py  code/seamoon "$D" results/nma_ceiling_test_rc10.csv 10
venv/bin/python -I scripts/tests/test_elastic_loss.py code/seamoon "$D" 4 10     # needs a GPU
venv/bin/python -I scripts/tests/test_exp2_random_emb.py code/seamoon data/precomputed_emb \
    lists/test_list.txt data/emb_channel_stats.pt data/modes_rc10
# the scorer tests run from THIS repository (they read results/), and need the clone's utils
export UTILS="$ROOT/code/seamoon/utils"
python3 -I src/tests/test_score_exp2.py && python3 -I src/tests/test_score_exp3.py \
  && python3 -I src/tests/test_score_exp4.py
```

### The ceiling and the cutoff (CPU, minutes)

The number that sets experiment 4's ambition: **958 of 1,121 test proteins (85%)** can be
reached by a mix of their own 20 softest modes with springs to 10 Å, against 0 for 20 random
directions and 303 for published normal mode analysis.

```bash
cd "$ROOT" && bash scripts/nma_ceiling.sh          # test proteins, several cutoffs
bash scripts/nma_ceiling_val.sh                     # the validation sweep that PICKED 10 A
venv/bin/python -I scripts/cutoff_sweep_summary.py  # applies the selection rule
# the tables, including the 958: <ceiling csv> <the clone's utils> <our 449 comparison>
venv/bin/python -I scripts/nma_ceiling_summary.py results/nma_ceiling_test_rc10.csv \
    code/seamoon/utils "$REPO/results/compare_5ref.csv"
```

The cutoff rule was written into the launcher before the sweep ran and no test protein was read
while choosing: pick the cutoff with the highest 20-mode ceiling on the 1,099 validation
proteins; among cutoffs within 11 proteins of it, prefer the fewest zero-energy-mode proteins.
10 Å won by 19 proteins (`results/cutoff_sweep.out.txt`).

### The training lists (CPU, seconds)

```bash
python3 -I src/build_lists.py <inputs> lists results/exp1_lists.json
```

Sequence rule: drop every protein with a detectable sequence match to a test protein — 1,687
proteins, 5,076 of 14,957 rows. Structure rule, size-matched to it: drop every protein whose
reference structure reaches TM ≥ 0.80 to a test protein — 1,556 proteins, 5,101 rows. Each
control drops the same number of proteins at each reference count, at random, seed 0. The four
lists are in `lists/` and need no rebuilding.

### Training (a GPU, hours)

One SeaMoon run is 500 epochs: about 2.3 GPU-hours on a quiet H100, about 4 on one MI250 GCD,
and under 1 GB of GPU memory. A mode-model run is roughly half that. **A run is never bit-wise
reproducible** — dropout is 0.8 and its masks come from the GPU's own generator — so a rerun
lands within a protein or two, not exactly.

```bash
cd "$ROOT"
# one SeaMoon run: name, seed, elastic-penalty weight, training list, optional loss ablation
GPU=0 bash scripts/train_run.sh base_full_s8   8 0 lists/train_list_5ref.txt none
GPU=0 bash scripts/train_run.sh noperm_seqp_s8 8 0 lists/train_5ref_seqpruned.txt noperm
GPU=0 bash scripts/eval_run.sh  base_full_s8

# the whole second tier on an 8-GCD MI250 node, under a supervisor that restarts a wiped pool
bash scripts/mi250/supervise_tier2_mi250.sh
```

`launchers/mi250/` holds the pools that produced most of these results: `queue_mi250.sh` (the
nine experiment 1 controls), `queue_abl_mi250.sh` (the loss ablations), `queue_exp2_mi250.sh`
(the random-input runs, which need `precompute_rand_all.sh` first) and `queue_tier2_mi250.sh`
(the 15 second-tier runs). Each claims a run with an atomic `mkdir`, trains it, evaluates it,
skips what is finished, and can be restarted. `launchers/h100/` holds the earlier queues that
ran on a single NVIDIA card, kept because the first-tier numbers came from them.

### The random-input control (a GPU, hours; a CPU for the build)

```bash
cd "$ROOT"
venv/bin/python -I scripts/mi250/exp2_emb_stats.py "$ROOT"            # per-channel mean and sd
bash scripts/mi250/precompute_rand_all.sh                             # 10 GB a seed, ~3 minutes
bash scripts/mi250/supervise_exp2_mi250.sh                            # the three runs
```

The rule, fixed before any of it ran and carried in `src/exp2_random_emb.py`'s docstring: only
the embedding is replaced, never the labels; the matrix matches the real per-channel mean and
standard deviation (**not** N(0, 1), which is about four times too large and would confound "no
information" with "badly scaled"); it is fixed per protein from a seed derived from the protein's
name and the run's seed; shape and dtype are preserved. Because the key lives in the run's own
`cfg.json`, which the evaluator reads, a model trained on random matrices is never scored on
real embeddings.

## Two machines, checked against each other

The first results ran on one NVIDIA H100; most of the rest ran on the eight GCDs of an AMD MI250
node. Before any MI250 number was used, the same weights were evaluated on both and compared
protein by protein, against thresholds written down first: the success count within 1 of 1,121,
max per-protein |Δ| ≤ 1e-3, mean |Δ| ≤ 1e-5, training losses within 2% over 5 epochs.

- SeaMoon's own path: **347 successes on both**, no protein's success flips
  (`results/parity_mi250/parity_report.txt`).
- The mode model: **324 on both**, no flips
  (`results/parity_mi250/modes_parity_report.txt`).
- Against the stored H100 numbers the mean |Δ| is about 2e-5, just over the line. The cause was
  found rather than the threshold moved: the H100 runs cuDNN's **TF32** path for the
  convolutions. Rerun with `NVIDIA_TF32_OVERRIDE=0`, the two machines agree to **1e-7**. So the
  MI250 in plain fp32 is the exact one. Both reruns are in `results/parity_mi250/`.

```bash
python3 -I results/parity_mi250/compare_parity.py       <h100.csv> <mi250.csv>
python3 -I results/parity_mi250/compare_parity_modes.py eval  <h100.csv> <mi250.csv>
python3 -I results/parity_mi250/compare_parity_modes.py train <h100.jsonl> <mi250.jsonl> 5
```

## What we would want a reader to hold against us

- **The released weights do not reproduce exactly** (449 against 452), so every comparison here
  is against our own 449, not against the paper's number.
- **Experiment 4's gated model was changed after one test number had been seen.** On one seed it
  collapsed — every predicted motion exactly zero from epoch 3. We normalised the features the
  gate reads, chose that fix from training logs only, passed a pilot whose rule was fixed before
  it ran, and **retrained all six gated runs** under it. The superseded runs are kept in
  `results/` under `*_oldgate_*`. It is still a change made after seeing a result.
- **Three seeds is a small sample.** Every verdict rests on a bootstrap over proteins, which
  carries the protein-to-protein variation, not on a test across seeds.
- **The elastic-energy penalty was never a test.** Its gate was not passed, so it ran as a
  three-seed description and it did not raise the success count.
- **The paper's "6 to 15%" is read as percentage points**, because the sentence that carries it
  also says "from 40 to 25%". On that reading our three full-list drops (5.2, 2.6 and 2.7 points)
  fall short of the paper's range; read as a share of the baseline's own count (13.3%, 6.6%, 6.9%)
  they lie inside it. Both readings are printed by `score_exp3.py`.
- **Two verdicts rest on seeds that disagree.** "Reflection matters without the relatives" (per
  seed −11, −1, −53 proteins) and "sign flip costs more without the relatives" (−4, −52, −58).
  With the seeds resampled as well as the proteins, the first no longer excludes 0.
- **The restricted model is ahead of physics only where relatives exist**: +46 proteins at TM ≥ 0.7
  and −12 below it. Its +34 is against our own baseline, the best single mode of the 3 softest
  (289). **Against the published normal mode analysis (303) the lead is +20 proteins, 95% interval
  [−0.36, +3.90] points, which includes 0.** That comparison was added to `score_exp4.py` after
  every run was in, so it is printed as a description with no verdict. The paper's baseline is
  the same 10 Å Cα network with one more step, the removal of springs across small contact areas
  (HOPMA); our model mixes the modes of the plain network (`results/FACTS.md`, section 7).
- **SeaMoon and physics are scored on unequal terms in the paper**, and in our counts that follow
  it: SeaMoon after a rotation fitted to the true motion, physics without one. On equal terms the
  3 softest modes reach 510 against SeaMoon's 449.
- **Nothing here ranks or selects predicted structures.** That is a different project.

## Keeping this repository clean

```bash
bash check_scrub.sh        # exit 0 = no absolute server path, host name, job tag or credential
```

The tree is assembled by a build script in the private working repository, which applies the
scrub and runs this scan plus a second one with explicit names; this copy of the scan is
structural so that the patterns themselves give nothing away. Run it before every commit.
