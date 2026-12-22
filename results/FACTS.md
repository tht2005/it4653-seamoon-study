# FACTS: every headline number of the IT4653 SeaMoon project, with its interval, its seeds and the file it comes from

*Written 22 December 2026. This file exists so that whoever writes the report or the slides
quotes from one source instead of from `STATUS.md`'s prose. Nothing here is new: every row is
read off a result file in `exp34/results/`, `exp1/results/`, `explore/results/` or
`weekone/results/`, and every row names that file and the command that rebuilds it. Where
`STATUS.md` and this file ever disagree, the result file wins.*

**Not yet in this file:** the 15 second-tier runs (experiment 3's nine full-list ablations and
experiment 4's six extra runs) were prepared, parity-checked and paused before launch on 22
December. Their rows are listed as *pending* at the end, with the scorer line that will fill
them. The file is to be rewritten after they land and the four scorers are rerun.

## How to read every number here

- **Success**, the unit of nearly every count: a test protein counts as a success when the
  best of the 3 predicted motions has a normalised error (NSSE, after the best rotation where
  the loss fits one) below **0.6**. This is SeaMoon's own criterion and its own `evaluate`.
- **The test set is 1,121 proteins** in every row. A percentage point (pp) is therefore
  11.21 proteins.
- **An arm's count is the mean over its 3 seeds** (8, 9, 10) of the per-protein success, so a
  protein contributes 0, 1/3, 2/3 or 1. Per-seed counts are given beside every mean.
- **Every interval is a 95% percentile bootstrap** over the 1,121 test proteins, 10,000 draws,
  RNG seed 0, paired: a draw takes the same proteins in both arms and in every seed. The four
  scorers compute the identical statistic, so the experiments are comparable with each other.
- **"Differs" means the interval excludes 0.** No p-value is computed anywhere in this project.
- A **drop** is written negative, a **gain** positive.
- The scorers draw from one bootstrap stream, so a comparison's interval depends on how many
  comparisons precede it in the same run. Point estimates never do. Quote intervals from the
  dated file named in the row, not from an older or newer run of the same scorer.

## 1. Does the published result reproduce? (week one, 9 December)

| Fact | Value | Source |
|---|---|---|
| Released five-reference weights, our evaluation | **449** successes of 1,121 | [weekone/results/eval_summary.json](../../weekone/results/eval_summary.json) |
| Published value for the same weights | 452 | the paper's table, [WEEK1_CHECK.md](../../weekone/WEEK1_CHECK.md) |
| Released one-reference weights | 439, against 439 published | WEEK1_CHECK.md |
| Per-protein difference against the authors' file | median 0.0013, largest 0.148 | [compare_5ref.csv](../../weekone/results/compare_5ref.csv) |
| Verdict by the rule fixed before the run | **fail**: 7 proteins cross 0.6, none by less than 0.001 | WEEK1_CHECK.md |

**What it settles.** Retrained models are compared against **our own 449**, not the published
452 (decided 9 December). Every count in this file is on that footing.

## 2. The physics ceiling and the spring cutoff (explore, 10 December)

The cutoff was chosen on the **validation** proteins by a rule written into the launcher before
the run; no test protein was read.

| Fact | Value | Source |
|---|---|---|
| Cutoff chosen | **10 Å** (highest 20-mode ceiling on validation; no other cutoff within the 11-protein tie band) | [cutoff_sweep.out.txt](cutoff_sweep.out.txt) |
| Validation ceiling by cutoff, 20 modes, of 1,099 | 8 Å 897 (81.6%), **10 Å 919 (83.6%)**, 12 Å 900, 15 Å 857, 18 Å 803 | cutoff_sweep.out.txt |
| Cost of 10 Å | 245 validation proteins have zero-energy modes, against 55 at 12 Å | cutoff_sweep.out.txt |
| **Test ceiling at 10 Å, 20 modes** | **958 of 1,121 (85.5%)** | [nma_ceiling.out.txt](../../explore/nma_ceiling.out.txt), section "cutoff 10" |
| Test ceiling, 20 modes, closest-training TM below 0.5 | 83.4% of 193 | same |
| Test ceiling, 10 modes / 3 modes | 792 (70.7%) / 453 (40.4%) | same |
| **Best single mode of the 3 softest** (experiment 4's line) | **289 (25.8%)** | same |
| 20 random directions | **0** | same |
| Published NMA on the same proteins | **303 (27.0%)** | the paper's table; reproduced in nma_ceiling.out.txt |
| Scoring-terms check: 3 softest modes under SeaMoon's fitted rotation | 510 (45.5%), against 449 for SeaMoon | same |
| Torsion-space ceiling, 20 modes | 965 against 958, so barely higher | [nma_ceiling_torsion.out.txt](../../explore/nma_ceiling_torsion.out.txt) |

**What it settles.** The proposal's experiment 4 sentence now quotes 85% and 83% at 10 Å
(`proposal/proposal.md:52`); it quoted the 15 Å "81% (78%)" until 22 December.

## 3. Are the predictions unphysically stiff? (step 0.2, 10 December)

| Fact | Value | Source |
|---|---|---|
| Median stiffness, prediction / truth, 1,099 validation proteins | 0.165 / 0.225, **ratio 0.82** | [stiff_check_val.json](stiff_check_val.json) |
| Gate fixed before the run | penalty runs in full only if the ratio exceeds 1.2 | [PLAN.md](../PLAN.md) step 0.2 |
| Outcome | gate **not** passed: the penalty runs as a 3-seed control at one strength, λ_E = 0.95 | PLAN.md |
| Projecting truth-rotated predictions onto the 20 softest modes | validation successes 442 → **530** of 1,099 | stiff_check_val.json |

## 4. Experiment 1: does pruning the relatives cost more than removing the same rows at random?

Scorer: `python3 -I exp1/scripts/score_exp1.py exp34/results external/seamoon/utils`
→ [score_exp1_2026-12-22.txt](score_exp1_2026-12-22.txt) (identical to the 17 December run).

| Arm | Per-seed (8/9/10) | Mean | Result file |
|---|---|---|---|
| `base_full`, full list | 450 / 444 / 432 | **442.0** | `eval_base_full_s{8,9,10}.json` |
| `base_seqp`, sequence-pruned | 347 / 348 / 362 | **352.3** | `eval_base_seqp_s*.json` |
| `base_seqr`, its size-matched random control | 405 / 414 / 416 | **411.7** | `eval_base_seqr_s*.json` |
| `base_strp`, structure-pruned (TM ≥ 0.80) | 361 / 355 / 353 | **356.3** | `eval_base_strp_s*.json` |
| `base_strr`, its size-matched random control | 410 / 408 / 396 | **404.7** | `eval_base_strr_s*.json` |

| Comparison | Difference | 95% interval | Verdict |
|---|---|---|---|
| **Sequence rule** (`base_seqp` − `base_seqr`) | **−59.3 proteins (−5.29 pp)** | [−7.14, −3.45] pp | **differs, lower** |
| **Structure rule** (`base_strp` − `base_strr`) | **−48.3 proteins (−4.31 pp)** | [−6.18, −2.47] pp | **differs, lower** |
| The two rules against each other | −11.0 proteins (−0.98 pp) | [−2.94, +0.95] pp | no difference |
| `base_seqp` − `base_full` (descriptive) | −89.7 proteins (−8.00 pp) | [−10.02, −6.01] pp | |
| `base_strp` − `base_full` (descriptive) | −85.7 proteins (−7.64 pp) | [−9.55, −5.68] pp | |

**Successes by closest training TM-score** (mean over seeds; 193 / 371 / 427 / 130 proteins):

| Group | `base_full` | `base_seqp` | `base_seqr` | `base_strp` | `base_strr` | NMA |
|---|---|---|---|---|---|---|
| below 0.5 | 43.3 | 42.0 | 43.0 | 44.3 | 44.0 | 41 |
| 0.5 to 0.7 | 127.7 | 116.3 | 112.0 | 123.0 | 112.0 | 94 |
| 0.7 to 0.9 | 186.0 | 145.7 | 175.0 | 141.0 | 170.0 | 112 |
| 0.9 and above | 85.0 | 48.3 | 81.7 | 48.0 | 78.7 | 56 |

**What it settles.** Both pruning rules cost significantly more than removing the same number
of rows at random, and the two rules cannot be told apart. The whole lead over NMA sits in the
proteins that have a close relative in training: at TM ≥ 0.9 the full list scores 85.0 against
NMA's 56 and the pruned lists 48.3 and 48.0, while below TM 0.5 every arm scores 42 to 44
against NMA's 41.

**The lists themselves** ([exp1/results/exp1_lists.json](../../exp1/results/exp1_lists.json),
built by `exp1/scripts/build_lists.py`): 14,957 rows over 5,119 proteins. Sequence rule drops
1,687 proteins and 5,076 rows, keeping 9,881. Structure rule (`max_tm_either_norm` ≥ 0.80,
size-matched to the sequence rule) drops 1,556 proteins and 5,101 rows, keeping 9,856. At the
usual TM 0.5 line it would have dropped 13,875 of 14,957. Each random control drops the same
number of proteins at each reference count (1 to 5).

**The similarity search behind them**
([weekone/results/search_summary.json](../../weekone/results/search_summary.json)): 16.8 million
alignments, 637 CPU-hours; our best hit equals the authors' published hit for 1,061 of the
1,121 test proteins; 13,484 of 14,957 training samples reach TM ≥ 0.5 to some test protein.

## 5. Experiment 2: what does the network reach when the input carries no information?

Scorer: `python3 -I exp34/scripts/score_exp2.py exp34/results external/seamoon/utils`
→ [score_exp2_2026-12-22.txt](score_exp2_2026-12-22.txt) (identical to the 21 December run).
The rule, including the reading of the paper's remark, was fixed before the runs finished.

| Fact | Value | 95% interval | Source |
|---|---|---|---|
| `rand_full` per seed (8/9/10) | 154 / 146 / 154 | | `eval_rand_full_s*.json` |
| **The floor** | **151.3 of 1,121 (13.50%)** | [130.0, 172.7] proteins = [11.60, 15.40]% | score file |
| The authors' remark about their own ablation | "over 100 proteins" | | paper, saved text line 157 |
| Verdict, our reading | **reproduced**: the whole interval lies above 100 | | score file |
| **The drop** (`rand_full` − `base_full`) — what the pLM embedding is worth | **−290.7 proteins (−25.93 pp)** | [−28.84, −22.96] pp | score file |
| `rand_full` against the published NMA | −151.7 proteins (−13.53 pp) | [−16.83, −10.08] pp | score file |
| The floor as a share | 34.2% of `base_full`'s 442.0; 49.9% of NMA's 303 | | score file |
| Success **rate** by closest-training TM group | 9.8%, 18.2%, 11.9%, 10.8% — flat, no rise with TM | | score file |
| Best epoch of 500 | 21, 23, 36 | | `run_summary_rand_full_s*.json` |
| Median best error | 0.855 / 0.854 / 0.851 | | `eval_rand_full_s*.json` |

**What it settles.** A network of this shape fed pure noise still reaches half of what normal
mode analysis reaches, from protein length and coverage alone — the floor is flat across the
similarity groups, so nothing leaks through the random-input path. The 290.7-protein gap is
the embedding's whole contribution. **It is not evidence that the embedding is unnecessary.**

**How the random input is defined** (fixed before any run, `exp34/scripts/exp2_random_emb.py`):
only `emb` is replaced, labels and coverage pass through untouched; the matrix is drawn iid
normal matched to the **real per-channel mean and standard deviation**
(`data/emb_channel_stats.pt`, 300 samples, 89,146 residues — not N(0, 1), which would be about
four times too large and would confound "no information" with "badly scaled"); it is fixed per
protein from a seed derived from the sample name **and** the run seed; shape and dtype are
preserved exactly. The matrices are precomputed per seed to disk and the run summary records
`"source": "disk"`. Tests: `test_exp2_random_emb.py`, 32 of 32 pass.

## 6. Experiment 3: do the loss's freedoms still matter without relatives?

Scorer: `python3 -I exp34/scripts/score_exp3.py exp34/results external/seamoon/utils`
→ [score_exp3_2026-12-22.txt](score_exp3_2026-12-22.txt) (same numbers as the 20 December run).
The rule is PLAN lines 118–124, fixed before any of these runs.

**Tier 1, the sequence-pruned list, closed on 3 seeds:**

| Arm | Per-seed (8/9/10) | Mean | Drop against `base_seqp` | 95% interval | As a share of 352.3 |
|---|---|---|---|---|---|
| `base_seqp` | 347 / 348 / 362 | 352.3 | — | — | — |
| `noperm_seqp` (`allow_permutations` off) | 288 / 278 / 302 | 289.3 | **−63.0 (−5.62 pp)** | [−7.05, −4.25] pp | −17.9% |
| `nosign_seqp` (`allow_sign_flip` off) | 304 / 266 / 285 | 285.0 | **−67.3 (−6.01 pp)** | [−7.49, −4.55] pp | −19.1% |
| `norefl_seqp` (`allow_reflections` off) | 336 / 347 / 309 | 330.7 | **−21.7 (−1.93 pp)** | [−3.06, −0.80] pp | −6.1% |

| Which freedom matters most (descriptive) | Difference | 95% interval |
|---|---|---|
| permutation against sign flip | +4.3 proteins (+0.39 pp) | [−1.19, +1.96] pp — cannot be told apart |
| permutation against reflection | −41.3 proteins (−3.69 pp) | [−5.17, −2.23] pp |
| sign flip against reflection | −45.7 proteins (−4.07 pp) | [−5.38, −2.80] pp |

**The paper's figure to compare with:** "degraded the performance by 6 to 15%", which in the
paper goes with "from 40 to 25%" (saved text line 157), so we read it as **percentage points**.
On that reading the two big freedoms sit at or above the top of the range (5.62 and 6.01 pp)
and the reflection at its bottom (1.93 pp). Read instead as a share of the baseline's own count
they are 17.9%, 19.1% and 6.1%. Both readings are printed by the scorer.

**The elastic-energy penalty, a 3-seed control on the full list** (the gate of step 0.2 was not
passed, so it is a description and not a test): 425 / 436 / 440 successes, mean **433.7**,
against the baselines' 442.0; median best error 0.676 to 0.680 against 0.669 to 0.677
([eval_pen095_full_s8.json](eval_pen095_full_s8.json) and its two siblings). **The penalty did
not raise the success count.**

## 7. Experiment 4: does a physics-restricted model beat normal mode analysis?

Scorer: `python3 -I exp34/scripts/score_exp4.py exp34/results external/seamoon/utils explore/results/nma_ceiling_test_rc10.csv`
→ [score_exp4_2026-12-22.txt](score_exp4_2026-12-22.txt) (identical to the 17 December run).
All three verdicts were fixed in PLAN before the runs.

| Arm | Per-seed (8/9/10) | Mean | Kept epoch of 500 | Result file |
|---|---|---|---|---|
| `gated_full` (the main model) | 324 / 319 / 326 | **323.0** | 155 / 223 / 371 | `gated_full_s*_test_eval.csv` |
| `gated_seqp` (same, pruned list) | 302 / 296 / 293 | **297.0** | 11 / 124 / 281 | `gated_seqp_s*_test_eval.csv` |
| `free_full` (same network, no projection) | 55 / 54 / 51 | **53.3** | 349 / 302 / 409 | `free_full_s*_test_eval.csv` |

| Verdict | Comparison | Difference | 95% interval | Verdict |
|---|---|---|---|---|
| **Pass** | `gated_full` − best single mode of the 3 softest (289) | **+34.0 proteins (+3.03 pp)** | [+0.95, +5.14] pp | **YES** |
| **Restriction helps** | `gated_full` − `free_full` | **+269.7 proteins (+24.06 pp)** | [+21.68, +26.43] pp | **YES** |
| **Dependence** | SeaMoon's drop (89.7) − the gated model's drop (26.0) | **+63.7 proteins (+5.68 pp)** | [+3.51, +7.88] pp | **YES** |

**Successes by closest training TM-score** (mean over the seeds each pair shares):

| Group | `gated_full` | `gated_seqp` | `base_full` | `base_seqp` |
|---|---|---|---|---|
| below 0.5 | 38.3 | 44.7 | 43.3 | 42.0 |
| 0.5 to 0.7 | 89.7 | 91.0 | 127.7 | 116.3 |
| 0.7 to 0.9 | 128.7 | 109.7 | 186.0 | 145.7 |
| 0.9 and above | 66.3 | 51.7 | 85.0 | 48.3 |

**What it settles.** Predicting 20 mode coefficients instead of a free field beats the best
single soft mode (the physics baseline in the same frame), the restriction is worth 270
proteins against the same network without it, and the restricted model loses far less than
SeaMoon when the training relatives are removed — 26 proteins against 90. It stays below the
published NMA's 303 and far below the 958-protein ceiling of its own 20 modes.

**One caveat that belongs with every experiment 4 number.** The gated model collapsed on one
seed under the planned gate (all predicted motions exactly 0 from epoch 3). The gate's input is
now normalised per protein (`modes_model.py`, the 12 December fix), the fix was chosen from
training logs and passed a 100-epoch pilot whose rule was fixed before it ran, and **all six
gated runs were retrained under it**. The old seed-8 runs are kept as `*_oldgate_*`. This is a
change to the planned model made after one test number (287) had been seen, and the report must
say so.

## 7b. What the 3 × 3 best-match buys (22 December)

Every count in this study, ours and the paper's, comes from SeaMoon's rule: the network emits
three motions, the data gives up to three true ones, and a protein succeeds when the best of
the nine pairings is below 0.6. We kept that rule. This measures what rests on it, read
straight from the stored 3 × 3 error matrices with nothing re-run
(`python3 -I exp34/scripts/score_best_of_three.py exp34/results`
→ [score_best_of_three_2026-12-22.txt](score_best_of_three_2026-12-22.txt)).

| `gated_full` seed | one predicted motion | best of 3 | gain | each alone | all three | pairwise Jaccard | lands on truth 1/2/3 |
|---|---|---|---|---|---|---|---|
| 8 | 160 | **324** | +164 | 160 / 158 / 177 | 32 | 0.28 / 0.28 / 0.22 | 235 / 61 / 28 |
| 9 | 195 | **319** | +124 | 195 / 143 / 151 | 33 | 0.25 / 0.31 / 0.23 | 234 / 57 / 28 |
| 10 | 154 | **326** | +172 | 154 / 147 / 176 | 29 | 0.21 / 0.25 / 0.23 | 237 / 56 / 33 |

**The three predictions are complementary, not redundant.** Each single predicted motion reaches
only 143 to 195 of the 1,121 test proteins; together they reach 319 to 326. The sets barely
overlap — pairwise Jaccard 0.21 to 0.31, and only about 30 of the roughly 320 successes are
caught by all three. So the best-of-three is genuine, and **roughly doubles** the count a single
predicted motion would give. The same holds on the pruned list (`gated_seqp`) and far more
sharply for the free-field control (`free_full`, Jaccard 0.04 to 0.14, no protein caught by all
three).

**The freedom on the TRUTH side is used unevenly:** about 73% of the successes land on the first
true motion (235 of 324 at seed 8), which is the largest principal component of the protein's
measured variability; the third true motion takes under 10%.

**What this means for the report.** The honest sentence is not "the model predicts the motion"
but "the model proposes three motions, and one of them matches one of the protein's three
measured motions for 324 of 1,121 test proteins; a single proposal would reach about 160". The
*comparisons* in this study are unaffected, because the physics baseline (289) and every other
arm are scored by the identical 3 × 3 rule — it is the absolute number that needs the caveat.

**A hypothesis this killed.** On two bundled proteins the cosines between the model's three
predicted directions were high (up to 0.89), which suggested the three were near-duplicates and
the rule was flattering us. Measured over all 1,121 proteins, that is wrong: whatever their
directions, they succeed on different proteins. The direction-cosine check over the test set was
therefore dropped as answered — it would explain the mechanism, not change the conclusion.

## 8. Cost and provenance

| Fact | Value | Source |
|---|---|---|
| One SeaMoon training, quiet H100 | 2.3 GPU-hours (16.5 s × 500 epochs) | WEEK1_CHECK.md |
| GPU memory per run under a cap | 0.83 to 0.88 GB allocated, 1.8 to 3.7 GB reserved (4 GB cap) | the `run_summary*.json` files |
| One MI250 GCD against a quiet H100 | about 1.9× slower per epoch | [parity_mi250/parity_report.txt](parity_mi250/parity_report.txt) |
| Nine runs side by side on 8 MI250 GCDs | 4 h 24 min for the set, 29.5 to 30.6 s per epoch | STATUS, 17 December |
| Structural search | 637 CPU-hours, 16.8 M alignments | search_summary.json |
| Data on disk | 11 GB embeddings, 1.1 GB modes, 9.4 GB per random-input seed | the server workspace |
| **MI250 against H100, SeaMoon's own path** | 347 successes on both, max \|Δ\| 4e-7, mean 7.4e-8 against exact fp32; training within 0.41% over 5 epochs | [parity_mi250/parity_report.txt](parity_mi250/parity_report.txt) |
| **MI250 against H100, the mode model** | 324 successes on both, 0 flips, max \|Δ\| 1e-6, mean 1.1e-7 against exact fp32; training within 0.653% over 5 epochs | [parity_mi250/modes_parity_report.txt](parity_mi250/modes_parity_report.txt) |
| Why the raw comparison reads 2e-5 | the H100 runs cuDNN's TF32 path; with `NVIDIA_TF32_OVERRIDE=0` the two machines agree to 1e-7 | both parity reports |
| SeaMoon commit the work builds on | `57ff0b5` | PLAN.md Record |
| Paper statements used | quote-checked against `weekone/sources/seamoon_PMC7618322.txt`, lines 97, 104, 114, 157, 161, 165, 308, 321, 355 | PLAN.md Record |

## 9. Pending: the 15 second-tier runs

Prepared, parity-gated and paused before launch on 22 December (STATUS, section of that date).
When they land, rerunning the two scorers fills these rows:

| Arm | What it answers | Rows it will fill |
|---|---|---|
| `noperm_full`, `nosign_full`, `norefl_full` × 3 seeds | the paper's own ablation setting, the full list | three drops against `base_full`'s 442.0, and the **interaction** — the pruned drop minus the full drop, per switch, which is "does the freedom matter more once the relatives are gone" |
| `plain_full` × 3 seeds (gate off, projection on) | how much of experiment 4 is the gate | `gated_full` − `plain_full` |
| `gated_rand_full` × 3 seeds (random matrices, restriction on) | what the embedding is worth **inside** the restricted model | `gated_full` − `gated_rand_full`, to set beside experiment 2's −290.7 for SeaMoon itself |

Both scorers already print these lines and say "not available" until the runs exist; their rules
and their tests were written before the runs, as experiment 2's were
(`test_score_exp3.py`, `test_score_exp4.py`).

## Figures built from these files

`exp34/scripts/make_figures.py` (run from the project root) writes to `exp34/results/figures/`:

| Figure | What it shows |
|---|---|
| `fig1_effects.*` | the four experiments' headline effects in percentage points with their 95% intervals, on one axis |
| `fig2_tm_groups.*` | success **rate** by closest-training TM-score, per arm, against NMA — the picture behind experiments 1 and 2 |
| `fig3_ceiling.*` | the 10 Å ceiling against k modes, with SeaMoon, NMA and the restricted model marked |
| `fig4_ablations.*` | experiment 3's three drops with their intervals, beside the paper's 6 to 15% band |

`exp34/scripts/make_space_figure.py` writes one more, the explanatory pair rather than a result:

| Figure | What it shows |
|---|---|
| `fig5_space.*` | **left**, one protein moving from its original to its goal conformation in ordinary space; **right**, the same motion with the whole protein as a single point in ℝ³ⁿ, the space the loss actually works in. The right panel turns three numbers of this study into geometry: SeaMoon's error is 1 − cos²θ, so **the success line NSSE < 0.6 is exactly a cone of 50.8°** around the true motion (mirrored, because the loss ignores sign); a random direction in 3n = 1,122 dimensions sits at **89.4°**, which is why 20 random directions succeed on 0 of 1,121 proteins; and the best mix of the 20 softest modes sits at **11.9°** for the protein drawn, which is the ceiling of experiment 4's restriction. Built from the 10 proteins SeaMoon bundles, so it needs no downloaded data. The protein is picked by a stated rule (the one whose motion the 20 modes capture best) and the drawing amplitude is a display choice, both printed by the script. |

And one demonstration rather than a figure, `exp34/scripts/make_motion_animation.py`:

| File | What it is |
|---|---|
| `anim_5SUPA_7LUVM.{gif,mp4}` | the trained experiment 4 model run on the CPU over the 10 proteins SeaMoon bundles — all of them test proteins it never saw — animating its predicted movement (blue) beside the real one (orange), with the whole protein drawn as a single moving point beside it. The protein shown is the one the model predicts best (error 0.337; a success is below 0.6), by a rule the script prints along with its error on all ten. It succeeds on 4 of the 10, which is in line with `gated_full`'s 324 of 1,121 over the whole test set. |
| `anim_4C8VA_4C8WI.{gif,mp4}` | the same, for a 104-residue protein (error 0.395) — harder to beat for legibility on a slide, since the chain can be followed by eye. |

Both carry no score, no axis label and no term on the image itself: the amplitude is a display
choice and the two moves are drawn at the same size, because the model is trained to get the
direction of a movement right and not its size.

**Three moves, not two, and why.** A viewer who sees one straight move beside another asks the
obvious question: what does a trained model add over interpolating between two known
structures? The figure now answers it rather than inviting it. **Neither prediction is shown
the goal**: our model reads the sequence embedding, the physics baseline (the best of the three
softest modes of a spring network on the START structure) reads only the shape it begins from,
and the goal is used to grade them. Linear interpolation is not a competing method at all — it
needs both ends, so it *is* the answer.

Two scorings of the same thing, which do not always agree, and both are reported here:

- **Head to head on one real move** (what the figure draws, since it animates one movement):
  5SUPA_7LUVM ours **0.337** against physics 0.587; 4C8VA_4C8WI ours **0.395** against 0.619.
- **The project's own rule**, where each method takes its best of its 3 predictions × the 3
  real moves and so may be matched to a different one: over the 10 bundled proteins our model
  wins **6 of 10**, and on 4C8VA_4C8WI physics edges it, 0.391 against 0.395. Over all 1,121
  test proteins: physics 289, our restricted model 323, SeaMoon's free field 449, random input
  151, and the ceiling of the 20-mode basis 958.

The gain over physics is real and **modest** — +34 proteins, 95% interval [+0.95, +5.14]
percentage points — and a slide that implies more than that is overselling the result.

**All three panels are real vectors, and the right one hides nothing.** Its three axes are built
from the matched real move, our prediction and the physics one, so all three drawn paths lie
exactly in the space shown — their lengths and the angle between them are the real
ones, and the script prints the capture (100% of each). The obvious alternative, using the
protein's three measured directions as axes, was rejected after measuring it: it shows all of
the real move but only **81%** of our prediction, and the fifth it hides is exactly our error,
so the two paths would look closer than they are. Reducing the dimension by fitting (PCA over
the animation's frames) would be worse still: the frames are a linear interpolation, so they
lie on a line by construction and the fit would only recover what was put in.
