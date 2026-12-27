# The figures, redrawn in R (27 December 2026)

Drawn in R with ggplot2 and the author's own style file (`figstyle.R`), one saved script per
figure in `tex/`, run from `tex/` with `Rscript`. A static figure is 6.27 inches wide (A4 with
one-inch margins). The R scripts compute nothing:
every value comes from `exp34/results/figure_values/*.csv`, written by
`exp34/scripts/figure_values.py` (results) and `exp34/scripts/export_motion_data.py` (the protein
and the model's prediction, exported on the server). These are the study's figures since
27 December 2026; the earlier matplotlib figures are no longer shipped. Figure 2 is used in its
version `fig2_tm_groups_b`, which keeps each way of scoring in its own panel; `fig2_tm_groups`
and `fig4_ablations_b` are kept as second views. The slide-size figures for a talk are in
`../figures_slides/`.

## One meaning for each colour, in every figure

| Thing | Role in `scale_paper()` | Second sign |
|---|---|---|
| SeaMoon (the model the study is about) | `ours`, dark green | filled circle, solid line |
| Physics: elastic modes, normal mode analysis | `other`, orange | its own shape, its name |
| The restricted model of experiment 4 | `third`, blue | its own shape, its name |
| Random input, and other background | `context`, grey | its name |
| The true (measured) motion | dark ink | its name |
| A model trained on the pruned list | the colour of its model | open mark, broken line |

## The figures

| File | The sentence a reader says after three seconds | What the eye compares | Form |
|---|---|---|---|
| `fig1_effects` | Taking away the sequence embedding costs SeaMoon far more than anything else; pruning the relatives and each loss freedom cost a few points; restricting the output to soft modes is worth the most. | each effect against zero, and the three seeds against each other | one row per effect on a common axis: the three per-seed effects as points, the scorer's mean and interval as a dark bar |
| `fig2_tm_groups` | SeaMoon climbs away from physics only as a test protein gets closer to a training structure, and pruning the relatives takes the climb away. (This holds only with SeaMoon scored after a fitted rotation and physics without.) | SeaMoon (full, pruned) against physics, along the four similarity groups | lines over the ordered groups with their intervals, named at their ends |
| `fig2_tm_groups_b` | With the same fitted rotation, physics beats SeaMoon on proteins unlike the training set and ties with it at TM 0.7 to 0.9; SeaMoon is higher only in the closest group, where the intervals overlap. The pruned SeaMoon stays below physics in every group. | SeaMoon (full, pruned) against physics inside the right panel; the restricted model against the same physics inside the left panel | two panels on one scale, one for each way of scoring, with the same physics calculation in both; lines over the ordered groups with their intervals |
| `fig3_ceiling` | A mix of the 20 softest modes could reach 958 of 1,121 proteins, and the restricted model reaches 323, little above one mode alone. | the ceiling curve against the named lines of what was reached | value against its limit: the curve, with each reached count as a named line |
| `fig4_ablations` | Turning off permutation costs about the same on both training lists; turning off sign flip costs more once the relatives are gone. | for each freedom, the full list against the pruned list | two rows per freedom on one axis, per-seed points under the mean and interval, the paper's range as a marked region |
| `fig4_ablations_b` | Read as percentage points our three full-list losses fall short of the paper's 6 to 15; read as a share of the baseline they lie inside it. | the same three losses against the paper's range, under each reading | two panels with the same rows and the same marked region |
| `fig5_space` | A motion is one direction in a space where the whole protein is one point, and a prediction succeeds when it lies within 50.8° of the true direction. | the angle of each direction to the true motion, against the cone | a drawing: the protein in ordinary space, and the same motion as rays against a cone. The true motion is a direction with a free sign, so no name says "goal state" |
| `anim_<protein>` (2) | The model's predicted move follows the real move more closely than the physics move does, on this protein, on the move shown. | the real move against our model (upper pair of chains) and against physics (lower pair) | frames drawn in R (`anim_motion.R`), packed by ffmpeg (`pack_anim.sh`) |

## A look without the caption (27 December)

A reader who had not seen the study was shown each picture without its caption and asked what it shows.
- `fig1_effects`: it read random input as the one large loss (about -26 points), the other losses as about -2 to -6, and the restricted model's gains as +3 to +24, the largest against itself unrestricted. That is the figure's sentence.
- `fig2_tm_groups_b`: it read "physics leads in the two least similar groups, a tie at 0.7 to 0.9, SeaMoon ahead at 0.9 and above with overlapping intervals". That is the figure's sentence.
- `fig2_tm_groups`: it did not read the figure's sentence. It named SeaMoon full against pruned, and said that SeaMoon against physics is hard to read because the two are scored differently.
- Not run: `fig3_ceiling`, `fig4_ablations`, `fig5_space`, the animations.
