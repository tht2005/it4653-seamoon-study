# The figures for the talk (27 December 2026)

A 10-minute course talk, 16:9 slides, one message a slide. These are new drawings for a slide, not the
paper-size figures of `../figures_r/` made smaller: each holds one comparison, in large text, and is read
in three seconds from the back of a room. They are drawn in R with ggplot2 and the author's own style
file (`figstyle.R`), one saved script a figure in `tex/`, run from `tex/` with `Rscript`. Every script
starts with `source("slide.R")` and ends with `save_slide(plot, name, size)`.

**The scripts compute nothing.** Every value comes from `exp34/results/figure_values/*.csv`, written by
`exp34/scripts/figure_values.py` and, for the slides, `exp34/scripts/figure_values_slides.py`.

**Sizes** (`slide.R`): `wide` 5.9 x 2.75 in fills a frame under its title; `side` 3.7 x 2.75 in leaves a
column for words; `half` 2.9 x 2.75 in, two on a frame. Text base 12 point, nothing under 9. No title
inside a figure: the slide's title says the finding.

**Words on a slide.** The audience is a deep learning class, not structural biologists. In the pictures:
"physics" (never "NMA"), "relatives" for training proteins similar to a test protein, "restricted model"
or "our model" for the model of experiment 4, "successful test proteins" for the count. No run name
(`base_seqp`, `gated_full`) appears in a picture.

## One meaning for each colour, the same as in `../figures_r/`

| Thing | Role in `scale_paper()` | Second sign |
|---|---|---|
| SeaMoon (the published model) | `ours`, dark green | filled circle, solid line |
| Physics: elastic modes, normal mode analysis | `other`, orange | triangle, its name |
| The restricted model of experiment 4 | `third`, blue | square, its name |
| Random input, a random cut, other background | `context`, grey | its name |
| The true (measured) motion | dark ink | its name |
| A model trained without the relatives | the colour of its model | open mark, broken line |

## The figures

| File | Slide | The sentence the audience says after three seconds | What the eye compares | Form | Size | Values |
|---|---|---|---|---|---|---|
| `s02_space`, and the right panel alone in two steps, `s02_cone_step1` and `s02_cone_step2` (size `side`) | 2, the task | A motion is one direction for the whole protein, and a prediction succeeds when it lies within 50.8° of the true direction; a random direction lies at 89°. | the angle of each direction to the true motion, against the cone | a drawing in two panels: the protein with its arrows, and the same motion as rays against the cone | wide | `space_table.csv`, `space_<protein>.csv`, `constants.csv`, `motion_picks.csv` |
| `s03_published_lead` | 3, the question | As published, SeaMoon's lead over physics grows from 6 points to 22 as a test protein gets closer to a training structure. | SeaMoon against physics along the four similarity groups | two lines over the ordered groups with their intervals, named at their ends, the lead written at the first and the last group | side | `slides_tm_groups.csv` (`seamoon_published`), `tm_groups.csv` (`nma_published`), `slides_published_lead.csv` |
| `s05_pruning_counts` | 5, result 1 | Taking the relatives out of training costs SeaMoon about 59 proteins more than taking out the same number of rows at random. | relatives removed against a random cut of the same size, for each of the two rules | one row an arm on a common axis of successful test proteins: three seeds as points, the mean as a dark bar, the difference as a named gap | side | `slides_counts.csv`, `effects.csv` (`e1_seq`, `e1_str`) |
| `s05_pruning_by_similarity` | 5, result 1 | Without the relatives SeaMoon climbs much less with similarity (to 37% in the closest group, against 65%): the loss sits at TM-score 0.7 and above, and a random cut does not cause it. | full list, random cut and relatives removed, along the four similarity groups | three lines over the ordered groups with their intervals, named at their ends | side | `tm_groups.csv` (`base_full`, `base_seqp`), `slides_tm_groups.csv` (`base_seqr`) |
| `s06_input_and_loss` | 6, results 2 and 3 | Without the sequence embedding SeaMoon loses 26 points; each of the three freedoms of its loss is worth 3 to 5 points. | each loss against zero, and against the others | one row an effect on a common axis in percentage points: three seeds as points, the mean and its interval as a dark bar, the value written | wide | `effects.csv` (`e2_drop`, `e3_noperm_full`, `e3_nosign_full`, `e3_norefl_full`) |
| `s07_ceiling_step1`, `s07_ceiling` | 7, our model | The best mix of a protein's 20 softest modes could reach 958 of 1,121 proteins (step 1); the restricted model reaches 323, little above one mode alone (the full figure). | the ceiling curve against what was reached | value against its limit: the curve, then each reached count as a named line | wide | `ceiling.csv`, `arms.csv`, `constants.csv` |
| `s08_restricted_counts` | 8, result 4 | The restriction lifts the same network from 53 to 323 proteins, past the best single soft mode at 289; without its gate it reaches 197, on random input 286. | the restricted model against physics and against itself with one part taken away | one bar an arm from zero, ordered by size, ending at the mean, with the three seeds as points at its end; physics as its own bar and as a broken line through all rows | side | `slides_counts.csv`, `effects.csv` (`e4_pass`) |
| `s08_dependence` | 8, result 4 | When the relatives are removed SeaMoon loses 90 proteins and the restricted model 26. | the loss of each model, side by side on one axis | one bar a model whose length is the loss itself, with the three seeds as points; the two counts stand as words under it, because the two models are scored in different ways and their levels must not share an axis | side | `slides_pruning_loss.csv`, `effects.csv` (`e4_dependence`) |
| `s09_two_scorings` | 9, what does not hold | With the same fitted rotation, physics is ahead of SeaMoon in the two least similar groups, ties with it at 0.7 to 0.9 and is behind only in the closest group, where the intervals overlap; the restricted model's mean is above the same physics only from 0.7 up, and its intervals overlap those of physics in every group. | SeaMoon against physics in one panel, the restricted model against the same physics in the other | two panels on one scale, one for each way of scoring; lines over the ordered groups with their intervals | wide | `tm_groups.csv` |
| `b01_loss_both_lists` | backup | Turning off permutation costs about the same with and without the relatives; turning off sign flip costs more once the relatives are gone, but the three seeds disagree. | for each freedom, the full list against the list without relatives | two rows a freedom on one axis, per-seed points under the mean and interval, and the stored difference between the two lists with its interval written beside | wide | `effects.csv` (the six `e3_*_full` and `e3_*_seqp` rows and the three `e3_inter_*` rows) |
| `anim_<protein>_wide` (2), with `still_<protein>` | 8, result 4 | The model's predicted move follows the real move more closely than the physics move does, on this protein, on the move shown. | the real move against our model (left pair of chains) and against physics (right pair) | frames drawn in R, side by side for a 16:9 slide, packed by ffmpeg; a still of the first frame for a PDF | wide | `motion_<protein>.csv`, `motion_picks.csv` |

## What the figures must not hide

- SeaMoon is scored after a rotation fitted to the true motion; physics and the restricted model are
  scored in the structure's own frame. A picture that puts counts of both kinds on one axis says so
  in the picture. Only `s09_two_scorings` compares SeaMoon with physics on equal terms.
- `s03_published_lead` shows the published comparison as published, which is on unequal terms; the
  slide after it does not correct that, slide 9 does.
- The true motion is a principal direction of the measured structures with an arbitrary sign, not a
  step from one state to another. No picture says "goal state".
- The two animated proteins are picked cases (`../figures_r/captions/anim_motion.md`), not typical ones.
- `s08_restricted_counts` writes "+34 over physics": that is against the study's own baseline, the best
  single mode of the 3 softest (289). The published physics count is 303. Against it the lead is +20
  proteins, 95% interval [−0.36, +3.90] points, which includes 0 (`score_exp4`'s descriptive block,
  added 27 December). `s07_ceiling` shows the 303.
- `s08_dependence` gives SeaMoon's loss as 90 proteins against its full list. That includes the cost of a
  shorter training list; against a random cut of the same size the loss is 59 (`s05_pruning_counts`).
- The drawing says "true motion" and the animations say "real move", as their paper-size versions do.
