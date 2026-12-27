# fig2_tm_groups_b

## Caption

**Success rate by similarity to the training set, with each way of scoring in its own panel.** The 1,121 test proteins are split into four groups by the TM-score of each protein to its closest training structure; similarity rises from left to right, and the number of proteins stands in brackets. Each mark is the share of the group's proteins that succeed (best error below 0.6). Compare different models only inside a panel. Across the panels, only the two physics lines compare: they show what the fitted rotation adds.

Physics (triangles) is the same calculation in both panels: the best single mode of the 3 softest. Only the scoring differs. Left: the error is taken in the structure's own frame, with no rotation fitted. The restricted model (squares) and physics are close in the first two groups; the restricted model is higher in the last two, where the intervals still overlap. Right: the error is taken after a rotation is fitted to the true motion. The rotation raises physics from 289 to 510 proteins in all. Physics now passes more often than SeaMoon trained on the full list (filled circles) in the first two groups, equally often between 0.7 and 0.9, and less often from 0.9 upward, where the intervals overlap. SeaMoon trained on the pruned list (open circles, broken line) stays below physics in every group. SeaMoon on random input (diamonds) is the background.

The physics here is our own calculation. The published normal mode analysis, scored in the structure's frame, passes on 303 proteins in all: 21.2, 25.3, 26.2 and 43.1% over the four groups, against 23.3, 25.6, 23.4 and 37.7% for ours in the left panel.

Each trained model is the mean of 3 seeds; physics is one fixed calculation. Vertical lines are 95% bootstrap intervals over the proteins of the group, with the trained models kept fixed, so they do not show the spread between seeds. Marks of one group stand side by side only to keep them apart. On random input the rate is 9.8, 18.2, 11.9 and 10.8%: it does not rise with similarity, but it is not flat.

## Alternative text

Two line charts of the success rate over four groups of test proteins, ordered by similarity to the training set, with the same physics calculation in both. Left, scored with no rotation fitted: the restricted model and physics are close at first, and the restricted model ends higher, 51% against 38%. Right, scored after a rotation is fitted to the true motion: physics leads SeaMoon in the two least similar groups, they tie in the third, and SeaMoon ends higher, 65% against 55%; SeaMoon trained on the pruned list stays below physics throughout.
