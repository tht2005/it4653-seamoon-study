# fig2_tm_groups

## Caption

**Success rate by similarity to the training set.** The 1,121 test proteins are split into four groups by the TM-score of each protein to its closest training structure; similarity rises from left to right. Each mark is the share of the group's proteins that succeed, that is, whose best predicted motion has an error below 0.6. Trained on the full list (filled circles, solid line), SeaMoon climbs from 22% to 65%. Trained on the pruned list, from which every protein with a sequence match to a test protein was removed (open circles, broken line), it ends at 37%, below the published physics (triangles, 43%). Below a TM-score of 0.5 these three and the restricted model (squares) are level.

The two kinds of score are not on equal terms. SeaMoon's error, also on random input (diamonds), is taken after a rotation is fitted to the true motion. The published physics and the restricted model are scored in the structure's own frame, with no rotation. The height of a green line above the orange one is therefore not a fair measure of a lead: with the same fitted rotation, the best of the 3 softest modes passes on 510 proteins, against 442 for SeaMoon.

Each trained model is the mean of 3 seeds; the published physics is one fixed result. Vertical lines are 95% bootstrap intervals over the proteins of the group, with the trained models kept fixed, so they do not show the spread between seeds. Marks of one group stand side by side only to keep them apart. On random input the rate is 9.8, 18.2, 11.9 and 10.8% over the four groups: it does not rise with similarity, but it is not flat.

## Alternative text

Line chart of the success rate over four groups of test proteins, ordered by similarity to the training set. SeaMoon trained on the full list rises from 22% to 65%; trained on the pruned list it rises only to 37%, below published physics at 43% and the restricted model at 51%. SeaMoon is scored after a fitted rotation, physics and the restricted model are not.
