# s08_dependence

**Say:** When the relatives leave the training list, SeaMoon loses 90 successful proteins and the restricted model loses 26.

**How to read it:** Each bar is the loss, the mean of 3 seeds; the points are the seeds. Compare the two losses, not the counts under the bars: SeaMoon is scored after a fitted rotation and the restricted model is not. The two losses differ by 64 proteins, 5.68 percentage points, with a 95% bootstrap interval over the 1,121 test proteins of 3.48 to 7.88. The relatives are those found by sequence, and the loss includes the cost of a shorter training list.
