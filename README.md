# Which way does a protein move?

**A course project that tests a published AI model against simple physics.**
IT4653, Deep Learning and Its Applications, Hanoi University of Science and Technology, 2026.

<p align="center">
  <img src="figures_slides/tex/anim_4C8VA_4C8WI_wide.gif" width="820" alt="A protein chain swinging along its real motion, with a model's prediction and a physics prediction drawn on top">
</p>

*A small protein swinging along its real motion (black). On top of it, the motion predicted by
our model (blue, left) and by a physics method (orange, right). The closer the coloured chain
stays to the black one, the better the prediction. The size of the swing is enlarged for the eye,
and this protein is a picked example.*

## The project in one minute

A protein is not a rigid object. To do its work it opens, closes, bends and twists. Programs such
as AlphaFold predict one shape of a protein. The next question is how that shape moves.

**SeaMoon** ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC7618322/),
[code](https://github.com/PhyloSofS-Team/seamoon)) is a small neural network that answers this
question from the protein's sequence alone, the string of letters that spells the protein. Its
paper reports that it predicts the motion correctly for 40% of 1,121 test proteins. A classic
physics method, which treats the protein as a set of balls joined by springs, reaches 27%.

We asked one question about that result:

> **Has the network learned how proteins move, or does it mostly recognise proteins that
> resemble the ones it was trained on?**

To find out, we trained the network 54 times under controlled changes and compared every result
on the same 1,121 test proteins. This is what we found.

1. **Most of the network's lead comes from "relatives".** A relative is a training protein that
   is similar to a test protein. Take the relatives out of training and most of the lead is gone.
2. **On equal terms, physics is ahead.** The paper scores the network more generously than the
   physics method. Scored the same way, physics does better on unfamiliar proteins.
3. **A network that works with physics depends far less on relatives.** We built a model that
   may only combine the protein's own natural motions. It does a little better than physics
   alone, and it loses much less when the relatives are removed.

## What "predicting a motion" means

<p align="center">
  <img src="figures_slides/tex/hires/s02_space.png" width="820" alt="Left: a protein with an arrow on each part showing its motion. Right: the same motion as one direction, with a cone of 50.8 degrees around it">
</p>

A motion is one small arrow for every part of the protein (left). Taken together, the arrows are
a single direction, and a prediction is another direction (right). A prediction counts as a
**success** when it lies within about 51° of the real one, the grey cone.

That may sound generous. It is not: a protein has hundreds of parts, and with that many arrows a
random guess lands almost at a right angle to the truth (89°) and never succeeds.

## Finding 1: the lead depends on relatives

<p align="center">
  <img src="figures_slides/tex/hires/s03_published_lead.png" width="400" alt="The published success rate of SeaMoon and of physics, by how similar a test protein is to the training set">
  <img src="figures_slides/tex/hires/s05_pruning_by_similarity.png" width="400" alt="SeaMoon's success rate with the full training list, after a random cut, and with the relatives removed">
</p>

**Left, the published results.** We sorted the test proteins by how similar each one is to the
closest training protein. The network (green) leads physics (orange) by 6 points on unfamiliar
proteins, and by 22 points on proteins that have a near-copy in training.

**Right, our test.** We removed every relative from the training set and trained again (dashed
line). On the most similar test proteins the success rate fell from 65% to 37%. On unfamiliar
proteins nothing changed. Removing the same amount of training data at random (grey) did little
harm, so the loss comes from the relatives and not from having less data.

In numbers: without the relatives the network loses 90 of its 442 successes. A random cut of the
same size loses 30.

<p align="center">
  <img src="figures_slides/tex/hires/s05_pruning_counts.png" width="430" alt="Successful test proteins with the full training list, after a random cut and after the relatives are removed">
</p>

## Finding 2: on equal terms, physics is ahead

The network sees only the sequence, so it cannot know which way the protein points in space. Its
score therefore turns each prediction to fit the right answer as well as possible before it is
graded. The physics method in the paper got no such help.

<p align="center">
  <img src="figures_slides/tex/hires/s09_two_scorings.png" width="820" alt="Success rates by similarity group, with both methods scored the same way">
</p>

When physics gets the same help (left panel), it succeeds on 45% of the test proteins against
the network's 40%. It is ahead on the proteins that are unlike the training set. The network is
higher only where a near-copy was in training, and there the difference is uncertain.

## Finding 3: what the network needs to work

<p align="center">
  <img src="figures_slides/tex/hires/s06_input_and_loss.png" width="760" alt="How much the success rate falls without the sequence information and without each of three features of the training rule">
</p>

We replaced the sequence information with random noise. The success rate fell by 26 points, so
the network does use what the sequence tells it. It still "succeeded" on 151 proteins, which
shows how forgiving the pass mark is.

We also switched off, one at a time, three features of the rule the network is trained with.
Each lets a prediction count when it is right except for its order, its sign or its mirror image.
Each one is worth 3 to 5 points.

## Our own model: let physics propose, let the network choose

The spring picture of a protein gives a list of its natural motions, from the easiest to the
hardest. The 20 easiest ones, mixed in the right amounts, could reproduce the real motion of 958
of the 1,121 test proteins. Nobody knows the right amounts in advance. Our model is a network
that learns to choose them.

<p align="center">
  <img src="figures_slides/tex/hires/s07_ceiling.png" width="760" alt="The number of test proteins that the best mix of the softest modes could reach, and what our model reaches">
</p>

<p align="center">
  <img src="figures_slides/tex/hires/s08_restricted_counts.png" width="400" alt="Successful test proteins for our model, for physics and for three reduced versions of the model">
  <img src="figures_slides/tex/hires/s08_dependence.png" width="400" alt="Test proteins lost without the relatives: 90 for SeaMoon and 26 for our model">
</p>

- It succeeds on **323** proteins. The best single natural motion, which is our physics
  baseline, succeeds on 289.
- The physics method of the paper is a little stronger than our baseline and succeeds on 303.
  Our model's lead of 20 proteins over it is too small to tell from chance.
- The same network without the restriction to natural motions succeeds on only 53.
- Without the relatives it loses **26** proteins, where SeaMoon loses **90**.

<p align="center">
  <img src="figures_slides/tex/anim_5SUPA_7LUVM_wide.gif" width="820" alt="A larger protein with two halves that swing: the real motion against our model and against physics">
</p>

*A larger protein with two halves that close like a hinge. Black is the real motion, blue our
model, orange physics. Of ten example proteins, this is the one our model predicts best.*

## What we do not claim

- **The gain over physics is small**: 34 proteins of 1,121 over our own physics baseline, and 20
  over the paper's, which is within the noise. The gain appears only on proteins that have
  relatives in training, and 323 is far below the 958 that the same 20 motions could reach.
- **We compare against our own rerun.** The published network gives 449 successes when we run it,
  not the 452 in the paper.
- **Each setting was trained three times.** That is a small number, and for two minor results
  the three runs disagree.
- **We changed our model once after seeing a test result.** One training run collapsed. We fixed
  the cause and trained every run of that model again.
- **The two animated proteins are picked examples.** They are not typical cases.

## What is in this repository

| Where | What |
|---|---|
| [REPRODUCE.md](REPRODUCE.md) | the technical guide: every result with the command that gives it |
| [results/FACTS.md](results/FACTS.md) | every number of the study, with its uncertainty and its source file |
| `src/`, `launchers/` | the models, the training and scoring programs, and the scripts that ran them |
| `results/` | the outcome for every test protein in every training run |
| `figures_r/`, `figures_slides/` | all figures and animations, for a page and for a slide |

## Credits

This study builds on SeaMoon by Valentin Lombard, Sergei Grudinin and Elodie Laine, and on their
public data ([Zenodo record 13833309](https://doi.org/10.5281/zenodo.13833309), CC BY 4.0). None
of their code or data is copied here; the setup scripts download it. Our own code is under the
MIT licence. See [NOTICE](NOTICE).
