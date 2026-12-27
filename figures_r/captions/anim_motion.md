# anim_motion (two animations: anim_5SUPA_7LUVM and anim_4C8VA_4C8WI)

## Caption, 5SUPA_7LUVM

**A real move of a protein, and two predictions of it (5SUPA_7LUVM, 374 residues).**
The Cα trace of the protein swings along the real, measured move (thin, dark). On top of it, on the same scale, it swings along the move that our restricted model predicts (upper, thick blue) and along the best of the three softest elastic modes, "physics" (lower, thick orange). The thin grey lines join some residues to the place where the real move takes them.
Our model reads the sequence embedding and the start structure. The physics reads the start structure only. Neither sees the goal structure, which is used only to grade them.
The size of the swing is a display choice, and all three moves are drawn at the same size, because only the direction of a move is scored. The swing is not the route between the two states: that route is not measured.
On this protein the error of our model is 0.34 and the error of the physics is 0.59 against the same real move; 0 is a perfect direction, and a prediction succeeds below 0.6. This is the protein, of the ten that SeaMoon bundles, that our model predicts best, so it is not a typical case. Over all 1,121 test proteins the physics succeeds on 289 and our model on 323 (mean of three training runs).

## Caption, 4C8VA_4C8WI

**The same on a smaller protein that is easier to follow by eye (4C8VA_4C8WI, 104 residues).**
The panels, the lines and the inputs of the three moves are as in the animation of 5SUPA_7LUVM: our model reads the sequence embedding and the start structure, the physics reads the start structure only, and neither sees the goal structure. The size of the swing is a display choice, and all three moves are drawn at the same size.
Against the same real move, the error of our model is 0.39 and the error of the physics is 0.62; a prediction succeeds below 0.6. The score of a protein, however, takes the best match of three predictions with three measured moves. On this protein the physics matches another of these pairs as well as our model does (both best errors are 0.39), so our model is closer on the move shown but not better on the protein. Over all 1,121 test proteins the physics succeeds on 289 and our model on 323 (mean of three training runs).

## Reading notes for both

The camera turns 14° to each side, so that the depth of the chain can be seen, and parts that lie further back are paler. In 5SUPA_7LUVM the chain has one gap, because residues are missing from the data there.

## Alternative text

- **5SUPA_7LUVM:** An animation of a protein chain with two domains that swing apart and together. The chain moved by our model stays closer to the really moving chain than the chain moved by physics does.
- **4C8VA_4C8WI:** The same animation for a small, elongated protein of 104 residues. The chain moved by our model again stays closer to the really moving chain than the chain moved by physics does.
