# What are the lowest-energy arrangements of water molecules in isolated clusters?

Even for a given arrangement of the oxygen atoms in a water cluster, different hydrogen bond networks can be obtained by varying the orientations of the water molecules. How should the molecules be positioned and oriented so as to minimize the potential energy of the cluster?

Here, we address this question for isolated clusters of 90, 123, 293 and 600 water molecules, using the rigid TIP4P/2005 model. For each size, we optimized both the positions and the orientations of the molecules.

[OpenRSI proposal and references](PROPOSAL.md) · [Model and scoring rules](SPEC.md) · [Numerical results](records.json) · [Python code](checker)

## Results

The table reports the lowest energies we obtained for each cluster size, expressed as upper bounds. We do not know how close these values are to the corresponding global minima. The last column gives the target for each size, in kJ per mole of clusters. A structure qualifies if its energy upper bound is at or below the target.

| Water molecules | Upper bound (kJ/mol) | Target (kJ/mol) |
|---:|---:|---:|
| 90 | −4782.938589892779 | −4782.978589892780 |
| 123 | −6662.868231323194 | −6662.918231323195 |
| 293 | −16415.010634210706 | −16415.110634210707 |
| 600 | −34373.329052162594 | −34373.579052162596 |

Consider, for instance, the cluster of 600 water molecules. For this configuration, the calculated energy lies between −34373.329052162596 and −34373.329052162594 kJ/mol. To guarantee a decrease of at least 0.25 kJ/mol, the upper bound for the new configuration must therefore be at most −34373.329052162596 − 0.25 = −34373.579052162596 kJ/mol.

## What can be reproduced

For the cluster of 600 molecules, we generated a compact initial configuration and minimized its energy. The [resulting coordinates](references/free_600.json) are included so that the energy can be recalculated independently.

For the other three sizes, we used starting structures obtained elsewhere and have yet to establish whether we can redistribute the resulting coordinates. In these cases only the energy intervals and the file hashes are available. The program can still verify the calculation of all four targets and evaluate new structures for any of the four sizes.

## Checking a structure

The following commands require only Python 3.10 or later and its standard library. Run them from the directory containing `replay.py`.

```bash
python3 -IB replay.py --tests --decimal
python3 -IB checker/score.py free-600 references/free_600.json --compare
```

The first command verifies the four targets, recalculates the energy of the cluster of 600 molecules using both integer arithmetic and a separate implementation with 70 decimal digits of precision, and runs the tests. The second command compares the recalculated energy with the reference value and should return `match`.

To check a configuration of 123 water molecules stored in `candidate.json`, run

```bash
python3 -IB checker/score.py free-123 candidate.json --require-improvement
```

With this option, a qualifying result has exit code 0 and both `valid` and `improved` set to `true`. An invalid file gives exit code 1. A valid structure that misses the target gives exit code 2.
