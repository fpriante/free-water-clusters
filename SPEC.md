# Scoring a TIP4P/2005 water cluster

For a given number N of rigid, neutral water molecules in vacuum, we minimize the total intermolecular potential energy with respect to the positions and orientations of the molecules. Each configuration is evaluated separately, and the minimum decrease in energy required to improve on our reference value depends on N.

| Name | Molecules | Minimum improvement (kJ per mole of clusters) |
|---|---:|---:|
| free-90 | 90 | 0.04 |
| free-123 | 123 | 0.05 |
| free-293 | 293 | 0.10 |
| free-600 | 600 | 0.25 |

The [reference energies and targets](records.json) are fixed for this version. Although we provide coordinates only for the cluster of 600 molecules, the program can evaluate new configurations at all four sizes.

## Input

For example, to calculate the energy of a cluster of 123 water molecules, run the following command from the directory containing `replay.py`. The program requires only Python 3.10 or later and its standard library.

```bash
python3 -I checker/score.py free-123 candidate.json --compare
```

The file must be an ASCII JSON array of N rows, at most 2,000,000 bytes in total. Each row represents one molecule and contains exactly seven integers.

```
[Ox, Oy, Oz, qw, qx, qy, qz]
```

Divide all seven entries by 10¹⁰. The first three give the oxygen position in Å. Each component must lie in [−1000, 1000]. The last four give the orientation quaternion, with the scalar component first. Its norm must lie in [1−10⁻⁸, 1+10⁻⁸]. Normalize it, apply the corresponding active right-handed rotation to the sites below and translate them by the oxygen position.

The distance between any two oxygen atoms must be at least 2.3 Å. We impose no constraints on symmetry, dipole moment, coordination or connectivity, i.e., we also allow disconnected clusters.

In the absence of a minimum distance constraint, a hydrogen atom could approach the M site of a different molecule arbitrarily closely while the two oxygen atoms remain a finite distance apart. The electrostatic energy would then tend to minus infinity. Since each charged site lies less than 0.958 Å from the corresponding oxygen atom, the constraint above ensures that the distance between any two sites belonging to different molecules exceeds 2.3 − 2 × 0.958 = 0.384 Å. The energy is thus finite for every allowed configuration, and the discretization and bounds on the input variables yield a finite set of configurations.

## Energy

Use the constants below exactly as given. Rounding them or using a different unit conversion can change the last digits of the energy.

| Site | Position in the molecular frame (Å) | Charge (e) |
|---|---|---:|
| O | (0, 0, 0) | 0 |
| H1 | (0.7569503272636612, 0, 0.585882276618295) | 0.5564 |
| H2 | (−0.7569503272636612, 0, 0.585882276618295) | 0.5564 |
| M | (0, 0, 0.1546) | −1.1128 |

We calculate the total potential energy by summing the interaction energy

$$
U_{ij} = 4\epsilon\left[\left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^{12}-\left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^6\right] + k\sum_{a\in i}\sum_{b\in j}\frac{q_a q_b}{r_{ab}}
$$

over all N(N−1)/2 pairs of molecules. Here, $r_{\mathrm{OO}}$ is the distance between the oxygen atoms, the indices a and b run over H1, H2 and M on molecules i and j, respectively, and $r_{ab}$ is the distance between sites a and b. The parameters are σ = 3.1589 Å, ε = 0.774907916011882 kJ/mol and k = 1389.354576 kJ Å/(mol e²).

We take the energy of N noninteracting molecules as zero and include no intramolecular terms, cutoffs, periodic replicas, external fields or long-range corrections. The energy is calculated for the configuration as submitted, without any further minimization or requirement that the gradient vanish.

## How the checker bounds the energy

For a given configuration, the program returns an interval [L, U] containing its potential energy in kJ per mole of clusters. We use U as the score and seek to minimize it. Since the global minimum cannot exceed the energy of any allowed configuration, U is also an upper bound on the global minimum, whereas L bounds the energy of the submitted configuration alone.

The oxygen coordinates are represented exactly on an internal grid with a spacing of 10⁻³² Å. The program uses the exact squared distances between oxygen atoms both to check the 2.3 Å constraint and to evaluate the Lennard-Jones terms, which are rational.

The entries of the rotation matrix can be written as integer numerators divided by the squared norm of the original integer quaternion. The checker rounds each component of each rotated charge position down once. When we subtract two such coordinates, the rounding errors differ by less than one grid unit per axis. The error in the displacement vector therefore has norm less than √3 units.

Taking the integer square root rounds the distance down by less than one additional unit. If the result is d, the true distance lies in [d−2, d+3] grid units. For charges of the same sign the smaller distance gives the larger energy. For opposite signs the larger distance gives the larger energy.

The checker rounds each interaction term outwards to multiples of 10⁻¹⁸ kJ/mol and adds the bounds using integer arithmetic. It rounds the final lower limit down and the upper limit up to 12 decimal places.

## Comparison

Let [L₀, U₀] be the reference interval. The reduction in energy lies between L₀−U and U₀−L. The checker applies the following rules in order.

1. If the entire interval of possible reductions lies within ±0.001 kJ/mol, report `match`.
2. If L₀−U is positive, report `improved` when it reaches the minimum improvement for this size, and `below_margin` otherwise.
3. If U₀−L is negative, report `worse`.
4. In all other cases, report `unresolved`.

The checker reports both energy limits and the score even for a match. The margins determine which improvements count. They do not estimate the accuracy of the water model or the numerical calculation. Several small improvements can add up because every comparison uses the same reference.

## Exit codes

With no option or with `--compare`, the checker returns 0 for a valid structure and 1 for an invalid file. With `--require-improvement`, a valid structure returns 0 if it qualifies and 2 otherwise. Incorrect command-line arguments can also give 2. For automated checks, require exit code 0 and both `valid` and `improved` equal to `true` in the JSON output.
