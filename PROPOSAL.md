# [Newly posed problem] What are the lowest-energy arrangements of water molecules in isolated clusters (TIP4P/2005)?

## Field

Chemical physics, molecular clusters and global optimization

## Statement

Consider an isolated cluster of N water molecules described by the rigid TIP4P/2005 model. For N = 90, 123, 293 and 600, which positions and orientations of the water molecules minimize the total potential energy of the cluster?

We consider each value of N independently. A partial answer consists of a set of molecular positions and orientations for which the upper bound on the energy, calculated as described below, is less than or equal to the corresponding value in the table. All energies are expressed in kJ per mole of clusters.

| N | Target |
|---:|---:|
| 90 | -4782.978589892780 |
| 123 | -6662.918231323195 |
| 293 | -16415.110634210707 |
| 600 | -34373.579052162596 |

The energy of any allowed configuration provides an upper bound on the global minimum. To establish that the minimum has been reached, one would also need a matching lower bound.

We place the oxygen atom at the origin of the molecular reference frame, the two hydrogen atoms at (±0.7569503272636612, 0, 0.585882276618295) Å and the M site at (0, 0, 0.1546) Å. The charges on O, H and M are 0, +0.5564 and −1.1128, respectively, in units of the elementary charge.

We calculate the total potential energy by summing the interaction energy

$$
U_{ij} = 4\epsilon\left[\left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^{12}-\left(\frac{\sigma}{r_{\mathrm{OO}}}\right)^6\right] + k\sum_{a\in i}\sum_{b\in j}\frac{q_a q_b}{r_{ab}}
$$

over all N(N−1)/2 molecular pairs, where $r_{\mathrm{OO}}$ is the distance between the two oxygen atoms, and $r_{ab}$ is the distance between charged sites a and b on molecules i and j, respectively. Each sum runs over the two hydrogen atoms and the M site of the corresponding molecule. We use σ = 3.1589 Å, ε = 0.774907916011882 kJ/mol and k = 1389.354576 kJ Å/(mol e²), taking all the numerical constants as given, without further rounding. We include all intermolecular interactions without a cutoff and apply no periodic boundary conditions or external fields.

Each Cartesian coordinate of an oxygen atom must lie in [−1000, 1000] Å and the distance between any two oxygen atoms must be at least 2.3 Å. We impose no connectivity constraint. The oxygen coordinates, expressed in Å, and the four components of the orientation quaternion must be integer multiples of 10⁻¹⁰. The scalar component comes first and the quaternion norm must differ from unity by at most 10⁻⁸. After normalizing the quaternion, apply the corresponding active right-handed rotation to the sites in the molecular frame and translate them by the oxygen position.

## Best known result

For each value of N, we report the lowest upper bound we obtained for the potential energy, together with the minimum reduction in energy required for an improvement to count. Both quantities are expressed in kJ per mole of clusters. We do not know how far the energies of these structures are from the respective global minima.

| N | Upper bound | Minimum reduction |
|---:|---:|---:|
| 90 | -4782.938589892779 | 0.04 |
| 123 | -6662.868231323194 | 0.05 |
| 293 | -16415.010634210706 | 0.10 |
| 600 | -34373.329052162594 | 0.25 |

To exclude small energy changes due to further local minimization, we set the target for each size by subtracting the minimum reduction from the lower limit of the energy interval calculated for our structure. We provide the coordinates of the cluster of 600 molecules. For the other three sizes we used starting structures obtained elsewhere and have yet to establish whether we can redistribute the resulting coordinates.

## What has been tried

In addition to local energy minimization, we tried rotating groups of molecules, displacing molecules at the surface of the cluster and removing individual water molecules before reinserting them at different positions.

In the last set of calculations, we performed three runs of 6,000 attempted moves each, starting from the same configuration for a given N. In the case of 293 water molecules, all three runs resulted in a decrease in potential energy, by 4.80, 5.88 and 7.24 kJ/mol, respectively, whereas for 600 molecules only one of the three runs led to a decrease (0.66 kJ/mol). For 90 and 123 molecules we observed no further decrease. We further minimized the energy of the best configurations obtained in these runs to determine the reference values reported above. Since different initial configurations led to different local minima, these calculations alone cannot establish which structure minimizes the energy globally.

## Why it matters

In the case of water, different hydrogen bond networks can be obtained even for a given arrangement of the oxygen atoms. We are interested in how efficiently the positions and orientations of the molecules can be optimized simultaneously as the size of the cluster increases. We chose the three sizes considered by Buch et al. for the original TIP4P model (123, 293 and 600 molecules) and included a smaller cluster of 90 molecules to reduce the computational cost of testing new methods.

## How an answer can be checked

The input is an ASCII JSON file of at most 2,000,000 bytes containing an array of N rows, one per molecule. Each row contains seven integers `[Ox, Oy, Oz, qw, qx, qy, qz]`, which the Python program divides by 10¹⁰ to obtain the oxygen position and the quaternion. The program checks the geometrical constraints and calculates an interval containing the potential energy of the submitted configuration using integer arithmetic, without any further minimization. The upper limit of this interval, rounded upwards to 12 decimal places, is compared with the target for the corresponding value of N.

## Sources

- Abascal and Vega (2005). TIP4P/2005 model. https://doi.org/10.1063/1.2121687
- Buch et al. (2004). See Figure 1 and Section 2 for the clusters of 123, 293 and 600 molecules studied with TIP4P. https://doi.org/10.1080/01442350412331316124
- Kazachenko and Thakkar (2013). Calculations for clusters of up to 55 molecules (abstract). https://doi.org/10.1063/1.4804399
- Lanza (2023). We used a structure from the supplementary material to start the 123-molecule calculation and removed molecules from it to obtain a starting structure for 90. https://doi.org/10.1039/D2CP05195H

## Tools used

We used Python, C++, NumPy and SciPy for the calculations, with assistance from OpenAI ChatGPT/Codex in optimizing the structures, verifying the energies and drafting the proposal.
