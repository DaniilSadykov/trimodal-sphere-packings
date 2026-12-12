# Packing protocol

## Initial mixture

Let $w_L,w_M,w_F$ denote fractions of the solid volume, summing to one. The final comparison used a cubic cell with unit edge length and initial solid fraction $\phi_0=0.48$. For each seed, NumPy generated a list of coarse diameters from a normal distribution with mean 3500 nm and standard deviation 175 nm. RCPGenerator received that list, the same seed, periodic boundaries on all axes, and an initial fraction of 0.06 for its coarse-particle generation step. After packing, all coarse radii were multiplied by a common factor so their total volume equalled $w_L\phi_0$.

Medium and fine particles were inserted sequentially. The insertion code proposes uniform positions in the cube. Its mean candidate radius is the mean coarse radius of that realization multiplied by 600/3500 or 100/3500. Each candidate radius is drawn from a normal distribution with a relative standard deviation of 5%, restricted to ±20% of the mean. Positions are rejected on overlap, including overlap with periodic images. The final accepted sphere may take a class slightly over its requested volume. Multiplying all radii in that class by the cube root of the target-to-realized volume ratio corrects the overshoot.

The full map uses the same construction with an adaptive starting density for mixtures difficult to insert. [Measured initial fractions, counts and diameter means for each run](study/geometries.csv) · [Insertion implementation](study/results/global325/insert.cpp)

## Isotropic compression

Each trial requests a solid fraction. The program sets the cube edge to the cube root of solid volume divided by that fraction, retains all physical radii, and starts from the fractional coordinates of the last accepted configuration. All three size classes can move.

For a pair of radii $r_i,r_j$ with minimum-image centre distance $d$, define the overlap as $\delta=\max(0,r_i+r_j-d)$. During a relaxation update, particle $i$ receives a fraction $r_j^2/(r_i^2+r_j^2)$ of the separating displacement along the pair normal. Particle $j$ receives the remaining fraction in the opposite direction. For each particle, the sum of these corrections is divided by the greater of one and the sum of its weights. The new displacement is 0.9 times this correction plus 0.85 times its preceding displacement. The stored displacement starts at zero on each trial.

A trial is accepted when **both** conditions hold:

1. The maximum over all pairs of `overlap / (r_i + r_j)` is below `1e-4`.
2. The sum of `(r_i * r_j / (r_i + r_j)) * overlap * d` over distinct overlapping pairs, divided by three times the cell volume, is below `1e-8`. This is a dimensionless contact-pressure diagnostic.

On rejection, the next trial restarts from the last accepted coordinates. Once a rejected upper bound exists, the next target is the midpoint between the accepted and rejected fractions. The table gives absolute changes in packing fraction (0.01 corresponds to one percentage point).

| Relaxation updates per trial | Initial target or increment | Stop when the bracket width reaches | Alternative stopping condition |
|---:|---|---|---|
| 1000 | Increase by 0.035 | < 0.004 | Accepted fraction ≥ 0.87 |
| 5000 | Continue from the 1000-stage cell, increase by 0.002 | < 0.00025 | Accepted fraction ≥ 0.99 |
| 20000 | First retry the nearest higher fraction rejected at 5000, then increase by 0.001 until rejection | ≤ 0.00012500001 | Accepted fraction ≥ 0.99 |

Coordinates and radii at continuation are expressed in units of the preceding final edge length. This common change of length unit preserves both packing fraction and composition. The stored trial logs list target density, cell edge, iteration count, maximum relative overlap, normalized pressure and acceptance.
