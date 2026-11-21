#### Ashbaugh-Hatch potential 

The Ashbaugh-Hatch potential is a modified Lennard-Jones potential used for modeling hydrophobic interactions between protein beads:

$$u_{AH}(r_{ij}) = \begin{cases}
4\varepsilon \left[ \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} - \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{6} \right] - \lambda_{ij} u_{LJ}(r_c) + \varepsilon(1-\lambda_{ij}) & r_{ij} < 2^{1/6}\sigma_{ij} \\
\lambda_{ij} \left[ u_{LJ}(r_{ij}) - u_{LJ}(r_c) \right] & 2^{1/6}\sigma_{ij} \leq r_{ij} \leq r_c \\
0 & r_{ij} > r_c
\end{cases}$$

where:
- $r_{ij}$ is the distance between beads $i$ and $j$
- $\sigma_{ij} = \frac{1}{2}(\sigma_i + \sigma_j)$ is the combined bead diameter
- $\lambda_{ij} = \frac{1}{2}(\lambda_i + \lambda_j)$ is the combined stickiness parameter (hydrophobicity)
- $\varepsilon = 0.8368$ kJ/mol is the energy scale
- $r_c = 2.0$ nm is the cutoff distance
- $u_{LJ}(r) = 4\varepsilon[(\sigma/r)^{12} - (\sigma/r)^6]$ is the standard Lennard-Jones potential

The parameter $\lambda$ controls the hydrophobic interactions: $\lambda = 1$ for fully attractive interactions, $\lambda = 0$ for purely repulsive interactions.


#### Periodic boundary conditions function

Periodic boundary conditions are enforced in CALVADOS using the OpenMM framework. 

$$\vec{r}_{ij}^{PBC} = \vec{r}_j - \vec{r}_i - \vec{L} \cdot \text{nint}\left(\frac{\vec{r}_j - \vec{r}_i}{\vec{L}}\right)$$

where:
- $\vec{r}_i$ and $\vec{r}_j$ are the positions of particles $i$ and $j$
- $\vec{L}$ is the box length vector (for cubic boxes: $\vec{L} = [L_x, L_y, L_z]$)
- $\text{nint}(\cdot)$ is the nearest-integer function


#### Minimum image function

The minimum image convention calculates the shortest distance between two particles considering periodic boundary conditions:

$$r_{ij}^{min} = \left| \vec{r}_j - \vec{r}_i - \vec{L} \cdot \text{nint}\left(\frac{\vec{r}_j - \vec{r}_i}{\vec{L}}\right) \right|$$

This computes the distance by:
1. Calculating the raw separation vector $\vec{r}_{ij} = \vec{r}_j - \vec{r}_i$
2. Applying periodic boundary conditions by wrapping the separation back to the primary simulation cell
3. Computing the magnitude of the wrapped vector

The minimum image convention ensures that only the shortest distance between periodic images is used in potential energy calculations. 