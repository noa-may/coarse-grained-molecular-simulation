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



#### Debye Huckel potential and force

The Debye Huckel potential models electrostatic interactions between charged beads. Equation 4 of the CALVADOS paper truncates and shifts the potential at $r_{c,\mathrm{DH}} = 4.0$ nm:

$$u_{\mathrm{DH}}(r) = \begin{cases}
\displaystyle \frac{Z_i Z_j e^2}{4\pi\epsilon_0\epsilon_r}
\left[\frac{e^{-r/D}}{r} - \frac{e^{-r_{c,\mathrm{DH}}/D}}{r_{c,\mathrm{DH}}}\right]
& r \leq r_{c,\mathrm{DH}} \\
0 & r > r_{c,\mathrm{DH}}
\end{cases}$$

The radial force is the negative derivative of the potential:

$$F_{\mathrm{DH}}(r) = -\frac{du_{\mathrm{DH}}}{dr} = \begin{cases}
\displaystyle \frac{Z_i Z_j e^2}{4\pi\epsilon_0\epsilon_r}
e^{-r/D}\left(\frac{1}{r^2} + \frac{1}{Dr}\right)
& r \leq r_{c,\mathrm{DH}} \\
0 & r > r_{c,\mathrm{DH}}
\end{cases}$$

$Z_i$ and $Z_j$ are the bead charge numbers, $e$ is the elementary charge, $\epsilon_0$ is the vacuum permittivity, and $\epsilon_r$ is the relative dielectric constant. $D = \sqrt{1/8\pi B I}$ is the Debye length, $B = e^2/(4\pi\epsilon_0\epsilon_r k_B T)$ is the Bjerrum length and $I$ is ionic strength (mol/L) expressed as a number density. 

For the force on bead $j$, it is multipled by the minimum-image unit vector pointing from bead $i$ to bead $j$; the force on bead $i$ is opposite. The constant shift makes the energy zero at the cutoff but doesn't make the force continuous there. Energy is expressed in kJ/mol, distance in nm, and force in kJ/mol/nm.

Forces accumulate on residues. Overlapping charged pairs are rejected because the potential is singular; pairs with a neutral bead have zero interaction even at zero separation.

#### Velocity Verlet Integrator

The CALVADOS package used the Langevin integrator to incorporate temperature and friction. But we wanted to compare their integrator with the standard velocity verlet integrator which is typically used for molecular dynamics.

The half step velocity is defined as:

$\mathbf{v}\left(t+\frac{\Delta t}{2}\right)
=\mathbf{v}(t)+\frac{\Delta t}{2}\mathbf{a}(t)$

This is then used to calculate the new position of the molecule:

$$\mathbf{r}(t+\Delta t)
=\mathbf{r}(t)+\Delta t\,\mathbf{v}\left(t+\frac{\Delta t}{2}\right)$$

Acceleration is a function of Force:

$$\mathbf{a}(\mathbf{F})=\frac{\mathbf{F}}{m}$$

While Force is a function of position: 

$$\mathbf{F}(\mathbf{r})=-\nabla_{\mathbf{r}}U(\mathbf{r})$$

$$\mathbf{F}_i(\mathbf{r})=
-\nabla_{\mathbf{r}_i}
\left[
U_{\mathrm{bond}}(\mathbf{r})
+U_{\mathrm{AH}}(\mathbf{r})
+U_{\mathrm{DH}}(\mathbf{r})
\right]$$

Therefore updating the positions updates the potential energy, which updates the force, which updates the acceleration:

$$\mathbf{a}(t+\Delta t)=\frac{\mathbf{F}(t+\Delta t)}{m}$$

Lastly, we can update the velocity using the new acceleration:

$$\mathbf{v}(t+\Delta t)
=\mathbf{v}\left(t+\frac{\Delta t}{2}\right)
+\frac{\Delta t}{2}\mathbf{a}(t+\Delta t)$$

The loop is position -> force -> acceleration -> velocity -> position -> repeat.

#### Langevin Integrator

The Langevin integrator is another numerical integration method for 
simulating molecular dynamics. The difference is that it includes 
temperature and friction in its calculation to model the interactions 
between a particle and its thermal environment.

This is done by introducing random thermal noise, which represents 
random collisions between solvent molecules and the particle. This is 
achieved using a random number generator (uniform distribution) to 
sample values from a normal distribution, producing Gaussian-distributed 
random thermal forces.

While velocity Verlet numerically integrates Newton's equation of motion:

$$
m_i \frac{d\mathbf{v}_i}{dt} = \mathbf{F}_i(\mathbf{r})
$$

The Langevin integrator works on the Langevin equation:

```math
m_i \frac{d\mathbf{v}_i}{dt}
=
\underbrace{\mathbf{F}_i(\mathbf{r})}_{\text{Deterministic force}}
-
\underbrace{\gamma m_i \mathbf{v}_i}_{\text{Friction}}
+
\underbrace{\mathbf{R}_i(t)}_{\text{Random thermal force}}
```

where $i$ is the particle of interest, $\gamma$ is the friction 
coefficient (inverse time), $m_i$ is the particle mass, 
$\mathbf{R}_i(t)$ is the stochastic thermal force, and $t$ is the 
current simulation time.
