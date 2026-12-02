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

Instead of explicitly simulating thousands of water molecules to act on our residues, we approximate the effects using friction and random thermal force. 

The deterministic force above is the summation of forces calculated by our program, Ashbaugh-Hatch, Debye-Huckel, and harmonic bond forces. The friction force comes from the mass of the particle and its current velocity, with a friction coefficient that is decided by the user, and can be changed. Although, a hypothetical friction coefficient can be determined by Stokes' law, we will not be implementing that in the program currently. This has been chosen so we can update the friction coefficient as a simulation parameter if necessary, and may have potential future applications as a deep learning parameter.

The random thermal forces come from random collisions with solvent particles, which transfers energy in the crash. See equation below:

```math
\mathbf{R}_i =
\underbrace{\sqrt{\frac{2\gamma m_i k_B T}{\Delta t}}}_{\text{Force scaling factor}}
\underbrace{\boldsymbol{\xi}_i}_{\text{Random vector}}
```

where:

- $\gamma$ is the friction coefficient.
- $m_i$ is the mass of particle $i$.
- $k_B$ is the Boltzmann constant.
- $T$ is the target simulation temperature.
- $\Delta t$ is the integration time step.
- $\boldsymbol{\xi}_i$ is a dimensionless random vector.

The random vector determines the direction and relative magnitude 
of the random thermal force. It consists of three independently 
sampled values, one for each Cartesian direction:

```math
\boldsymbol{\xi}_i =
\begin{bmatrix}
\xi_{i,x} \\
\xi_{i,y} \\
\xi_{i,z}
\end{bmatrix}
```

Each component is sampled from a standard normal (Gaussian) 
distribution with a mean of 0 and a standard deviation of 1:

```math
\xi_{i,\alpha} \sim \mathcal{N}(0,1),
\quad \alpha \in \{x,y,z\}
```

Although the Gaussian distribution has no explicit upper or lower 
bounds, approximately 99.73% of sampled values fall between -3 and +3.

The random vector is then multiplied by the physical force scaling 
factor to obtain the random thermal force:

```math
\mathbf{R}_i =
\sqrt{\frac{2\gamma m_i k_B T}{\Delta t}}
\begin{bmatrix}
\xi_{i,x} \\
\xi_{i,y} \\
\xi_{i,z}
\end{bmatrix}
```

A new random vector is generated for every particle at every time 
step to simulate the constantly changing thermal environment.

Looking at the numerator, several phsyical properties are captured here. Higher temperature creates stronger thermal fluctuations, higher friction creates more thermal fluctuations, and higher mass can create larger random forces.

Integration Resources for Langevin (https://docs.openmm.org/latest/userguide/theory/04_integrators.html)

# Ornstein-Uhlenbeck Update Equation
In the next part, we will use the BOAOB integration scheme, this requires that we first define the Ornstein-Uhlenbeck equation, which is the "O" in BOAOB.

The Ornstein-Uhlenbeck Update equation is used for the new velocity of a particle.

The frictional and stochastic contributions to the Langevin equation 
can be integrated analytically over a timestep $\Delta t$. 
This produces the following velocity update:

$$
\boxed{\mathbf{v}_i^{\text{new}} = c\mathbf{v}_i^{\text{old}} + \sigma_i\mathbf{R}_i}
$$

where the damping coefficient is

$$
c = e^{-\gamma\Delta t}
$$

and the thermal noise amplitude is

$$
\sigma_i =
\sqrt{\frac{k_B T}{m_i}(1-c^2)}
$$

Substituting these expressions gives the complete thermostat equation:

$$
\boxed{\mathbf{v}_i^{\text{new}} = e^{-\gamma\Delta t}\mathbf{v}_i^{\text{old}} + \sqrt{\frac{k_B T}{m_i}\left(1-e^{-2\gamma\Delta t}\right)}\mathbf{R}_i}
$$


### BAOAB Langevin Integration Scheme

To incorporate the deterministic forces, friction, and random thermal 
fluctuations into our integration step, we will be using the BAOAB 
integration scheme. This is a numerical algorithm for evaluating the integration of the Langevin equation defined above. 

This method separates the Langevin equation into 
three different operations:

- **B:** Updating the velocity based on deterministic forces (first term in Langevin).
- **A:** Updating the position based on the current velocity.
- **O:** Updating the velocity based on friction and random thermal
  fluctuations using the Ornstein-Uhlenbeck equation described above (second term in Langevin).

Instead of calculating all three contributions to the Langevin equation 
at once, we perform these operations separately in a specific order, suffixed with B.A.O.A.B.

The BAOAB integration scheme consists of five steps:

#### Step 1: B (Half-step velocity update)

Similar to our velocity Verlet integrator, we first update the velocity 
of the particle over half of the integration time step using the 
**deterministic forces** acting on the particle.

```math
\mathbf{v}_i^{(1)}
=
\mathbf{v}_i(t)
+
\frac{\Delta t}{2m_i}\mathbf{F}_i(\mathbf{r}(t))
```

#### Step 2: A (Half-step position update)

Using the new velocity calculated above, we update the position of 
the particle over half of the integration time step.

```math
\mathbf{r}_i^{(1)}
=
\mathbf{r}_i(t)
+
\frac{\Delta t}{2}\mathbf{v}_i^{(1)}
```

#### Step 3: O (Ornstein-Uhlenbeck thermostat update)

At this point, we introduce the effects of the solvent on our particles. 
The velocity of each particle is updated based on its current velocity, 
the friction coefficient, the target simulation temperature, and a 
randomly generated vector. This is now updating the velocity of the particle using the **random thermal forces** in the Langevin equation.

```math
\mathbf{v}_i^{(2)}
=
e^{-\gamma\Delta t}\mathbf{v}_i^{(1)}
+
\sqrt{
    \frac{k_B T}{m_i}
    \left(1-e^{-2\gamma\Delta t}\right)
}
\boldsymbol{\xi}_i
```

Unlike the previous two steps, the thermostat is applied over the 
entire integration time step.

The friction term reduces the velocity of the particle, while the 
random thermal term can increase or decrease the velocity depending 
on the randomly sampled values. Together, these terms allow the 
system to exchange energy with its surrounding thermal environment.

Since both friction and random thermal fluctuations are accounted 
for in this equation, we do not need to explicitly calculate and add 
these forces to our deterministic force calculations.

#### Step 4: A (Second half-step position update)

Now that the velocity of the particle has been updated by the 
thermostat, we use this new velocity to update the position of 
the particle over the remaining half of the integration time step.

```math
\mathbf{r}_i(t+\Delta t)
=
\mathbf{r}_i^{(1)}
+
\frac{\Delta t}{2}\mathbf{v}_i^{(2)}
```

Once the positions of our particles have been updated, we apply 
periodic boundary conditions to ensure that the particles remain 
within our simulation box.

#### Step 5: B (Second half-step velocity update)

Since the positions of our particles have changed, the deterministic 
forces acting on our particles have also potentially changed. We 
therefore need to recalculate the Ashbaugh-Hatch, Debye-Huckel, 
and harmonic bond forces using the new positions of all particles.

```math
\mathbf{F}_i(t+\Delta t)
=
\mathbf{F}_i(\mathbf{r}(t+\Delta t))
```

This completes one full integration time step of the BAOAB 
Langevin integrator. The newly calculated positions, velocities,
and deterministic forces become the starting values for the next
iteration.

The integration loop then returns to Step 1 (B), where we perform
the first half-step velocity update using the deterministic forces
calculated at the end of the previous iteration.

This process is repeated for every time step of the simulation,
with a new random thermal vector generated for each particle
during the Ornstein-Uhlenbeck update.

One benefit of using the BAOAB integration scheme is that if we set 
our friction coefficient to zero, both the frictional and stochastic 
contributions disappear, and the integration scheme reduces to 
our velocity Verlet integrator. This will also allow us to test 
our Langevin integrator against our existing velocity Verlet 
implementation.

[Leimkuhler and Matthews (2013): Robust and efficient configurational molecular sampling via Langevin dynamics](https://doi.org/10.1063/1.4802990)

[BAOAB Integrator - SciencePedia](https://www.bohrium.com/en/sciencepedia/feynman/keyword/baoab_integrator)

[BAOAB Integrator vs LangevinIntegrator](https://github.com/openmm/openmm/issues/2396)

# Center of Mass Distance
This is the distance of the center of each protein from the other, given the mass of each protein.



# Radial Distance
