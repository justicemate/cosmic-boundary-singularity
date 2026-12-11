# The Cosmic Boundary Singularity Hypothesis: Dark Energy from the Light Cone of a Future Singularity

@Eli Afram · Dec 11, 2026

Independent researcher

## Abstract

The Cosmic Boundary Singularity (CBS) hypothesis holds that the universe ends in a singularity, that the light cone of that ending, the future event horizon, is the boundary every observer sees, and that the energy of this boundary is the dark energy. We let the boundary's energy density scale as ρ\_b ∝ L^(Δ−2), where L is the horizon radius; Δ = 0 is holographic dark energy and Δ = 2 a cosmological constant. For Δ > 2 dark energy crosses w = −1 at the moment the horizon begins to close, in the direction DESI reports, and the horizon then closes in finite time. For 2 < Δ < 3 the ending is a sudden singularity of infinite curvature, the only such ending in this family that current data favour over ΛCDM.

A horizon that behaves as a two-dimensional quantum-gravity surface carrying one free field gives Δ = 2√2 ≈ 2.83, a value identified after the fits. Fitted to DESI DR2 BAO, Planck CMB distance priors and three supernova samples, it improves on ΛCDM by Δχ² = −6.3 to −9.4 (about 2.8σ with DES-Dovekie, from 3,600 simulations), and predicts w₀ = −0.88 ± 0.03, w\_a = −0.38 ± 0.04 and an infinite-curvature ending 13 to 18 billion years from now. With Δ free the fit matches w₀w\_a at Δ = 3.4 to 4.3, where the curvature stays finite. The horizon solutions are self-consistent, and growth of structure stays within 1% of ΛCDM. If Δ is near its present best fit, distance errors about half today's would disfavour the infinite-curvature ending at about 2σ.

## 1. Introduction

The CBS hypothesis holds that the universe is bounded by a singularity of infinite curvature, and that this boundary causes the dark energy effect. This paper states the hypothesis in a form general relativity allows, solves it, fits it to data and tests it. In that form it has three parts: the universe ends in a singularity at a finite time; every observer's boundary today, the future event horizon, is the past light cone of that ending; and the energy of that boundary is the dark energy.

Two observations motivate it. Quantum field theory with a Planck-scale cutoff predicts a vacuum energy about 10¹²³ times the observed dark energy density \[1\], so an energy tied to the size of the universe deserves attention. And DESI's second data release prefers dark energy that evolves, at 2.8σ to 4.2σ depending on the supernova sample \[9\]. The preferred history has w below −1 in the past and above −1 today. A single canonical scalar field cannot cross w = −1 \[38\], so such a crossing, if real, needs a different kind of dark energy.

The CBS hypothesis gives one. Its boundary energy crosses w = −1 at the moment the event horizon stops growing and begins to close, and only in the direction DESI reports. The paper proceeds as follows:

1. Section 2 shows that a literal edge of space cannot drive cosmic expansion, and Section 3 identifies the boundary every observer shares: the future event horizon.
2. Section 4 derives the energy such a boundary can carry. Section 5 generalises it, solves the cosmology, derives the turnaround and the singular ending, and shows that the horizon is the light cone of that ending.
3. Section 6 fits the model to DESI DR2 BAO, CMB distance priors and three supernova samples, and tests whether the result could be a fluke.
4. Section 7 asks what physics could set the exponent, and finds a candidate that predicts an infinite-curvature ending. Sections 8 to 10 give the observational status, the predictions and the open problems.

The model belongs to the holographic dark energy family \[2, 3, 14\]. Its power-law boundary energy on the event horizon is Tsallis holographic dark energy \[42, 43\], equivalent to Barrow's fractal horizon \[12, 13, 23\], and crossings of w = −1 have already been noted in it \[42\]. It also sits in a wider line of work in which the horizon drives cosmic expansion \[33, 34\]. The CBS hypothesis adds a physical reading of the boundary and five results: the identification of the horizon as the light cone of the final singularity, which makes that singularity the source of the boundary's size; fits over the exponent range Δ > 2, which recent DESI fits of this family exclude through their priors \[18, 44, 45\]; the identification of the crossing with the horizon's turnaround, with its direction set by the sign of Δ − 2; the finding that, within this family, the only infinite-curvature endings favoured over ΛCDM lie at 2 < Δ < 3; and a candidate microscopic origin for an exponent in that range (Section 7).

## 2. Geometry of a bounded universe

A literal spatial edge cannot be the source of dark energy in general relativity. Three results establish this.

### 2.1 An apparent edge that is not an edge

Consider a universe described by the metric

```latex
ds^2 = -c^2\,dt^2 + a(t)^2\left[\frac{dr^2}{1 - r^2/R_c^2} + r^2\,d\Omega^2\right], \qquad 0 \le r < R_c
```

Substituting r = R\_c sin χ turns the spatial part into R\_c²(dχ² + sin²χ dΩ²), the metric of a round 3-sphere. The surface r = R\_c is that sphere's equator, χ = π/2, and the coordinate r covers only one hemisphere. The divergence of g\_rr there is a coordinate artefact, like the apparent edge of a map.

A symbolic calculation confirms this. In units with c = 1 the Kretschmann invariant is

```latex
K = R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma} = 12\left[\left(\frac{\ddot a}{a}\right)^2 + \left(\frac{\dot a^2}{a^2} + \frac{1}{a^2R_c^2}\right)^2\right]
```

K does not depend on r and stays finite at r = R\_c. The metric is the closed Friedmann–Lemaître–Robertson–Walker (FLRW) universe with curvature radius R\_c, and its field equations are the standard ones with k = +1.

### 2.2 A genuine singular edge does not push

For curvature to diverge at a boundary, Einstein's equations require the density, the pressure or the Weyl curvature to diverge there. The boundary must then be a singular shell of matter or tension.

For a spherically symmetric universe, the generalised Birkhoff theorem fixes what such a shell can do to its interior. In the Lemaître–Tolman–Bondi solution for dust \[15\], each comoving shell r obeys

```latex
\dot R(t,r)^2 = \frac{2GM(r)}{R(t,r)} + 2E(r)
```

Here R(t, r) is the shell's areal radius, M(r) the mass inside it and E(r) its energy per unit mass. Matter at larger radius, including any boundary, does not appear. The only imprint of an exterior shell on its interior is a constant rescaling of interior clock rates, a uniform time dilation that interior observers cannot detect. The argument assumes spherical symmetry, pressureless matter and no shell crossing, so it rules out the simplest bounded models rather than every conceivable edge.

### 2.3 An edge at finite distance defines a centre

A boundary at finite distance singles out a centre. An observer away from the centre would see the boundary closer in one direction, which produces a dipole in the cosmic microwave background (CMB) and in supernova distances. Inhomogeneous models of this kind need the observer within a small fraction of the structure's radius from its centre \[4\]. Moving the boundary far beyond the horizon removes the anisotropy, but by Section 2.2 it also removes any effect on our expansion.

Together these results rule out the literal-edge reading. The rest of the paper uses the one kind of boundary that surrounds every observer equally: the causal boundary.

## 3. The CBS as a causal boundary

Every observer in an expanding universe is enclosed by two boundaries of spacetime, both spheres centred on that observer. A boundary of this kind keeps the cosmological principle: it exists for everyone, and no location is special.

- **The past boundary** is the initial singularity, seen along the past light cone. Every line of sight ends at the Big Bang, where curvature is infinite. In standard cosmology its present proper distance, the particle horizon, is about 46 billion light-years.
- **The future boundary** is the event horizon: the surface beyond which signals sent today will never reach us. Its proper radius is given below. In the best-fitting model of Section 6 it is about 3.1 Gpc (10 billion light-years) today, and already shrinking.

```latex
L(t) = a(t)\int_t^{\infty}\frac{c\,dt'}{a(t')}
```

For a cosmological constant the link between the boundary and dark energy is exact. De Sitter space gives every observer an event horizon of fixed radius L, and the vacuum energy is set by it through Λ = 3/L².

Neither horizon is a curvature singularity today, but each is tied to one. The past boundary is the light cone of the initial singularity. Section 5 shows that, for the boundary energy derived in Section 4, the future boundary is the light cone of a final one: the event horizon shrinks to zero size in finite time, spacetime ends there, and for 2 < Δ < 3 the curvature diverges. The Cosmic Boundary Singularity is this final singularity together with the causal boundary it casts back on every observer. Only the future boundary drives acceleration (Section 5.3).

## 4. Boundary energy

A boundary of radius L can hold at most the energy of a black hole of the same size, and that bound reproduces the observed dark energy density. The table compares it with two other estimates: the Planck-scale vacuum energy and the Casimir energy of a region of size L.

| Estimate | Mass density formula | Value for L = c/H₀ | Ratio to observed |
| --- | --- | --- | --- |
| Planck-scale vacuum (quantum field theory cutoff) | c⁵/(ħG²) | 5.2 × 10⁹⁶ kg/m³ | 10¹²³ |
| Boundary bound (this paper, β = 1) | 3c²/(8πG L²) | 8.5 × 10⁻²⁷ kg/m³ | 1.5 |
| Casimir energy of a region of size L | ħ/(c L⁴) | 9.9 × 10⁻¹⁴⁸ kg/m³ | 10⁻¹²¹ |

Observed dark energy density: 5.8 × 10⁻²⁷ kg/m³, for Ω\_Λ = 0.685 and H₀ = 67.4 km/s/Mpc, so c/H₀ = 1.37 × 10²⁶ m. Up to the factor 3/(8π), the boundary value is the geometric mean of the other two, so on a logarithmic scale it sits halfway between them.

### 4.1 The black-hole bound

Cohen, Kaplan and Nelson argued that a region of size L cannot hold more energy than a black hole of that size without collapsing \[2\]. A mass M has Schwarzschild radius 2GM/c², so the bound reads

```latex
\frac{4\pi}{3}L^3\rho\,c^2 \;\le\; \frac{c^4L}{2G} \qquad\Longrightarrow\qquad \rho_b = \frac{3\beta^2c^2}{8\pi G L^2}, \quad \beta \le 1
```

The constant β measures how close the boundary comes to saturating the bound. The literature writes this constant as c; this paper uses β to avoid confusion with the speed of light.

### 4.2 The boundary term of the action

The same scaling follows, heuristically, from the boundary term of the gravitational action. In units with c = 1 the Gibbons–Hawking–York term \[10, 11\] is

```latex
S_{\rm GHY} = \frac{1}{8\pi G}\oint_{\partial\mathcal{M}} K\,\sqrt{|h|}\;d^3x
```

Here K is the extrinsic curvature of the boundary and h its induced metric. For a sphere of radius L, K = 2/L and the area is 4πL², so the surface term per unit time is of order L/G, the black-hole energy above. Spread over the enclosed volume it gives an energy density of order 1/(GL²), which diverges as the boundary shrinks. This motivates, but does not derive, the idea that a sharply curved boundary acts as a source: the scaling of a surface term does not by itself make the horizon a physical source of stress-energy, and a null boundary such as an event horizon needs its own form of the boundary term.

### 4.3 The natural size of the boundary energy

The boundary energy counts degrees of freedom by the area of the boundary, not the volume inside it. In Planck units the area law predicts a dark energy density of order (ℓ\_P/L)² = 1.4 × 10⁻¹²², where ℓ\_P is the Planck length. With the prefactor 3/(8π) this becomes 1.7 × 10⁻¹²³, against an observed 1.1 × 10⁻¹²³; the Planck-scale estimate misses by 123 orders of magnitude.

This natural size holds for the area law only. The exponent the data prefer (Section 6) needs a new constant to set the energy today, a cost discussed in Sections 7 and 10.

## 5. CBS cosmology

The boundary energy of Section 4, generalised to any power of the horizon size, gives a closed set of equations. For exponents above 2, dark energy crosses w = −1 exactly when the event horizon stops growing and starts to close, and the horizon then closes in finite time. Spacetime ends at that moment (Section 5.6), and the horizon at every earlier time is the light cone of that ending (Section 5.7).

### 5.1 The boundary law

Let L be the proper radius of the future event horizon. Its energy density scales as a power of L, and its entropy as a power of its area A:

```latex
\rho_b = C\,L^{\Delta-2}, \qquad S_b \propto A^{1+\Delta/2}, \qquad L(t) = a(t)\int_t^{t_{\rm end}} \frac{c\,dt'}{a(t')}
```

The area law of Section 4 is Δ = 0. A positive Δ is Barrow's fractal horizon \[12, 13\], equivalent to Tsallis entropy with exponent δ = 1 + Δ/2 \[23\]; with the event horizon as cutoff the model is Tsallis holographic dark energy \[42, 43\]. At Δ = 2 the density is constant: a cosmological constant. The constant C is fixed by the dark energy density today, and β by the horizon size today, through H₀L₀ = βc/√Ω\_b0; for Δ = 0, β is the constant of Section 4. The universe is flat and contains radiation, baryons, cold dark matter and neutrinos of total mass 0.06 eV.

The expansion follows from the Friedmann equation, and the horizon from the derivative of its defining integral:

```latex
H^2 = \frac{8\pi G}{3}\left(\rho_r + \rho_m + \rho_b\right), \qquad \frac{dL}{dt} = HL - c
```

Given today's densities and β, these two equations fix the whole history, past and future.

### 5.2 The turnaround

Differentiating ρ\_b = C L^(Δ−2) and using dL/dt = HL − c gives dρ\_b/dt = (Δ − 2)(H − c/L)ρ\_b. The continuity equation, dρ\_b/dt = −3H(1 + w\_b)ρ\_b, then fixes the boundary's equation of state:

```latex
1 + w_b = -\frac{\Delta - 2}{3}\left(1 - \frac{c}{HL}\right)
```

The bracket changes sign exactly when the horizon stops growing, at HL = c. For Δ above 2 the boundary is phantom (w\_b < −1) while the horizon grows, and above −1 once it starts to close. After the turnaround HL keeps falling, because H falls, so the crossing happens once and runs from phantom to normal. For Δ below 2 every sign reverses: the boundary is normal while the horizon grows and phantom once it closes.

This gives the hypothesis a direction test. DESI DR2 reports w below −1 in the past and above −1 today \[9\], the pattern for Δ > 2. The area law and Barrow's range (0 ≤ Δ ≤ 1) predict the opposite order, which is why they fail in Section 6. In the DES-Dovekie and Pantheon+ best fits the turnaround falls at z ≈ 0.4 to 0.5, and the horizon today is 0.69 to 0.77 of the Hubble distance c/H₀ and already closing. The boundary needs no scalar field to cross w = −1, because its energy is set by geometry. Crossings have been found before in Tsallis holographic dark energy \[42\]; to our knowledge, their identification with the horizon's turnaround, and the rule that the sign of Δ − 2 fixes their direction, have not been stated explicitly.

### 5.3 Which boundary drives acceleration

Placing the boundary energy on the future event horizon produces acceleration; placing it on the past boundary or the Hubble radius does not. The table gives the area-law result. The rest of the paper uses the event horizon throughout.

| Boundary | Equation of state (area law) | Accelerates? |
| --- | --- | --- |
| Future event horizon | w\_b = −1/3 − 2√Ω\_b/(3β) | Yes |
| Particle horizon (past singular boundary) | w\_b = −1/3 + 2√Ω\_b/(3β) | No: w\_b > −1/3 always \[3\] |
| Hubble radius c/H | ρ\_b ∝ H², which tracks matter | No \[7\] |

The past boundary, where curvature is already infinite, cannot drive acceleration. The future boundary can, so dark energy today is set by how much of the universe we will ever be able to see.

### 5.4 The ending

In every solution fitted to the data the horizon closes in finite time. This is a property of the fitted solutions rather than of every parameter choice: for Δ = 0, for instance, it requires β < 1. What happens to the curvature depends on Δ.

| Exponent | Boundary energy as the horizon closes | Ending | Curvature |
| --- | --- | --- | --- |
| Δ = 0, β < 1 | Grows without limit | Big Rip \[8\] | Infinite |
| 0 < Δ < 2 | Grows without limit | Type III, 'Big Freeze' \[19\] | Infinite |
| Δ = 2 | Constant | None: a cosmological constant | Finite |
| 2 < Δ < 3 | Fades to zero while its pressure, ∝ L^(Δ−3), diverges | Type II, 'sudden' \[19, 32\] | Infinite |
| Δ ≥ 3 | Fades to zero | Weak for non-integer Δ: derivatives of H of order above Δ − 2 diverge. For integer Δ the energy fades smoothly and no derivative need diverge | Finite |

For Δ = 2√2, the central case of this paper (Section 7), the horizon closes about 15 billion years from now (13 to 18 billion at 68% confidence), when the universe is about twice its present size. As it closes, the boundary's energy density falls to zero while its pressure, ∝ L^(Δ−3), grows without limit. The deceleration diverges: the expansion is braked infinitely hard at a single instant, while the size of the universe and its expansion rate stay finite. This is the Cosmic Boundary Singularity in exact form: a singularity of infinite curvature, reached in finite time, whose light cone has enclosed every observer all along (Section 5.7). A sudden singularity is milder than a Big Rip, and geodesics can be continued through it \[31\], a point Section 5.6 takes up. Sudden singularities have been fitted to supernova and BAO data before, and can mimic ordinary dark energy \[30\].

**Which singular endings survive.** Every row of the table except Δ = 2 ends in a singularity, but the data treat them very differently. In the fits with DES-Dovekie supernovae (Section 6), the Big Rip of the area law trails ΛCDM by Δχ² = +46, and the Type III endings trail it by +34 at Δ = 0.25, +12 at Δ = 1 and +3 at Δ = 1.5; closer to Δ = 2 the horizon stops closing and no singularity forms. The sudden singularities of 2 < Δ < 3 improve on ΛCDM, by Δχ² = −4.8 at Δ = 2.1, −6.9 at Δ = 2.5 and −8.4 at Δ = 2√2, with similar values for Pantheon+. Within this family, an infinite-curvature ending is compatible with current data only as a sudden singularity with 2 < Δ < 3.

### 5.5 Consistency checks

Two checks apply to any model built on the event horizon.

- **The horizon must be self-consistent.** Today's energy depends on the future through L, so the solution must reproduce the horizon it assumed. For every best fit in Section 6, the horizon computed from the solution, a∫c dt/a up to the ending, matches the assumed L to 2 parts in 10⁷ at every epoch. The same condition fails for about half the allowed parameters of a related Tsallis model \[36\].
- **The second law.** Because the event horizon has been closing since z ≈ 0.5, an entropy assigned to it is falling. If the generalised second law applied to the event horizon, the model would violate it, as phantom Big Rip models do. Several authors argue that horizon thermodynamics holds on the apparent horizon, of radius c/H, and not on the event horizon \[28\]. In all fits H falls monotonically (d ln H/d ln a ≤ −0.55), so the apparent horizon grows and its entropy never decreases. This defence has a cost. The matter entropy inside the event horizon is falling too, so no generalised second law can hold on the event horizon after z ≈ 0.5, and the model places its energy on one horizon and its thermodynamics on another. Section 10 lists this as the main theoretical gap.

### 5.6 Does spacetime end at the boundary?

Within the model, yes: the closing of the horizon is predicted by the dynamics, and the end of spacetime at that moment is then required for consistency. A sudden or weak singularity is mild. The scale factor and the expansion rate stay finite, and geodesics can be continued through it \[31\]. So it is fair to ask whether the ending is a prediction or a boundary condition imposed by hand.

The solutions are not built by choosing an end time. They are integrated forward from today, starting from the present horizon size H₀L₀ = βc/√Ω\_b0 that the data select, using dL/dt = HL − c. With the boundary law as stated, that solution is unique, and in every fit its horizon reaches zero at a finite time t\_s. Only afterwards is it checked that L equals the horizon integral of Section 5.1 taken up to t\_s (Section 5.5).

Now suppose spacetime continued past t\_s. The true event horizon would then include the extra conformal time after t\_s, a(t)∫ c dt′/a(t′) from t\_s onwards, which is positive because a stays finite at the singularity. The horizon at t\_s would be positive, contradicting the solution, and the boundary energy computed from the larger horizon would no longer reproduce the expansion that produced it. A spacetime that ends at t\_s is self-consistent; one that continues through t\_s is not, unless the boundary law itself changes there.

Geodesic extendibility does not settle the question, because it is a property of the metric near t\_s, while the law that sets the dark energy refers to the whole future. The CBS ending is therefore the boundary of the spacetime that the boundary law describes. Whether a fuller theory continues spacetime beyond t\_s, with some other law for the dark energy, is open. Taking the end as physical is the content of the hypothesis: the universe is bounded in time by its own closing horizon.

### 5.7 The horizon is the light cone of the singularity

If spacetime ends at t\_s, the event horizon has an exact geometric meaning. At any time t it is the sphere from which light emitted at t reaches the observer exactly at t\_s, the instant the observer's world line meets the singularity. The future event horizon is therefore the past light cone of the observer's endpoint on the final singularity, and its radius, the horizon integral of Section 5.1, is the proper distance at time t to that light cone. Figure 1 draws it for Δ = 2√2.

&#91;image: Spacetime diagram of the boundary for Δ = 2√2: (a) in comoving distance and conformal time, where light moves at 45°, the event horizon at every time lies on the past light cone of the observer's endpoint on the final singularity; (b) the horizon's proper radius grows, turns around at z ≈ 0.49 and closes to zero at the singularity, 28.6 billion years after the Big Bang\]

This reverses the usual order of explanation. In holographic dark energy the event horizon is a convenient cutoff, and its end, if any, is a by-product. In the CBS reading the final singularity comes first: it fixes t\_s, t\_s fixes the size of its light cone at every earlier time, and that size fixes the dark energy density through ρ\_b = C L^(Δ−2). The dark energy measured today is the energy of the singularity's light cone, seen, for Δ = 2√2, about 15 billion years before the singularity is reached. As the singularity approaches, its light cone contracts onto the observer, which is why the horizon has been closing since z ≈ 0.5 and why w crossed −1 at that moment.

**The future sets the present.** A boundary defined by the end of time makes today's dark energy depend on the future, which is often called teleological. Black-hole event horizons are defined in the same way: whether a point lies inside one depends on the whole future of the spacetime, yet the horizon's area and entropy are used in the present without contradiction. The analogy has a limit. A black hole's horizon is located by the future but does not act back on the spacetime, whereas here the horizon's size sets the expansion. In practice the model is still an initial-value problem: given today's horizon size, L evolves locally through dL/dt = HL − c, and the light cone of the singularity it produces matches the horizon it assumed (Sections 5.5 and 5.6). The teleology lies only in what fixes today's horizon size, and the hypothesis is that the singularity ahead does. A local mechanism that sets the boundary's energy is still missing.

## 6. Confronting the data

The data are used in two ways: to test the CBS central case Δ = 2√2, whose ending is an infinite-curvature singularity, and, with the exponent free, to ask which ending the data prefer. The fixed prediction improves on ΛCDM with every supernova sample, at about 2.8σ with DES-Dovekie. With the exponent free, the boundary fits as well as DESI's w₀w\_a parametrisation, at about 2.7σ. Within Barrow's range it fails. The evidence is as strong as the evidence for evolving dark energy itself, and no stronger.

### 6.1 Data and method

Each model was fitted to the 13 DESI DR2 BAO measurements \[9\] and the Planck 2018 CMB distance priors R, ℓ\_A and ω\_b \[16\]. One of three supernova samples was added, each with its full statistical and systematic covariance: DES-Dovekie, the 2025 recalibration of the DES five-year sample with 1,820 supernovae \[21\]; Pantheon+, with 1,590 supernovae above z = 0.01 \[22\]; or Union3, whose 2,087 supernovae are compressed into 22 binned distances \[41\]. The supernova absolute magnitude is marginalised, so only relative distances count. The sound horizon uses the Aubourg et al. formula \[20\]. ω\_b, ω\_c, H₀ and β were refitted for every model, and Δχ² is measured against ΛCDM fitted to the same data. All code and results are public (see Code and data availability).

The code reproduces published w₀w\_a results. It gives w₀ = −0.83 and w\_a = −0.63 with DES-Dovekie, against the published −0.803 ± 0.054 and −0.72 ± 0.21 \[21\]; w₀ = −0.86 and w\_a = −0.51 with Pantheon+, against DESI's −0.838 ± 0.055 and −0.62 (+0.22, −0.19) \[9\]; and w₀ = −0.69 and w\_a = −0.98 with Union3, against DESI's −0.667 ± 0.088 and −1.09 (+0.31, −0.27) \[9\]. Its preference for w₀w\_a over ΛCDM (Δχ² = −9.7, −6.8 and −12.8) is somewhat weaker than DESI's, as expected when compressed CMB data replace full likelihoods \[9\]. The compressed CMB priors assume that dark energy is negligible at recombination. For Δ > 2 the boundary energy, ∝ L^(Δ−2), vanishes as the horizon shrinks towards the early universe: in the best fits it is 2 × 10⁻¹¹ of the total density at z = 1090 and below 0.1% at z = 10, so the priors apply.

### 6.2 The area-law and fractal versions fail

| Version | Extra parameters | BAO + CMB | + DES-Dovekie | + Pantheon+ | + Union3 | Ending (DES-Dovekie fit) |
| --- | --- | --- | --- | --- | --- | --- |
| w₀w\_a, for reference | 2 | −7.2 | −9.7 | −6.8 | −12.8 | Not specified |
| Area law (Δ = 0) | 1 | +21.3 | +45.7 | +44.6 | +41.4 | Big Rip in 48 Gyr |
| Area law + energy exchange with dark matter | 2 | +13.6 | +27.7 | +27.1 | +25.7 | Big Rip; almost no dark matter left today |
| Fractal boundary at Barrow's limit (Δ = 1) | 2 | +7.3 | +11.9 | +11.9 | +11.9 | Horizon closes in 38 Gyr; infinite curvature |
| Quantum-surface exponent (Δ = 2√2, Section 7) | 1 | −3.6 | −8.4 | −6.3 | −9.4 | Sudden singularity in 15 Gyr; infinite curvature |
| Exponent free | 2 | −7.2 (Δ = 5.6) | −9.8 (Δ = 3.7) | −6.9 (Δ = 3.4) | −12.8 (Δ = 4.3) | Horizon closes in 17 Gyr; finite curvature |

Entries are Δχ² against ΛCDM; negative values favour the model.

The area law predicts the wrong crossing order (Section 5.2). Its two evolution parameters are tied, w\_a = (3/2) Ω\_m0 w₀ (w₀ + 1/3), which forces w\_a > 0, and with supernovae it trails ΛCDM by Δχ² = 41 to 46. Letting the boundary exchange energy with dark matter, at a rate Q = 3ξHρ\_b \[17\], helps only by draining dark matter: the best fit leaves almost none today, which clustering and lensing data rule out, and w\_a stays positive. A fractal boundary helps more, but its fit sits at the edge of Barrow's range and still trails ΛCDM by Δχ² ≈ 12 with each of the three supernova samples. An independent DESI DR2 fit restricted to that range also finds no preference over ΛCDM \[18\]. A fit of a related model that allows Δ up to 2 finds its upper tail running into that limit \[44\], in line with the preference for Δ > 2 found here.

### 6.3 The exponent the data prefer

&#91;embedded content: Fits computed for this paper: DESI DR2 BAO \[9\], Planck 2018 distance priors \[16\] and DES-Dovekie supernovae \[21\], with β and cosmology refitted at each Δ; Pantheon+ gives the same pattern (table below)\]

| Quantity | DES-Dovekie | Pantheon+ | Union3 |
| --- | --- | --- | --- |
| Best-fitting Δ | 3.7 | 3.4 | 4.3 |
| 68% range | 3.0 to 4.5 | 2.7 to 4.1 | 3.5 to 5.1 |
| 95% range | 2.3 to 5.3 | 2.1 to 4.9 | 2.7 to 6.2 |
| Cosmological constant (Δ = 2): Δχ² above the best fit | +9.8 | +6.9 | +12.8 |
| Δ = 2√2: Δχ² above the best fit | +1.5 | +0.7 | +3.4 |

Ranges come from the profile likelihood, where Δχ² rises by 1 and 4 above its minimum. All three best fits lie on the finite-curvature side (Δ ≥ 3). The infinite-curvature range, 2 < Δ < 3, is inside the 68% range with Pantheon+, at its edge with DES-Dovekie and inside only the 95% range with Union3, so current data cannot yet decide how the boundary ends. Union3, which gives the strongest preference for evolving dark energy, also pulls the exponent highest. H₀ comes out near 67.8 km/s/Mpc with DES-Dovekie and Pantheon+ and 66.3 with Union3, against 68.6 for ΛCDM.

### 6.4 Is the preference a fluke?

Simulations calibrate the evidence. 3,600 data sets were drawn from the ΛCDM best fit, with the full BAO, CMB and DES-Dovekie covariances, and each was refitted exactly as the real data were.

| Model | Δχ² on the real data | Simulated ΛCDM data sets reaching it | Probability of a fluke |
| --- | --- | --- | --- |
| Boundary, Δ free | −9.8 | 24 of 3,600 | About 0.7% |
| w₀w\_a, for reference | −9.7 | 25 of 3,600 | About 0.7% |
| Boundary, Δ = 2√2 | −8.4 | 16 of 3,600 | About 0.4% |

A probability of 0.7% corresponds to about 2.7σ in the two-sided convention DESI uses. The 95% binomial interval is 0.43% to 0.99%, or 2.6σ to 2.9σ. Freeing the exponent costs nothing: the boundary is as hard to fake as w₀w\_a. The Δ = 2√2 figure, about 2.8σ, is optimistic, because that value was singled out after the fit found Δ ≈ 3. Noise alone also tends to pull the free exponent above 2, in 71% of the ΛCDM simulations, so the side of 2 the fit lands on means little; the size of the improvement is what counts.

A second set of 200 simulations, drawn from the Δ = 2√2 best fit, shows what to expect if the boundary is right. The typical improvement is Δχ² ≈ −5.7, with 68% of cases between −11.1 and −1.4, so the observed −8.4 is ordinary. In those simulations w₀w\_a usually fits slightly better than the true model, by 0.4 in the median, because it has one more parameter. Current data therefore cannot separate the boundary from w₀w\_a.

**Information criteria.** Penalising extra parameters gives a mixed picture. The Akaike criterion, ΔAIC = Δχ² + 2k, favours every evolving model over ΛCDM. The Bayesian criterion, ΔBIC = Δχ² + k ln N, charges ln N ≈ 7.5 per parameter when N counts individual supernovae. It then disfavours both two-parameter models, w₀w\_a and the free-exponent boundary, while the one-parameter Δ = 2√2 version stays roughly level with ΛCDM. With Union3's 22 binned distances the charge is smaller and all three are favoured.

| Model (extra parameters) | ΔAIC: DES-Dovekie / Pantheon+ / Union3 | ΔBIC: DES-Dovekie / Pantheon+ / Union3 |
| --- | --- | --- |
| w₀w\_a (2) | −5.8 / −2.8 / −8.8 | +5.3 / +8.0 / −5.5 |
| Boundary, Δ free (2) | −5.8 / −2.9 / −8.8 | +5.2 / +7.8 / −5.5 |
| Boundary, Δ = 2√2 (1) | −6.4 / −4.3 / −7.4 | −0.9 / +1.1 / −5.8 |

Negative values favour the model over ΛCDM. A full Bayesian evidence calculation needs priors on β and Δ and is left for the full likelihood analysis.

### 6.5 A binned reconstruction of w(z)

Fitting w in four redshift bins, without assuming a parametric form, recovers the crossing in the order the boundary requires. The bins are z = 0 to 0.3, 0.3 to 0.6, 0.6 to 1.0 and 1.0 to 2.5, with w = −1 above z = 2.5; errors come from the curvature of χ² at its minimum, and neighbouring bins are anticorrelated (−0.5 to −0.7). The bin edges and the choice w = −1 above z = 2.5 are themselves modelling choices.

With both supernova samples, w lies below −1 above z ≈ 0.6 and above −1 below it (figure below). Dark energy is less negative at z < 0.6 than at z > 0.6 by 0.28 ± 0.15 with DES-Dovekie (1.9σ) and 0.50 ± 0.16 with Pantheon+ (3.1σ). Across the four bins the boundary's curve for Δ = 2√2 misses the reconstruction by χ² = 1.4 and 6.9, close to w₀w\_a (0.7 and 6.8), while ΛCDM misses by 8.3 and 11.9. Gaussian-process reconstructions of DESI DR2 also find a crossing near z ≈ 0.4, at about 2σ \[29\].

This is the same signal that drives the w₀w\_a preference, not independent evidence. What it shows is that, without a parametric form, the data have the shape the boundary predicts: phantom while the horizon grew, normal since it began to close.

&#91;embedded content: Computed for this paper: w(z) in four bins fitted to DESI DR2 BAO \[9\], Planck 2018 distance priors \[16\] and DES-Dovekie \[21\] or Pantheon+ \[22\] supernovae; boundary curve from the Δ = 2√2 fit with DES-Dovekie\]

Both samples put w below −1 above z ≈ 0.6 and above −1 below it. The boundary's curve crosses at z ≈ 0.49, where its horizon turns around.

### 6.6 Where the boundary sits in the w₀–w\_a plane

With Δ fixed, the boundary has one free number, β, so it can land only on a single curve in DESI's (w₀, w\_a) plane. For Δ between 3.2 and 3.7 that curve passes through the centre of the region the data allow for w₀w\_a; for Δ = 2√2 it passes inside the 95% region.

| Δ | Best β | Δχ² vs ΛCDM (DES-Dovekie) | Seen as (w₀, w\_a) | Inside the w₀w\_a region |
| --- | --- | --- | --- | --- |
| 2.5 | 0.50 | −6.9 | (−0.90, −0.26) | 95% |
| 2√2 ≈ 2.83 | 0.58 | −8.4 | (−0.88, −0.37) | 95% |
| 3.2 | 0.60 | −9.4 | (−0.84, −0.51) | 68% |
| 3.7 | 0.65 | −9.6 | (−0.83, −0.66) | 68% |
| 4.5 | 0.65 | −8.7 | (−0.76, −0.94) | 95% |

'Seen as' is where a DESI-style w₀w\_a fit to the model's own predicted BAO and CMB data places it. The w₀w\_a region is the profile-likelihood region from the same data, with best fit w₀ = −0.83, w\_a = −0.63. Along each curve a larger β moves the point towards (−1, 0). The Δ = 2√2 curve runs from (−0.84, −0.43) at β = 0.50 to (−0.93, −0.31) at β = 0.70. Figure 4 compares the boundary's w(z) with the w₀w\_a fit directly.

&#91;image: The boundary's equation of state for Δ = 2√2 and for the free-exponent best fit, against the w₀w\_a best fit and its 68% range, all fitted to DESI DR2 BAO, Planck distance priors and DES-Dovekie\]

### 6.7 Robustness

Every data combination that constrains Δ prefers it above Barrow's range, and the preference survives with the CMB removed.

| Data | Best Δ, DES-Dovekie (68% range) | Best Δ, Pantheon+ (68% range) | Δχ² vs ΛCDM, DES-Dovekie / Pantheon+ |
| --- | --- | --- | --- |
| Supernovae alone | Above 4.1 | No preference | −3.2 / −0.5 |
| BAO alone, with a BBN prior on ω\_b | Above 4.8 | Above 4.8 | −4.7 / −4.7 |
| BAO + CMB | 6.0 (4.0 to 7.4) | 6.0 (4.0 to 7.4) | −7.1 / −7.1 |
| BAO + supernovae, no CMB | 3.5 (2.4 to 5.1) | 2.5 (2.4 to 4.1) | −7.3 / −4.9 |
| CMB + supernovae, no BAO | 4.0 (2.5 to 6.3) | 2.5 (0.9 to 4.6) | −2.8 / −0.9 |

Rows without supernovae are the same in both columns. The BBN prior is ω\_b = 0.02218 ± 0.00055, as in \[9\]. BAO and CMB data pull the exponent up and supernovae pull it down; the ranges overlap near Δ ≈ 4, and the combined fits give 3.4 to 3.7 (Section 6.3).

- **No single DESI measurement drives it.** Removing any one of DESI's seven tracers leaves Δχ² between −6.3 and −8.5 for Δ = 2√2 with DES-Dovekie. The largest single contribution comes from the luminous red galaxies at z = 0.71.
- **The Hubble tension is not eased.** Adding the SH0ES measurement H₀ = 73.04 ± 1.04 km/s/Mpc \[35\] pulls every model to H₀ ≈ 68.9. The boundary's advantage then drops to Δχ² = −5.4 for Δ = 2√2 and −7.1 for Δ free, against −6.7 for w₀w\_a.

**Changing the CMB data.** Replacing the Planck 2018 priors with a compression of Planck temperature and polarisation plus ACT DR6 lensing \[40\] strengthens every preference slightly and leaves the exponent almost unchanged. ACT's primary CMB spectra are not in that compression; using them needs full likelihoods.

| Supernova sample (Planck + ACT lensing) | w₀w\_a | Boundary, Δ free (best Δ; 68% range) | Boundary, Δ = 2√2 | Fractal, Δ = 1 | Area law |
| --- | --- | --- | --- | --- | --- |
| DES-Dovekie | −10.7 | −10.8 (3.8; 3.1 to 4.5) | −8.9 | +14.5 | +53.1 |
| Pantheon+ | −7.6 | −7.8 (3.5; 2.8 to 4.1) | −6.8 | +14.4 | +51.6 |
| Union3 | −13.9 | −13.9 (4.4; 3.6 to 5.2) | −9.8 | +14.3 | +47.4 |

Entries are Δχ² against ΛCDM fitted to the same data. With all three supernova samples and both sets of CMB priors, the boundary with a free exponent matches w₀w\_a to within 0.2.

### 6.8 Growth of structure

The boundary's energy is smooth inside the horizon, so it changes the growth of structure only through the expansion rate. Linear growth was computed for the best fits with a common primordial amplitude, A\_s = 2.1 × 10⁻⁹ and n\_s = 0.965 \[39\], and the Eisenstein–Hu transfer function \[37\].

For Δ = 2√2 the growth rate fσ₈ stays within 1% of ΛCDM from z = 0.3 to 1.5, and S₈ is 1.2% higher. The free-exponent fit gives S₈ 2.7% higher, close to the 2.5% of w₀w\_a. Current redshift-space-distortion measurements, good to several per cent per point, cannot detect differences this small; they are predictions for Euclid and for DESI's full-shape analyses. The calculation assumes the boundary does not cluster. Because the boundary crosses w = −1, a full perturbation treatment needs the parametrised post-Friedmann approach, and predictions for stability and clustering must wait for that prescription.

## 7. What could set the exponent?

With supernovae, the best-fitting boundary exponent lies between about 3.0 and 4.5 with DES-Dovekie, between 2.7 and 4.1 with Pantheon+ and between 3.5 and 5.1 with Union3 (Δχ² within 1 of the best fit). Δ = 3 means the horizon entropy grows as L⁵, or A^2.5. Barrow’s cap, Δ ≤ 1, comes from requiring the crumpled horizon’s dimension, 2 + Δ, not to exceed that of the space it sits in \[12\]. DESI-era fits of this family restricted their priors to Δ < 1 \[18\] or Δ < 2 \[44, 45\], so they could not see this preference. Four ways past the cap are compared below.

| Route | Exponent | Ending | Δχ², DES-Dovekie / Pantheon+ / Union3 | Main difficulty |
| --- | --- | --- | --- | --- |
| Fractal horizon in three dimensions (Barrow) | 0 to 1 | Infinite curvature | +11.9 / +11.9 / +11.9 at Δ = 1 | Excluded by these data |
| Fractal horizon with two extra dimensions | Up to 3 | Infinite curvature below 3; finite at 3 | −8.9 / −6.6 / −10.2 at Δ = 3 | Extra dimensions must be as large as the horizon, which changes gravity on cosmic scales |
| Quantum-gravity surface with no matter (c = 0) | Exactly 2 | None: identical to Λ | 0 / 0 / 0 | Gives Λ, but no evolving trend |
| Quantum-gravity surface with one free field (c = 1) | 2√2 ≈ 2.83 | Infinite curvature: sudden singularity in about 12 to 16 Gyr | −8.4 / −6.3 / −9.4 | Conjecture made here; why c = 1 is open |
| Generalised mass–horizon relation, M ∝ Lⁿ \[27\] | Any (n = 1 + Δ) | Depends on n | Not applicable | Leaves the exponent free |

Δχ² is against ΛCDM with DESI DR2 BAO, Planck distance priors and each supernova sample. The c = 1 row was fitted at Δ = 2√2 for this section.

**Extra dimensions.** If space has n extra dimensions, a crumpled horizon can fill them too, and Barrow’s cap becomes Δ ≤ 1 + n. Two extra dimensions give Δ ≤ 3, the lower edge of the preferred range. Tsallis and Cirto’s argument that horizon entropy should grow like a volume \[23\] points the same way: L⁵ is a volume in five spatial dimensions. The cost is size. Crumpling into extra dimensions raises the exponent only on scales smaller than those dimensions, so they would have to be at least as large as the horizon. Gravity would then change on cosmic scales, as in braneworld models such as DGP \[26\], and these fits do not include that.

**A quantum-gravity surface.** A second route needs no new dimensions. In two-dimensional quantum gravity, the area of a random surface grows with its size as size^d\_H. The Hausdorff dimension d\_H depends only on the central charge c of the matter living on the surface \[24, 25\]. If the horizon’s microscopic geometry behaves like such a surface, with its size set by L, Barrow’s 2 + Δ becomes d\_H. Watabiki’s formula gives:

```latex
\Delta = d_H - 2, \qquad d_H(c) = 2\,\frac{\sqrt{25-c}+\sqrt{49-c}}{\sqrt{25-c}+\sqrt{1-c}}
```

The formula is exact for pure gravity, but numerical work contradicts it for c < 0 \[24\]. Pure gravity (c = 0) has d\_H = 4 exactly, so Δ = 2: the boundary behaves exactly as a cosmological constant. One free field (c = 1) is the most matter such surfaces can carry before the theory breaks down. For it, rigorous bounds give 4.775 ≤ d\_H ≤ 4.836, in the limit c → 1 \[46, 47\]. Watabiki's formula gives 2 + 2√2 ≈ 4.83, and an alternative formula by Ding and Gwynne gives 4.82 \[24, 46\]. Whichever holds, Δ lies between 2.78 and 2.84. Barrow’s range would need strongly negative c (about −9 or less by Watabiki’s formula): non-unitary matter, which has no ordinary particle interpretation. In this picture, Λ and a DESI-like trend are the natural cases, and Barrow’s range is the exotic one.

With Δ = 2√2, the boundary scores Δχ² = −8.4 with DES-Dovekie and −6.3 with Pantheon+, within 1.5 and 0.7 of the best fit. Union3 prefers a larger exponent: there Δ = 2√2 scores −9.4, 3.4 worse than its best fit and just inside its 95% range. A w₀w\_a fit to this model would return w₀ = −0.88 ± 0.03 and w\_a = −0.38 ± 0.04 (68%), a milder trend than DESI’s current central values. The ending keeps infinite curvature: the horizon closes 13 to 18 billion years from now, at roughly twice today’s size, in a sudden singularity.

**Caveats.** We have not found this identification in the literature. It is a conjecture, not a derivation. It assumes the horizon’s microscopic geometry is a two-dimensional quantum-gravity surface whose size is set by L. It also leaves open why the horizon would carry exactly one free field: counting the three directions in which the horizon can move, for instance, would give c = 3, beyond the range where the theory works.

**What no route fixes.** Every Δ other than 0 needs a new constant, with its own length scale, to set the boundary’s energy today. With Δ = 0 the Planck mass sets it naturally, which was the original appeal of holographic dark energy \[2, 3\]. For Δ = 2 this is the familiar cosmological-constant problem \[1\]. These routes can explain the exponent, but not the size of the dark energy.

**Most promising.** As a candidate microscopic explanation, the quantum-surface route is the most economical. It adds no dimensions and contains Λ as a special case. Its c = 1 value fits within about 1.5 of the best fit with DES-Dovekie and Pantheon+, and within the 95% range with Union3, while keeping the infinite-curvature ending. It also makes a sharp prediction, Δ = 2√2, that DESI, Euclid and Rubin can test. The next theoretical step is to derive the horizon’s central charge from a microscopic model.

**A boundary singular now.** The quantum-surface route also gives the boundary a singular character today, not only at its end. Random surfaces of this kind are fractal: their geometry is rough at every scale, and curvature in the ordinary, smooth sense is not defined at any point. If the horizon's microscopic geometry is such a surface, the boundary that encloses every observer is singular in its fine structure now, and that structure is what raises the exponent above 2 and makes dark energy evolve. This is an interpretation of the conjecture, not a result: the roughness of a random surface is not the divergence of a curvature invariant in general relativity, and connecting the two needs the microscopic model called for above.

## 8. Observational status

With Δ = 2√2, or with the exponent free, the CBS model passes the background tests performed here, but none of them yet separates it from other evolving dark energy. Tests at the level of perturbations (full CMB spectra, lensing, clustering) are still to be done.

| Test | Measurement | CBS (Δ = 2√2 or Δ free) | Status |
| --- | --- | --- | --- |
| Direction of the w = −1 crossing | Phantom in the past, above −1 today \[9, 29\] | Phantom to normal for every Δ > 2 | Consistent |
| Evolution of dark energy | w₀ = −0.83, w\_a = −0.63 (w₀w\_a fit, DES-Dovekie, Section 6.1) | w₀ ≈ −0.83 to −0.88, w\_a ≈ −0.37 to −0.66 | Consistent |
| Improvement over ΛCDM | Δχ² = −6.8 to −12.8 for w₀w\_a, depending on the supernova sample | Δχ² = −6.9 to −12.8 (Δ free); −6.3 to −9.4 (Δ = 2√2) | Same as w₀w\_a; about 2.7σ with DES-Dovekie |
| Growth of structure | Redshift-space distortions, weak lensing | fσ₈ within 1% of ΛCDM, S₈ 1.2% higher | Not yet testable |
| Hubble constant | 73.04 ± 1.04 km/s/Mpc (SH0ES) \[35\] | 67.7 km/s/Mpc | Tension not eased |
| Size of dark energy | 5.8 × 10⁻²⁷ kg/m³ | Natural for the area law; set by a new constant for Δ > 2 | Open (Section 10) |
| Physical range of the exponent | Barrow's argument: Δ ≤ 1 \[12\] | Δ ≈ 2.8 to 4.3 | Outside it; see Section 7 |
| Spatial curvature | Ω\_K = 0.0023 ± 0.0011 (DESI + CMB) \[9\] | Flat in this paper | Consistent; a closed version would be in mild tension |
| Cosmological time dilation | b = 1.003 ± 0.005 ± 0.010 \[5\]; n = 1.28 (+0.28, −0.29) \[6\] | Exactly 1 + z | Consistent |
| Edge or centre in the sky | No matched circles, no edge in galaxy counts | No spatial edge, no centre | Consistent |

DESI DR2 prefers evolving dark energy over ΛCDM at 2.8σ to 4.2σ with full likelihoods \[9\]; the lower 2.7σ here reflects the compressed CMB data. The model's standing rises or falls with that signal.

## 9. Predictions and falsification tests

The model makes six predictions that DESI's final data, Euclid and the Rubin Observatory can test. Each states what would falsify it.

1. **The crossing runs one way.** For any Δ > 2, w crosses −1 once, from phantom to normal, when the horizon turns around (Section 5.2). A confirmed crossing in the opposite order, with w above −1 in the past and below it today, would falsify the model.
2. **The crossing redshift.** The crossing marks the horizon's turnaround, at z = 0.49 for Δ = 2√2 (0.39 to 0.58 at 68% confidence) and 0.38 for the free-exponent fit. Binned or non-parametric reconstructions with more precise data should place it there.
3. **A line in the w₀–w\_a plane.** With Δ = 2√2 the model can land only on the curve from (−0.84, −0.43) to (−0.93, −0.31) (Section 6.6), with w₀ = −0.88 ± 0.03 and w\_a = −0.38 ± 0.04. A w₀w\_a result whose 95% region excludes that curve would falsify the quantum-surface version.
4. **Growth close to ΛCDM.** fσ₈ within 1% of ΛCDM and S₈ about 1% higher (Section 6.8). A growth deficit of several per cent at a fixed expansion history would count against the model.
5. **How the boundary ends.** Δ below 3 means a sudden infinite-curvature singularity, about 15 billion years from now for Δ = 2√2; Δ of 3 or more means the curvature stays finite. This is the decisive test of the hypothesis as stated: a measurement placing Δ firmly above 3 would leave a weak singularity but rule out infinite curvature, and one placing it near 2.8 would support both the infinite-curvature ending and the quantum-surface origin. If the evolving-dark-energy signal fades, the best fit returns to Δ = 2, a cosmological constant with no ending at all.
6. **No edge and no centre.** Because the boundary is causal, the model predicts no cut-off in galaxy counts, no preferred direction and no edge-induced suppression of large-angle CMB modes. A cosmic dipole beyond our own motion, or an edge in galaxy counts, would point back towards a spatial boundary and against the causal one.

**How precise must the data become?** Noise-free data were generated from each best fit, with today's DESI DR2, Planck and DES-Dovekie covariances, and refitted. If every distance error shrinks by a common factor f, each Δχ² grows as f². If Δ is near its present best fit, 3.7, the infinite-curvature range is disfavoured by only Δχ² = 0.9 at today's precision; f ≈ 2 would disfavour it at about 2σ, and f ≈ 3 at 3σ. If Δ = 2√2 is true, it differs from the best fit by Δχ² = 1.4 today, so f ≈ 2 would separate the two at about 2.4σ. But 2√2 lies so close to 3 (Δχ² = 0.06) that distance data alone could not exclude a Δ just above 3 without errors about eight times smaller. A result near 2.8 would therefore support the infinite-curvature ending without proving it, while a result near 3.7 could rule it out. The factors are idealised, because the CMB distance priors will improve less than BAO and supernova data; growth of structure adds little, since the models differ in S₈ by 1 to 2%.

## 10. Open problems

Five problems remain open. The first two decide whether the hypothesis is physics or a good fit.

- **The exponent.** No established physics gives Δ ≈ 3 to 4. The quantum-surface route of Section 7 is a conjecture, and Δ = 2√2 was singled out after the fit.
- **The size.** Every Δ other than 0 needs a new constant to set the boundary's energy today, so the natural size of Section 4.3 is lost for the exponent the data prefer.
- **The future decides the present.** The event horizon is an integral up to the end of time, so today's dark energy depends on the future. In the CBS reading this is the content of the hypothesis rather than a defect: the boundary is the light cone of the final singularity, and the solutions meet that condition consistently, as black-hole horizons do (Sections 5.5 to 5.7). A local mechanism that sets the boundary's energy is still missing.
- **The second law.** The event horizon has been closing since z ≈ 0.5, so its entropy is falling. The model is consistent only if the second law governs the apparent horizon, as argued in \[28\], which puts the boundary's energy on one horizon and its thermodynamics on another. This is the model's main theoretical gap (Section 5.5).
- **The data.** The fits use compressed CMB data and a purpose-built code. A full analysis with CMB likelihoods and a Boltzmann code is the next step, and the result depends on whether DESI's evolving-dark-energy signal holds. The supernova samples also differ mildly on the exponent, from 3.4 with Pantheon+ to 4.3 with Union3.

## 11. Conclusion

The CBS hypothesis can be stated in a form that is mathematically consistent, fits current data as well as any evolving-dark-energy model, and makes falsifiable predictions. In that form the universe ends in a singularity, the future event horizon is the light cone of that ending, and the horizon's energy, which grows faster with its size than the area law allows, is the dark energy.

A literal edge of space fails in general relativity. Its singularity is either a coordinate artefact or a shell that cannot affect the interior, and it defines a centre. The future event horizon avoids all three problems, and only it drives acceleration.

With its energy scaling as L^(Δ−2) and Δ above 2, the boundary explains why dark energy crosses w = −1: the crossing is the moment the horizon begins to close. That is the order DESI reports, and the opposite of what the area law and Barrow's range predict, which current data disfavour by Δχ² ≈ 12 or more. With Δ free the fit matches w₀w\_a with each of three supernova samples, at about 2.7σ against ΛCDM with DES-Dovekie. It survives dropping any DESI tracer or the CMB, and adding ACT lensing, keeps growth within 1% of ΛCDM, and its horizon solutions are self-consistent.

The ending is built into the fitted solutions: in every fit with Δ above 2 the horizon closes in finite time and spacetime ends there (Section 5.6). Whether that ending has infinite curvature depends on whether Δ lies below 3. Within this family, the sudden singularities of 2 < Δ < 3 are the only infinite-curvature endings that current data favour over ΛCDM. The free-exponent best fits lie above 3, so the data allow infinite curvature without yet preferring it.

The central case is Δ = 2√2, from a horizon that behaves as a two-dimensional quantum-gravity surface carrying one free field. It was identified after the fits, so its test lies in future data. It fits within 0.7 to 3.4 of the best fits, at about 2.8σ against ΛCDM with DES-Dovekie, predicts w₀ = −0.88 ± 0.03 and w\_a = −0.38 ± 0.04, and ends in an infinite-curvature singularity 13 to 18 billion years from now. The price is a microscopic assumption not yet derived, and a size for dark energy that must be set by hand. If the exponent is near its present best fit, distance errors about half today's would disfavour the infinite-curvature ending, while a result near 2.8 would support it. That measurement will decide whether the boundary of the universe is a singularity of infinite curvature.

## Code and data availability

The analysis code, the fit results, the 3,600 ΛCDM simulations of Section 6.4, and the scripts that build this paper and its figures are openly available at [github.com/justicemate/cosmic-boundary-singularity](https://github.com/justicemate/cosmic-boundary-singularity) under the MIT licence. The supernova data are not redistributed there and can be obtained from the original releases \[21, 22, 41\]. The DESI DR2 BAO measurements and the Planck 2018 distance priors are taken from \[9\] and \[16\].

## Acknowledgements

The fitting code, simulations and figures, and the drafting of this paper, were produced with the assistance of Claude (Anthropic), an AI model, working under the author's direction. The hypothesis and its framing are the author's, and the author takes full responsibility for the content.

## References

1. S. Weinberg, "The cosmological constant problem", Rev. Mod. Phys. 61, 1 (1989).
2. A. G. Cohen, D. B. Kaplan, A. E. Nelson, "Effective field theory, black holes, and the cosmological constant", Phys. Rev. Lett. 82, 4971 (1999).
3. M. Li, "A model of holographic dark energy", Phys. Lett. B 603, 1 (2004).
4. H. Alnes, M. Amarzguioui, "CMB anisotropies seen by an off-center observer in a spherically symmetric inhomogeneous universe", Phys. Rev. D 74, 103520 (2006).
5. White et al. (DES Collaboration), "The Dark Energy Survey Supernova Program: Slow supernovae show cosmological time dilation out to z ∼ 1", MNRAS (2024), [arXiv:2406.05050](https://arxiv.org/abs/2406.05050).
6. G. F. Lewis, B. J. Brewer, "Detection of the cosmological time dilation of high-redshift quasars", Nature Astronomy 7 (2023), [arXiv:2306.04053](https://arxiv.org/abs/2306.04053).
7. S. D. H. Hsu, "Entropy bounds and dark energy", Phys. Lett. B 594, 13 (2004).
8. R. R. Caldwell, M. Kamionkowski, N. N. Weinberg, "Phantom energy and cosmic doomsday", Phys. Rev. Lett. 91, 071301 (2003).
9. DESI Collaboration, "DESI DR2 Results II: Measurements of baryon acoustic oscillations and cosmological constraints", Phys. Rev. D 112, 083515 (2025), [arXiv:2503.14738](https://arxiv.org/abs/2503.14738).
10. J. W. York, "Role of conformal three-geometry in the dynamics of gravitation", Phys. Rev. Lett. 28, 1082 (1972).
11. G. W. Gibbons, S. W. Hawking, "Action integrals and partition functions in quantum gravity", Phys. Rev. D 15, 2752 (1977).
12. J. D. Barrow, "The area of a rough black hole", Phys. Lett. B 808, 135643 (2020), [arXiv:2004.09444](https://arxiv.org/abs/2004.09444).
13. E. N. Saridakis, "Barrow holographic dark energy", Phys. Rev. D 102, 123525 (2020), [arXiv:2005.04115](https://arxiv.org/abs/2005.04115).
14. S. Wang, Y. Wang, M. Li, "Holographic dark energy", Phys. Rep. 696, 1 (2017).
15. H. Bondi, "Spherically symmetrical models in general relativity", MNRAS 107, 410 (1947).
16. L. Chen, Q.-G. Huang, K. Wang, "Distance priors from Planck final release", JCAP 02, 028 (2019), [arXiv:1808.05724](https://arxiv.org/abs/1808.05724).
17. B. Wang, Y. Gong, E. Abdalla, "Transition of the dark energy equation of state in an interacting holographic dark energy model", Phys. Lett. B 624, 141 (2005), [arXiv:hep-th/0506069](https://arxiv.org/abs/hep-th/0506069).
18. G. G. Luciano, A. Paliathanasis, E. N. Saridakis, "Constraints on Barrow and Tsallis holographic dark energy from DESI DR2 BAO data" (2025), [arXiv:2506.03019](https://arxiv.org/abs/2506.03019).
19. S. Nojiri, S. D. Odintsov, S. Tsujikawa, "Properties of singularities in (phantom) dark energy universe", Phys. Rev. D 71, 063004 (2005), [arXiv:hep-th/0501025](https://arxiv.org/abs/hep-th/0501025).
20. É. Aubourg et al. (BOSS Collaboration), "Cosmological implications of baryon acoustic oscillation measurements", Phys. Rev. D 92, 123516 (2015), [arXiv:1411.1074](https://arxiv.org/abs/1411.1074).
21. B. Popovic et al. (DES Collaboration), "The Dark Energy Survey Supernova Program: A reanalysis of cosmology results and evidence for evolving dark energy with an updated Type Ia supernova calibration", MNRAS (2026), [arXiv:2511.07517](https://arxiv.org/abs/2511.07517).
22. D. Brout et al., "The Pantheon+ analysis: cosmological constraints", ApJ 938, 110 (2022), [arXiv:2202.04077](https://arxiv.org/abs/2202.04077).
23. C. Tsallis, L. J. L. Cirto, "Black hole thermodynamical entropy", Eur. Phys. J. C 73, 2487 (2013), [arXiv:1202.2154](https://arxiv.org/abs/1202.2154).
24. J. Barkley, T. Budd, "Precision measurements of Hausdorff dimensions in two-dimensional quantum gravity", Class. Quantum Grav. 36, 244001 (2019), [arXiv:1908.09469](https://arxiv.org/abs/1908.09469).
25. Y. Watabiki, "Analytic study of fractal structure of quantized surface in two-dimensional quantum gravity", Prog. Theor. Phys. Suppl. 114, 1 (1993).
26. G. Dvali, G. Gabadadze, M. Porrati, "4D gravity on a brane in 5D Minkowski space", Phys. Lett. B 485, 208 (2000), [arXiv:hep-th/0005016](https://arxiv.org/abs/hep-th/0005016).
27. H. Gohar, V. Salzano, "A generalized mass-to-horizon relation: a new global approach to entropic cosmologies and its connection to ΛCDM" (2024), [arXiv:2307.06239](https://arxiv.org/abs/2307.06239).
28. B. Wang, Y. Gong, E. Abdalla, "Thermodynamics of an accelerated expanding universe", Phys. Rev. D 74, 083520 (2006), [arXiv:gr-qc/0511051](https://arxiv.org/abs/gr-qc/0511051).
29. C. You, D. Wang, T. Yang, "Dynamical dark energy implies a coupled dark sector: insights from DESI DR2 via a data-driven approach", Phys. Rev. D 112, 043503 (2025), [arXiv:2504.00985](https://arxiv.org/abs/2504.00985).
30. M. P. Dąbrowski, T. Denkiewicz, M. A. Hendry, "How far is it to a sudden future singularity of pressure?", Phys. Rev. D 75, 123524 (2007), [arXiv:0704.1383](https://arxiv.org/abs/0704.1383).
31. L. Fernández-Jambrina, R. Lazkoz, "Geodesic behavior of sudden future singularities", Phys. Rev. D 70, 121503 (2004), [arXiv:gr-qc/0410124](https://arxiv.org/abs/gr-qc/0410124).
32. J. D. Barrow, "Sudden future singularities", Class. Quantum Grav. 21, L79 (2004), [arXiv:gr-qc/0403084](https://arxiv.org/abs/gr-qc/0403084).
33. T. Padmanabhan, "Emergence and expansion of cosmic space as due to the quest for holographic equipartition" (2012), [arXiv:1206.4916](https://arxiv.org/abs/1206.4916).
34. D. A. Easson, P. H. Frampton, G. F. Smoot, "Entropic accelerating universe", Phys. Lett. B 696, 273 (2011), [arXiv:1002.4278](https://arxiv.org/abs/1002.4278).
35. A. G. Riess et al., "A comprehensive measurement of the local value of the Hubble constant with 1 km/s/Mpc uncertainty from the Hubble Space Telescope and the SH0ES team", ApJ Lett. 934, L7 (2022), [arXiv:2112.04510](https://arxiv.org/abs/2112.04510).
36. P. S. Kumar, B. D. Pandey, U. K. Sharma, Pankaj, "When the future decides the present: a consistency test for new Tsallis holographic dark energy" (2026), [arXiv:2611.35025](https://arxiv.org/abs/2611.35025).
37. D. J. Eisenstein, W. Hu, "Baryonic features in the matter transfer function", ApJ 496, 605 (1998), [arXiv:astro-ph/9709112](https://arxiv.org/abs/astro-ph/9709112).
38. A. Vikman, "Can dark energy evolve to the phantom?", Phys. Rev. D 71, 023515 (2005), [arXiv:astro-ph/0407107](https://arxiv.org/abs/astro-ph/0407107).
39. Planck Collaboration, "Planck 2018 results. VI. Cosmological parameters", A&A 641, A6 (2020), [arXiv:1807.06209](https://arxiv.org/abs/1807.06209).
40. W. J. Wolf, C. García-García, D. J. Bartlett, P. G. Ferreira, "Scant evidence for thawing quintessence", Phys. Rev. D 110, 083528 (2024), [arXiv:2408.17318](https://arxiv.org/abs/2408.17318).
41. D. Rubin et al., "Union through UNITY: cosmology with 2,000 SNe using a unified Bayesian framework" (2023), [arXiv:2311.12098](https://arxiv.org/abs/2311.12098); data from the [Union3 release](https://github.com/rubind/union3_release).
42. E. N. Saridakis, K. Bamba, R. Myrzakulov, F. K. Anagnostopoulos, "Holographic dark energy through Tsallis entropy", JCAP 12, 012 (2018), [arXiv:1806.01301](https://arxiv.org/abs/1806.01301).
43. A. V. Astashenok, A. S. Tepliakov, "General constraints on Tsallis holographic dark energy from observational data", Phys. Dark Univ. 47, 101747 (2025), [arXiv:2410.00597](https://arxiv.org/abs/2410.00597).
44. A. Al Mamon, G. Leon, S. Saha, A. Paliathanasis, "Observational constraints on Barrow holographic dark energy coupled with a non-cold dark matter component from DESI DR2" (2026), [arXiv:2608.23585](https://arxiv.org/abs/2608.23585).
45. A. V. Astashenok, A. S. Tepliakov, "Tsallis holographic dark energy with varying gravitational constant vs ΛCDM: a comparative outlook" (2026), [arXiv:2608.23592](https://arxiv.org/abs/2608.23592).
46. J. Ding, E. Gwynne, "The fractal dimension of Liouville quantum gravity: universality, monotonicity, and bounds", Commun. Math. Phys. (2020), [arXiv:1807.01072](https://arxiv.org/abs/1807.01072).
47. E. Gwynne, J. Pfeffer, "Bounds for distances and geodesic dimension in Liouville first passage percolation", Electron. Commun. Probab. 24 (2019), [arXiv:1903.09561](https://arxiv.org/abs/1903.09561).
