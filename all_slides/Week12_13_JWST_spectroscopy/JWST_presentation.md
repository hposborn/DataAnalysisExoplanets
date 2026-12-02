---
title: "Project 1 - Exoplanet atmospheric measurements"
---
[contents]

---
[P "Exoplanet atmospheres - Theory"]

### Temperature
- Dominated by stellar flux (i.e. little internal energy) [+]
- We can derive the total flux arriving onto a planet from the stellar luminosity ($L = 4 \pi R_s^2 \sigma T_s^4$) and inverse square law ($E_{\rm in, p} = L\frac{\pi R_p^2}{4 \pi a_p^2}$).[+]
- Planetary **albedo** also important: Earth $A=0.3$ (i.e. 30\% reflected, 70% absorbed), but hot planets have $A<0.1$[+]
- The energy out is then $E_{\rm out, p} = L_p = 4 \pi R_p^2 \sigma T_p^4$[+]
- Balancing fluxes gives $ 4 \pi R_p^2 \sigma T_p^4 = 4 \pi R_s^2 \sigma T_s^4 \frac{\pi R_p^2}{4 \pi a_p^2} (1-A) $, and cancelling/rearranging gives: $ T_p =  \sqrt[4]{\frac{R_s^2 T_s^4 (1-A)}{4 a_p^2}} = T_s \sqrt{\frac{R_s}{a}} \sqrt[4]{\frac{(1-A)}{4}} $[+]

-v-

### Scale Height

- Assuming hydrostatic equilibrium, pressure decreases with height $P = nkT = P_0\exp{-\frac{z}{H}}$.[+]
- The puffiness of the atmosphere is governed by $H$ the scale **height**[+]
- This is defined by $H ≡ \frac{k_B T}{\mu g}$, meaning more expanded atmospheres can be due to:[+]
  - Highest temperature atmospheres ($T$)[+]
  - Lower mean molecular weight ($\mu$, i.e. H-He$=2.3$, CO$_2=48$)[+]
  - Lower surface gravity ($g$)[+]

-v-

### Pressure–Temperature (P–T) Profiles

- The simplest assumption for atmospheric temperature is that it is constant with altitude/pressue (i.e. **isothermal**). But this is only true over a narrow altitude range.[+]
- In reality, atmospheres have vertical thermal gradients which are important to model scale height, chemical equilibrium and cloud condensation.[+]
  - In general, atmospheres cool with altitude either in **radiative** or **convective** zones[+]
  - Occasionally strong high-altitude absorbtion causes a thermal **inversion**[+]
- P-T profiles are typically parameterised when modelling spectra:[+]
  - **Semi-analytical fits** e.g. "Guillot profile" parameterising internal heat, irradiation, & optical-to-infrared opacity ratios.[+]
  - **Flexible fits** e.g. using layers / knots / splines to explore wider range of possible $P-T$ space[+]

-v-

### Pressure–Temperature (P–T) Profiles

[i=Atmospheric-P-T-profiles-of-WASP-39b-for-finite-T-int-values-of-400-500-and-600-K-for-3667345166.png]

-v-

### Opacity & atmospheric depth

- Optical depth, $\tau = \log{\frac{F_{\rm in}}{F_{\rm trans}}}$, determines how much light passes through a medium:[+]
  - $\tau << 1$ = "optically thin"; $\tau >?> 1$ = "optically thick".[+]
- The exponential density increase with depth means that almost all absorption of a light ray happens during a ray's closest/tangential approach (i.e. $z_{\rm{min},\nu}$)[+]

[ifull=transit_scaleheight_apjac7c09f3_lr.jpg]

-v-

### Atmospheric depth

- The ray stays in that dense near-tangent zone over a path length which scales with atmospheric scale height $H$, giving $\tau_\nu \propto H\, n_0 \sigma_\nu e^{-z_{\rm{min},\nu}/H}$ (assumes number density varies as $n = n_0\exp{-z/H}$ - isothermal assumption).[+][+]
- Hence a transit observation:[+]
  - Probes effectively only one scale height of the atmosphere ($\tau_\nu \propto \exp{-z_{\rm{min},\nu}/H} = 1$)[+]
  - The exact depth light can reach depends on the (wavelength-dependent) opacity $\sigma_\nu$ (\frac{z1 − z2}{H} = \log{\frac{\sigma_1}{\sigma_2}}$[+]

-v-

## Absorption Opacities & Line Lists

- We need to understand how each molecule/absorber interacts with light (as a function of wavelength, but also T/P). [+]
- This requires cross sections $\sigma_\nu(P, T)$ for **all** active gases/ions (e.g. $\text{H}_2\text{O}, \text{CO}_2, \text{CO}, \text{CH}_4, \text{NH}_3, \text{SO}_2, \text{Na}, \text{K}, \text{H}^-$). [+]
- Now mostly computed via **ab initio quantum mechanics** to map $10^9$-$10^12$ rovibronic transitions (line positions $\nu_{ul}$, Einstein $A_{ul}$, lower-state energies $E''$). Examples include [ExoMol](https://www.exomol.com/), [HITEMP](https://hitran.org/), [HITRAN](https://hitran.org/), [VALD](https://vald.astro.uu.se/) [+]
- These line-lists then need **broadening** for Doppler (thermal) + Lorentzian (pressure/collisional) effects into Voigt profiles[+]
- Line-by-line $\sigma_\nu(P,T)$ is computationally heavy, so models precompute **opacity sampling** grids or **correlated-$k$** tables (e.g. [helios-k](https://github.com/exoclime/HELIOS-K), [ExoTransmit](https://github.com/elizakempton/ExoTransmit)) [+]

-v-

## Absorption Opacities & Line Lists

[i=Opacity-cross-sections-in-the-1-to-5-i-i14m-region-for-H-2-O-in-LTE-and-non-LTE-at-3105170930.png]

<!--- The effective radius 
- $z_{\rm{min},\nu}$ varies with wavelength due to opacities-->

<!--- 
- The scale height, which details the exponential drop in density, directly influences how deep light rays pass.
-  
- Light passing through a planet does so in a ring around the "terminator".
- 
  - The height ($z_{\rm min}$) that an atmosphere turns from optically thick to thin determines where transmission spectroscopy can probe.
  - 
  - We can think of some ray approaching to a tangent point at radius $r_0 = R_p + z_{\rm min}$.
  - We can integrate the path from infinity to the tangent point
  - The full optical depth is $\tau_{\nu} = 2 \int_z^R n \sigma_\nu ds$
  so $\tau_\nu = 2 \sigma_\nu n_0 \int_z^R \exp{-r/H} ds$
### Radiative Transfer

- Foundation of spectroscopy:
  - Computes the change in intensity, $I$, of some beam of light through a medium (extended along $z$ direction), as a function of wavelength $\lambda$: $\frac{d I}{dz} = -\kappa I + \epsilon$
  - $\kappa$ is the absorption coefficient, $\epsilon$ is the emission coefficient
  - For planets, we use a plane-parallel form with z as vertical altitude, $\mu = \cos{\theta}$ (1 for surface normal, 0 for perpendicular), optical depth $\tau$ defined by $d\tau = -\kappa dz$
-->

-v-

## Chemical composition 1) Elemental inventory

- The bulk elemental composition of the planet is fundamentally important[+]
- **Metallicity** ($\text{[M/H]}$ or $Z$): the abundance of metals (elements above He) relative to solar.[+]
- **Elemental ratios**: due to formation processes, planets may not have the same element ratios than the Sun or their star. Examples are: $\text{C/O}$, $\text{C/N}$, volatile-to-refractory, etc[+]
  - Different elemental ratios change what molecules are formed, e.g. low $\text{C/O}$ allows $O$-rich molecules (H$_2$O, CO$_2$), while high $\text{C/O}$ results in more CH$_4$, CO, etc.[+]

-v-

## Chemical composition 2) Chemical Equilibria

- At reasonable temperatures / pressures (i.e. fast reaction timescales), gas settles into **thermochemical equilibrium**.[+]
- Different molecules are preferred at different P/T conditions:[+]
  - For giant planets, we see trends from CO, to CO$_2$ and CH$_4$. [+]
  - NH$_3$ is another molecule only seen at cooler temperatures[+]
- Phase changes can cause **condensation**, removing a molecule from gas-phase absorption and/or creating clouds/haze particles which can mute spectral features.[+]
  - K2-18b features no H$_2$O which could be due to probing layers above condensed H$_2$O clouds.[+]
- Extreme temperatures can **dissociate** and **ionize** molecules, meaning neutral atoms ($\text{Na}$, $\text{K}$, $\text{Fe}$) and ions ($\text{Fe}^+$, $\text{H}^-$) dominate opacities in spectra.[+]

-v-

## Chemical composition 2) Chemical Equilibria

- External energy sources may cause atmospheres not in equilibria (i.e. requiring "non-local thermodynamic equilibrium"; non-LTE considerations)[+]
  - One example is **photo-chemistry**, i.e. the ability of high-energy stellar photons to create unexpected particles. [+]
    - The first JWST observations revealed an unexpected detection of SO$_2$ due to photo-chemistry.[+]
  - Another example is vertical mixing ($K_{zz}$) which can produce chemistry more akin to hotter/high-P deeper layers than expected. [+]


-v-

### Chemical composition 2) Chemical Equilibria

- Chemical equilibrium means molecular abundances vary with pressure (also modelling a P-T profile):

[i=volume_mixing_ratio_example.jpg]

-v-

## Clouds, Haze & Scattering

- **Clouds** (Condensation): Gas condensates (silicates, salts, ices) with concentration shaped by vertical mixing ($K_{zz}$) vs. gravitational settling ($f_{\text{sed}}$).[+]
- **Scattering Regimes** depends on particle size $d$:[+]
  - **Small grains** ($2\pi d \lesssim \lambda$): Stronger extinction at shorter wavelengths—steep blue/optical slopes that can mimic or add to Rayleigh scattering.[+]
  - **Large grains** ($2\pi d \gg \lambda$): Nearly wavelength-independent ("grey") opacity across the infrared—flattening or muting molecular absorption peaks.[+]
- **Hazes** (Photochemistry): UV photons dissociate parent gases ($\text{CH}_4$, $\text{NH}_3$, $\text{CO}_2$, $\text{H}_2\text{S}$) high up, forming organic or sulfur aerosols lofted aloft.[+]
- **Spectroscopic Impact**: High cloud decks mask deeper gas layers and can bias 1D retrievals when terminators have patchy clouds or morning–evening asymmetries.[+]
  - Muted spectral features from clouds can mimic muted spectral features from high $\mu$ (i.e. small $H$)[+]

-v-

## 3D effects

- Temperature varies around a planet, e.g. thermal gradients day–night, equator–pole, and morning–evening limb.
- **Heat Redistribution Efficiency ($\epsilon$)**: Parameterizes how much stellar energy absorbed on the dayside is transported to the nightside.[+]
  - Ultra-hot Jupiters ($T_{\rm eq}>2000K$) have low $\epsilon$: extreme $T$ shortens the radiative cooling timescale ($\tau_{\text{rad}} \propto T^{-3}$) below the horizontal advection/wind timescale ($\tau_{\text{adv}}$). Gas radiates heat away before day-to-night transport can evenly mix it.[+]
- **Equilibrium Chemistry Across the Limb**: Temperature swings across the terminator shift chemical equilibria e.g. $\text{CO} \to \text{CH}_4$ in hotter regions, $\text{H}_2 \to 2H$, and molecules into atoms/ions on the hot dayside that can recombine along cooler limbs/nightside.[+]
- **Morning vs. evening limb asymmetry**: Different temperatures and compositions on the leading vs. trailing terminator alter scale height ($H = k_B T / (\mu g)$) and line strengths/Doppler shifts.[+]
- **Clouds & hazes**: Cooler limbs or morning terminators reach condensation thresholds more easily, creating patchy clouds or slopes that partially mute features and bias 1D retrievals. [+]

---
[P "Spectroscopic observations"]

## Transmission spectroscopy

- We saw in project 2 how we can precisely measure radii of transiting planets through the area of star they block. [+]
[ism=TransitGeometryP0.png]

-v-

## Transmission spectroscopy

- Atmospheric scale height is the fundamental length scale probed in transmission spectroscopy. [+]
- This is therefore directly measured via changes in the implied planetary radius with wavelength (i.e. $R_p ± H$). [+]
- The scale height $H$, modulates observed transit depth via a difference in projected transit area $A$: $\delta = \deltaA/A = \frac{2\pi R_P H}{}\pi R_s^2$. [+]
- Constraints on $H$ requires an equilibrium temperature (from planetary orbit), a surface gravity (from precise mass & radius), and mean molecular weight ($\mu\approx2.3$ for gas giants, unknown for other planets) are required to estimate $H$.[+]
- If the precision of radii measured across multiple wavelengths is sufficient to resolve changes on the order of the scale height, transmission spectroscopy will reveal variation due to atmospheric absorption. [+]

-v-

## Estimaing tranmission spectroscopy S/N

- We have seen that the scale height gives us the expected feature amplitude (in km, but also in terms of transit depth, i.e. ppm)[+]
- We also need to compute some photometric precision which can be achieve with a telescope in a given wavelength (e.g. JWST/NIRSpec at 3.4-3.5$\mu$m)[+]
  - This is fundamentally related to the stellar flux in that wavelength (typically 2MASS JHK bands for JWST)[+]
- Hence we can estimate the expected transit SNR given some guess on mean molecular weight $\mu$.[+]
- This was done for all planets for JWST, and is known as the "Transmission Spectroscopy Metric" [TSM, Kempton 2018](https://arxiv.org/abs/1805.03671): [+]
  - ${\rm TSM} \propto \frac{R_p^3 T_{\rm eq}}{M_p R_∗^2}\times10^{−m_J/5}$[+]

-v-

## Spectral extraction

- Transmission spectroscopy data begins as a 3D (pre-calibrated) data cube:[+]
  - N images (taking duration $N_{\rm exp} \times t_{\rm exp} \sim 2t_{\rm dur}$)[+]
  - 2D image each of which contains a spectrum (potentially in multiple orders)[+]

[ism=https://exotedrf.readthedocs.io/en/latest/_images/content_notebooks_tutorial_niriss-soss_29_0.png]

- Apply noise model to separate e.g. bakground & extract a spectrum [+]
- Result: 2D dataset of $N_{\rm exp} \times N_{\rm bins}$ [+]

-v-

## Light-Curve Fitting

- **White-light curve fit:**
  - Sum $F(\lambda, t)$ across $\lambda$[+]
  - Fit transit model (e.g. `batman`, [Kreidberg 2015](https://arxiv.org/abs/1507.08285)) + systematics/limb darkening[+]
  - Derive best-fit for orbital geometry ($t_0, a/R_\star, i, b$) [+]
- **Spectroscopic light curves:**:[+]
  - Bin $F(\lambda, t)$ into $\Delta\lambda$ channels[+]
  - Shared orbital parameters are fixed[+]
  - Transit depth fitted channel-by-channel including limb darkening + detrending $(R_p/R_\star)^2(\lambda)$ [+]
- **End-to-end JWST pipelines:** [+]
  - [`Eureka!`](https://arxiv.org/abs/2207.03585) (Bell et al. 2022)[+]
  - [`supreme-SPOON` / `exoTEDRF`](https://arxiv.org/abs/2301.00850) (Radica et al. 2023)[+]
  - [`FIREFLy`](https://arxiv.org/abs/2210.12847) (Rustamkulov et al. 2022)[+]
  - [`Tiberius`](https://tiberius.readthedocs.io/en/latest/) (Kirk et al. 2023).[+]

-v-

## Light-Curve Fitting


[ifull=LimbDarkeningGradientWL.png]

- 

-v-

## Emission spectroscopy & phase curves
[i=emission_spec_gif_v2-2351029027.gif]

-v-

## Emission spectroscopy & phase curves

- For extremely close-in & hot planets, we can also observe light emitted/reflected from the planet itself during **secondary eclipse** [+]
- This allows the temperature and molecular abundances of the hot dayside to be measured (often revealing inversions)[+]
- Can be performed on planets without any atmosphere (e.g. the ["hot rocks survey"](https://arxiv.org/html/2503.19772v1))[+]

[ism=K2141b_surface_composition.png]

-v-

## Emission spectroscopy & phase curves
- We can also monitor a full planetary **phase curve** (i.e. as a function of orbital angle), even producing 3D exoplanetary maps which often reveal **hotspot offsets**

[i=Stevenson_KEPLER_WASP_43b-766032386.gif]

-v-

## HST

- 2.4m telescope in LEO observing in UV, visible & NIR.[+]
- First ever measurement of exoplanetary atmosphere - [atomic Na in HD209458b in 2001](https://arxiv.org/abs/astro-ph/0111544)[+]
- WFC3, observing in 1.1-1.7$\mu$m regime, was the most-used instrument for spectroscopy pre-JWST.[+]
  - Enabled detections of water[+]
  - Focussed on hot Jupiters[+]
- STIS (0.3-1.0$\mu$m) also provided haze slopes and Na/K detections.[+]
- Systematics due to space-angle orbit and detector limit precision.[+]

-v-

## HST

[i=HST_HJ_survey_sci16009b-3417303688.jpg]

+ Spitzer also often used for 3.5 & 5$\mu$m measurements pre-2018.[+]

-v-

## JWST

- 6.5m mirror performing spectroscopy across 4 instruments in near & mid-infrared (0.6-15$\mu$m)[+]

[ifull=https://exoctk.stsci.edu/pandexo/static/img/pec_res.jpg]

-v-

## JWST

- All four instruments (NIRISS, NIRCam, NIRSpec and MIRI) can be used for transmission spectroscopy[+]
- NIRSpec (esp low-res "Prism" and high-res "G395H" modes) most commonly used as 2.7-5.1$\mu$m contains important molecular absorption (CH$_4$, etc).[+]
- NIRISS/SOSS (0.6-2.8$\mu$m) best for constraining water[+]
- IR detectors add some complexity as read-outs occur multiple times during flux accumulation ("up the ramp") before being reset.[+]

-v-

## JWST 

[i=https://assets.science.nasa.gov/dynamicimage/assets/science/missions/webb/science/2022/11/STScI-01H32P2N5S5JQQZRM8VQT7MEYZ.png]

---
[P "Exoplanet retrievals"]

- We cannot directly measure atmospheric properties from our observation[+]
- But we can build a parameterised forward model of the physical (e.g. P-T profile) + chemical (abundances, clouds, etc) state of the atmosphere, and use the data to constrain allowable parameter ranges. [+]
- Review of foundations: [Madhusudhan (2018)](https://arxiv.org/abs/1808.04824) and codes: [MacDonald & Batalha (2023)](https://arxiv.org/abs/2303.12925) [+]

-v-

## Forward Model Ingredients

- **Chemistry:**[+]
  - Free retrievals fit log mixing ratios ($\log X_i$) for any absorbers[+]
  - Equilibrium retrievals assume thermochemical equilibria and constrain relative chemical abundances, only fitting metallicity ($[\text{M}/\text{H}]$), and elemental ratios (e.g. $\text{C/O}$) [+]
- **P–T Profile:** [+]
  - Parametric radiative models (e.g. Guillot) or flexible knot/spline grids across pressure levels [+]
- **Clouds & Hazes:** [+]
  - "Grey" cloud decks, slab clouds, scattering power laws, Mie microphysics, etc [+]
- **Reference radius & Geometry:**[+]
  - Transit reference radius $R_{p,\text{ref}}$ at $P_{\text{ref}}$; limb/dayside/phase geometry [+]

-v-
## Degeneracies & Modeling Pitfalls

- **Cloud–metallicity–gravity degeneracy:** High clouds mute lines similarly to higher mean molecular weight $\mu$ or higher $g$ [+]
- **1D vs. 3D limb bias:** Morning vs. evening terminator $T$/cloud asymmetries skew 1D retrieved $T$, $\text{C/O}$, and abundances [+]
- **Stellar contamination:** Unocculted spots/faculae or transit light-source effects can mimic slopes or absorption features [+]
- **Model misspecification:** Over-rigid P–T or cloud priors bias posteriors; high-res/JWST broad bands help break degeneracies [+]

## Modern Retrieval Frontiers

- **Broadband JWST + high-res cross-correlation:** Simultaneous $\text{H}_2\text{O}$, $\text{CO}_2$, $\text{CO}$, $\text{CH}_4$, $\text{SO}_2$ tightens $[\text{M}/\text{H}]$ & $\text{C/O}$ [+]
- **2D/3D & phase-resolved retrievals:** Separate dawn/dusk limbs or orbital phase angles to capture circulation and patchy clouds [+]
- **Simulation-based inference (SBI):** Amortized neural posterior estimation speeds up costly forward models — see [Vasist et al. (2023)](https://arxiv.org/abs/2302.04319) [+]

-v-

## Common Exoplanet Retrieval Frameworks

- **[petitRADTRANS](https://petitradtrans.readthedocs.io/):** Python radiative transfer & retrieval suite ([Mollière et al. 2019](https://arxiv.org/abs/1904.11504); [Nasedkin et al. 2024](https://doi.org/10.21105/joss.05875)) — supports transmission, emission, multiple scattering, clouds, and low/high-res spectra [+]
- **[TauREx 3](https://arxiv.org/abs/2105.05666):** Modular, extensible retrieval framework ([Al-Refaie et al. 2021](https://doi.org/10.3847/1538-4357/ac0252)) with plug-in chemistry, cloud, and stellar/instrument modules [+]
- **[POSEIDON](https://doi.org/10.21105/joss.04873):** Multidimensional transmission & emission retrieval code ([MacDonald 2023](https://doi.org/10.21105/joss.04873)) built for 2D/3D limb & terminator asymmetries, patchy clouds, and stellar activity [+]
- **[PLATON](https://github.com/ideasrule/platon):** Fast, accessible open-source retrieval code ([Zhang et al. 2019](https://arxiv.org/abs/1811.11761), [2020](https://doi.org/10.3847/1538-4357/aba1e6); [PLATON 7](https://arxiv.org/html/2611.26680v1)) with GPU/accelerated sampling & two-limb support; code catalog in [MacDonald & Batalha (2023)](https://arxiv.org/abs/2303.12925) [+]
- **[ExoSkryer](https://exo-skryer.readthedocs.io/en/latest/):** Retrieval suite build for 3D GCMs and JAX-accelerated [Lee et al. (2026)](https://arxiv.org/html/2602.19687v2) [+]
- - **[BeAR](https://daniel-kitzmann.github.io/beardevdoc/index.html):** GPU-accelerated low- and high-res retrievals [Wang et al. (2026)](https://arxiv.org/html/2611.08489v1) [+]

---

[P "Case studies"]

## WASP-107 b (Sing et al)

- Observed with JWST NIRSpec[+]
- Retrieval shows lots of CO$_2$, plus some H$_2$O and minimal CH$_4$[+]

[i=Sing_WASP107b_retrieval.png]

-v-

## WASP-107 b (Sing et al)
- Lack of CH$_4$ puzzling - 3 order of magnitude less than expeted in equilibrium chemistry case![+]
- Implies additional physical process not accounted for... vertical mixing ($K_{zz}$)[+]

[i=Sing_WASP107b_equilibrium_chemistry.png]

-v-

## K2-18b (the infamous sub-Neptune)

- Pre-JWST, Prof. Madhusudhan claimed all warm & temperate sub-Neptunes were potentially habitable "Hycean" (Hydrogren+Ocean) planets... which was refuted by many papers/experts/etc
- JWST observations (NIRISS+NIRSpec) saw [methane, CO2 & "carbon-bearing molecules"](https://iopscience.iop.org/article/10.3847/2041-8213/acf577) which he claimed as biosignatures

[ism=k218_Madhu_apjlacf577f3_lr.jpg]

-v-

## K2-18b (the infamous sub-Neptune) - issues

- Detection claim was "2.8$\sigma$", which is less than the typical claim of detection ($3\sigma$).[+]
- The conversion from Bayes Factor -> $\sigma$ significance [is incorrect](https://arxiv.org/html/2510.00169v1) and only implies a maximum (i.e. $\lesseq 2.8\sigma$).[+]
- The absorption of DMS occurs across almost all of one detector, and JWST detectors typically show an "offset" (which he fixed to zero).[+]
- Other analyses [could not replicate the result](https://www.aanda.org/articles/aa/full_html/2025/08/aa55580-25/aa55580-25.html).[+]
- His retrievals included standard molecules, and a single complex molecule: DMS. Further retrievals showed many molecules with carbon-carbon bonds replicate result[+]
- Time will tell... But most of the exoplanet atmosphere field is united in critism of Madhu for over-hyping results.[+]

---
[P "The Project"]

### Goals

- Develop intuition of:
  - How transmission spectroscopy (and atmospheric retrievals) work
  - Which planets are best suited
  - What physics is important
  - What we can actually measure using this method
- Access atmospheric spectra derived from space-based observations
- Apply some Bayesian model comparison to select

-v-

## Which observations to use

- JWST transmission spectroscopy data is definitely the highest SNR data and largest wavelength range, and therefore I would only recommend using this.[+]
- HST/Spitzer/etc are all much more systematics-dominated.[+]
- Emission/phase curve data has much more in-depth physics[+]
- Estimations of JWST SNR exist as the "Transmission Spectroscopy Metric" (combination of scale height, expected $\mu$, stellar brightness, and JWST SNR) [+]

-v-

## Model comparison

- We will want to assess how significant is a detection of a specific molecule.[+]
- The easiest angle is leave-one-out retrievals using all-but-one molecule and computing the Bayes Factor between models with and without.[+]

-v-

## Data & Data Access

- Published reduced transmission spectra are available on the [NASA Exoplanet archive](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/atmospheres/nph-firefly?atmospheres&facility=%27%JWST%%27&spec_type=%27transmission%%27).
- However, there is no API/TAP access (except to see which data **exist**).
- You will need to manually download spectra (the Exoplanet archive gives a `wget` line) and put them into the requisite folder for the analyses to run.

-v-

## Speeding up retrievals

- Sampling retrieval models can be **slow**, especially with large numbers of parameters and high resolution input data.[+]
- You will also want to iterate on analysis decisions (e.g. equilibrium or free chemistry, certain priors, etc) which will require multiple full runs.[+]
- Ideas to speed things up:[+]
  - Bin your data. You dont need $R=3500$ (e.g. G395H). $R\sim250$ is probably fine.[+]
  - Isothermal atmosphere (e.g. reduce PT complexity)[+]
  - Free abundances using limited molecular absorbers (H$_2$O, CO, CO$_2$, CH$_4$, grey clouds)[+]
  - Fix planetary radius & gravity[+]
  - Use retrieval tool designed for speed (e.g. jax-based ExoSkyrer, or PLATON)[+]

-v-

### Using Elsie's ExoSkyrer

- Need to install from [Github](https://github.com/ELeeAstro/Exo_Skryer) using `git clone https://github.com/ELeeAstro/Exo_Skryer`
- You can find some [documentation and excamples on readthedocs](https://exo-skryer.readthedocs.io/en/latest/).
- Need to add a local environment variable: `export EXO_SKRYER_DIR="/path/to/ExoSkyrer"`
- Need to download custom opacity data files from [gdrive link](https://drive.google.com/drive/folders/1qmTAwizPOZATYvrOeXSDHTKKhxpi-LKA) for each and every molecule in the model, and put them in the equivalent path

-v-

### The example script

### `retrieval_exoskryer.py`

- Replaces three separate scripts (with PLATON,  ExoSkryer & Custom back-end) with a single ExoSkryer back-end
- Sophie has contributed a webscraper to access Exoplanet Archive data
- The script also plots spectral contributions for each molecule, and the posterior "corner plots"
- You should be able to select a planet using `planet="HATS-6 b"`, and the instrument using `instrument="PRISM"` (combined instruments is possible via `instrument="NIRSpec,NIRISS"`)
  - These can also be initialised as a script, e.g. `python retrieval_exoskryer.py --planet "HATS-6 b" --instrument "NIRSpec,NIRISS"`.
- One key aspect is going to be **Bayesian model comparison**. The log evidence $\log{Z}$ should favour the "best" model.
- The script includes tests for individual molecules (or removing one), a haze slope, stellar contamination, and equilibrium chemistry.

-v-

## Project ideas

- Does changing the spectral resolution produce different retreived abundances?
- Compare free & equilibrium retrievals for **WASP-39b** - is the atmosphere in equilibrium?
- Find carbon species in sub-Neptune **TOI-270d** - does ethane/C2H2 improve your fit?
- Use retrievals of young planets **V1298 Tau b** or **HIP 67522 b** to derive logg (and therefore planet mass)?
- How much water is in the atmosphere of sub-Neptune **K2-18b**?
- Perform retrievals on successive transits of the same planet (and/or different spectral extractions); are the results consistent?
- Can you derive atmospheric abundances (e.g. H$_2$O on GJ9827d, metallicity on giants) which help constrain interior structure models?

---
