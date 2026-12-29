# Methods

Each item names its source and the file that implements it. "Ported" means translated from the
published Fortran; "new" means written for aktina. The README opens with a one-table summary. **Section 9 lists everything that is original, with its evidence and its doubts.**

## 1. Gas optics: ecCKD (ported, `src/ecckd.rs`)

The default since version 0.5.0. ecCKD (Hogan & Matricardi 2022) reorders the spectrum by absorption strength and needs only 32 g-points for solar radiation
(0.2-40 µm: 25 in the near-infrared beyond 0.7 µm, one each for red, green and blue, four in the ultraviolet) and 32 for thermal radiation. The optical depth of a layer is a sum over gases,

    τ_g = N [ k_bg(T, p) + x_H₂O k_H₂O(T, p, x_H₂O) + x_O₃ k_O₃ + x_CO₂ k_CO₂ + (x − x_ref) k for CH₄ and N₂O + CFCs ]

with N the moles of air per area and k linear in T and ln p, and for water vapour in ln x. The tables are those of ecRad: `ecckd-1.4_sw_climate_rgb-32b` and
`ecckd-1.0_lw_climate_fsck-32b`. Against line-by-line fluxes the rms error is 0.3 W m⁻² at the ground for solar radiation (RRTMGP: 1.2), with 3.5 times fewer g-points.

The bands end exactly at 0.7 and 0.4 µm, so visible and near-infrared albedo, PAR and UV need no approximation. The aerosol tables of RRTMGP
(14 and 16 bands) are averaged to the g-points with the spectrum each g-point represents.

### Alternative: RRTMGP (ported, `src/gas_optics.rs`, `gas_tables: "rrtmgp"`)

RRTMGP splits 820-50000 cm⁻¹ (0.2-12.2 µm) into 14 bands and 112 g-points. For each layer and
g-point, the absorption coefficient is interpolated in temperature, ln p and the binary species
parameter

    η = N₁ / (N₁ + r N₂),   r = χ₁ʳᵉᶠ(T) / χ₂ʳᵉᶠ(T)

for the two key species of the band, plus minor species and the water vapour continuum (scaled by
density) and Rayleigh scattering. Gases: H₂O, O₃, CO₂, CH₄, N₂O, O₂, N₂; the low-level interface takes
all 19 gases of the k-distribution. Pincus, Mlawer & Delamere (2019).

The solar spectrum is the one supplied with RRTMGP (NRLSSI2), scaled to the chosen total irradiance
(default 1361 W m⁻²). `set_solar_variability` accepts facular and sunspot indices.

## 2. Clouds (tables ported, bulk interface new, `src/particles.rs`)

Droplets: Mie theory; ice: the general habit mixture of Baum et al. (2014), both as distributed with ecRad at about 400 wavelengths. `tools/convert_coefficients.py` averages them to the
g-points, extinction as for thin and single-scattering albedo as for thick cloud (Edwards & Slingo 1996), as ecRad does. Radii of 1-50 µm (water) and 5-60 µm (ice) are possible. With
RRTMGP gases, the cloud tables of RRTMGP are used. Satellites give an optical depth at 0.6 µm, so the water path is derived from it:

    W = τ₀.₆ / k_ext(band 0.44-0.63 µm, rₑ)

and the other spectral intervals follow from W. Each cloud type is a uniform layer between its top and
base pressure, with water in proportion to layer mass.

## 3. Aerosol (new for column input; MERRA-2 species tables ported)

Column AOD, single-scattering albedo, asymmetry and Ångström exponent, at 0.55 µm. The vertical distribution is exponential (default 2 km) or user weights.

- **Without types:** AOD follows the Ångström law, the other two are constant with wavelength. In Rust, any number of wavelengths can be given instead.
- **With the optical depth of each type** (dust, sea salt, sulfate, organic and black carbon): the RRTMGP tables for MERRA-2 aerosol give the spectral shape of
  extinction, absorption and asymmetry, with the humidity of each layer. The given AOD, Ångström exponent and single-scattering albedo are kept (section 9, O7).
- **Species on layers:** `ParticleOptics::merra_bin` gives layer optics from the 15 MERRA-2/GOCART mass mixing ratios.

## 4. Solar solver: four streams and adding (new code, `src/four_stream.rs`)

Two-stream solvers follow one upward and one downward flux. At low sun over thin cloud or aerosol they send up to 12 % too much light to the ground. aktina follows
radiance along **two directions per hemisphere**, the delta-four-stream method of Liou et al. (1988) with adding (Zhang et al. 2013), which published tests put within about 1 %.

**Phase function.** Henyey-Greenstein moments χ_l = gˡ for l = 1-3. The fraction f = g⁴ is moved into the forward beam (Wiscombe 1977): τ' = τ(1 − ωf), χ_l' = (χ_l − f)/(1 − f).
Rayleigh scattering has χ₂ = 0.1.

**One layer.** With the Gauss points μ = 0.2113, 0.7887, weights w = ½, and v_i = 2π √(w_i μ_i) I_i for the upward (u) and downward (d) light:

    du/dτ = a u − b d − q⁺        X = a − b = D − ω s ∘ (1 + 5 χ₂ P₂P₂)
    dd/dτ = −a d + b u + q⁻       Y = a + b = D − ω s ∘ (3 χ₁ P₁P₁ + 7 χ₃ P₃P₃)

with D = diag(1/μ_i), s_ij = √(w_i w_j / (μ_i μ_j)) and P_lP_l = P_l(μ_i) P_l(μ_j). Even and odd solutions about the middle of the layer give the reflection and transmission matrices

    R + T = 2 (1 + X h(YX))⁻¹ − 1,     R − T = 1 − 2 (1 + Y h(XY))⁻¹,     h(k²) = tanh(kτ/2)/k

h of a 2×2 matrix is α + βM, with α and β from its two eigenvalues k². Only decaying exponentials appear, and thick and conservative layers need no special case.

**Direct beam.** Light scattered out of the beam is a particular solution ∝ exp(−τ/μ₀), corrected with R and T so that nothing enters the layer from outside. Where 1/μ₀ coincides with an eigenvalue, μ₀ is
moved by 3 × 10⁻⁶.

**Adding.** Albedo A becomes a symmetric 2×2 matrix and the upward source B a vector:

    A_l = R + T A (1 − R A)⁻¹ T,     B_l = S⁺ + T (1 − A R)⁻¹ (A S⁻ + t B),     d = (1 − R A)⁻¹ [ T d_above + F₀ (S⁻ + t R B) ]

A Lambertian surface of albedo α is A = 2α e eᵀ, B = 2α e, with e_i = √(w_i μ_i).

*Evidence:* energy is conserved, splitting layers changes nothing (unit tests), and against 16 streams the largest error at any sun height is 1.5 % (two streams: 11.6 %).

### Alternative: two streams (ported, `src/solver.rs`, `streams: 2`)

Particles are delta-scaled with f = g² (Joseph et al. 1976). With
`γ₁ = [8 − ω(5+3g)]/4`, `γ₂ = 3ω(1−g)/4`, `γ₃ = (2−3gμ₀)/4`, `γ₄ = 1−γ₃` (PIFM, Zdunkowski et al. 1980)
and `k² = γ₁² − γ₂²`, each layer has the diffuse and direct reflectances and transmittances of Meador &
Weaver (1980), eqs 14, 15, 25, 26. Layers are joined with the adding equations 9-13 of Shonk & Hogan
(2008), over a Lambertian surface with direct and diffuse albedo.

Two rearrangements (algebraically identical) save time:

- Rdif, Tdif, the albedo below each level and the multiple-reflection factor do not depend on the sun
  and are computed once for all solar angles.
- Upward sources are stored per unit direct beam entering a level. Below the lowest cloud they are
  then the same for every cloud scene and are copied, not recomputed.

`ssr_direct` is the beam **without** delta scaling, to compare with a pyrheliometer. RTE's own
delta-scaled beam is available from `solver::flux_profile`.

## 5. Partial cloud cover

**Cloud types: exact independent columns (new, `src/model.rs`).** Every combination of types allowed by the overlap rule is
solved as its own column and weighted with its exact area. There is no random sampling. Layer properties are computed once
per type, so an extra combination costs only additions.

**Cloud profiles: Tripleclouds (`src/cloud_profile.rs`, `Work::solve_tripleclouds`).** Each layer has a clear, an optically thin
and an optically thick region (Shonk & Hogan 2008). For a fractional standard deviation *f* of cloud water, the thin region covers
half of the cloud (more for f > 1.5) and has the optical depth factor

    s = 0.025 + 0.975 exp(-f (1 + f/2 (1 + f/2)))

while the thick region keeps the mean. The formulae and the overlap matrices are ports from ecRad (Hogan & Bozzo 2018).
Neighbouring layers overlap with the parameter α = exp(-Δz/L), with L = 2.899 - 0.02759 |latitude| km (Shonk et al. 2010) or a given
value; the internal structure uses α². The solver itself was written for this model from the published method.

A cloud *type* with inhomogeneity above zero is split into the same two parts.

**Particle size in profiles.** Liquid: rₑ = (3 LWC / 4π ρ k N)^(1/3) with k = 0.69 over land and 0.77 over ocean (Martin et al. 1994).
Ice: Sun & Rikus (1999) as revised by Sun (2001), with the minimum size of the ECMWF model.

## 6. Averaging over the sun's path (new, `src/solar.rs`)

For fixed atmosphere the flux depends on time only through μ₀, so an interval mean is an integral over
the distribution of μ₀:

    F̄ = S₀ ∫ T(μ₀) dm(μ₀),   dm = (r₀/r)² μ₀ dt / Δt   (sunlit time only)

aktina samples the solar path (every 30 s for hourly, 10 min for monthly means), builds the Gauss
quadrature that belongs to this particular distribution (Stieltjes procedure, Golub & Welsch 1969) and
runs the solver at its nodes. Polynomials in μ₀ up to degree 2n−1 are exact, and so is the incoming flux
for any n. With one node this is the insolation-weighted zenith angle of Cronin (2014); Hogan &
Hirahara (2016) discuss the errors of simpler choices. Defaults: 2 angles up to 3 h, 5 above.

Solar position: Astronomical Almanac formulae (Michalsky 1988). At low sun, slant paths use μ' = √(1224 μ₀² + 1)/35 (Rodgers 1967) to
allow for the curvature of the Earth; the incoming energy always uses the true μ₀.

Open water reflects direct light with 0.037/(1.1 μ₀^1.4 + 0.15) (Taylor et al. 1996) and diffuse light with 0.06.

## 7. Atmosphere (new, `src/atmosphere.rs`)

Either full profiles (MERRA-2, ERA5), or AFGL standard profiles blended by latitude and season on
≤ 31 layers and scaled to the given surface pressure, 2 m temperature, water vapour and total ozone.
There is no sub-arctic summer profile in the source data; mid-latitude summer stands in for it.

## 8. Longwave radiation (`src/longwave.rs`)

**Gas optics (ported).** ecCKD with 32 g-points by default (section 1), including an equivalent amount of CFC-11 for all halocarbons. The alternative
is the RRTMGP longwave tables: 16 bands, 10-3250 cm⁻¹ (3.1-1000 µm), 128 g-points. The Planck function of a
band is tabulated by temperature and shared among its g-points by the Planck fraction, interpolated like the absorption.
Wavelengths above 1000 µm and below 3.1 µm are left out (0.2 % of the emission of a black body at 280 K). Besides the gases of the
solar part, fixed amounts of the main halocarbons are included.

**Transfer without scattering (ported).** Along a direction with cosine μ, a layer transmits t = exp(-τ/μ) and emits with a source that
varies linearly with optical depth between its middle and its edge (Clough et al. 1992):

    S = (1 - t) B_edge + 2 f (B_layer - B_edge),   f = (1 - t) μ/τ - t

The flux is the weighted sum over 1 to 4 directions. Hogan (2024) compares quadratures and finds that the
usual Gauss-Legendre in each hemisphere is the least accurate; aktina uses his Gauss-Jacobi angles, 2 by default.

**Surface.** It emits ε B(T_skin) and reflects (1 - ε) of what arrives, with one emissivity for all bands (default 0.98).

**Scattering (ported).** Clouds and aerosol also scatter longwave. Following Tang et al. (2018), as in RTE, optical depth is scaled to
τ' = τ (1 - ω (1 + g)/2), and light scattered back from the opposite direction is added. With b = τ ω (1 - g)/2 and c = 0.4 b/τ':

    I_out = t I_in + S + c [(1 - t²) I_opposite - t S_opposite - S]

 Cloud water comes from the visible optical
depth, so solar and longwave see the same cloud.

**Partial cloud cover (new).** The same scenes as in section 5: exact combinations of cloud types, and for profiles three regions per
layer with the overlap of Tripleclouds.

**Aerosol.** The 15 MERRA-2 species absorb, emit and scatter, with their size bins and humidity. Column aerosol needs the optical depth of
each type; section 9, O6 and O7, explains how it becomes infrared optics. Without types, column aerosol is transparent in the longwave.

**Clouds in the dark.** Satellites and some reanalyses give no optical depth at night. `night_optical_depth`, a number or a variable, is then
used. The MERRA-2 scripts compute it from the profiles of cloud water (section 9, O15).

**Temperature and humidity between known levels (new, `Atmosphere::pass_through`).** Without full profiles, the difference between
the known value (2 m, 850, 500, 250 hPa ...) and the standard atmosphere is interpolated in ln p and added; humidity uses the ratio. Above hot
ground the temperature may not fall faster than the dry adiabat allows. Total water vapour is restored afterwards.

## 9. What is original in aktina

Everything above is either **ported** (translated line by line from published, open-source Fortran and tested against
it), **published** (equations from the literature, coded here), or **own** (devised for aktina). This section lists the own
parts completely, because nobody else has reviewed them. None of them is a new law of physics. They are numerical
methods, closures and assumptions that connect satellite data to the published radiation code.

"Evidence" is what has been tested. "Not shown" is what a user or reviewer should still doubt.

| | own part | kind | file |
|---|---|---|---|
| O1 | quadrature matched to the sun's path | numerical method | `src/solar.rs` |
| O2 | exact sum over cloud-type combinations | numerical method | `src/model.rs` |
| O3 | reuse of normalised sources and of scenes | speed only, same result | `src/four_stream.rs`, `src/solver.rs` |
| O4 | Tripleclouds solvers, solar and longwave | own code for a published method | `src/solver.rs`, `src/longwave.rs` |
| O5 | profile through a few known levels | closure | `src/atmosphere.rs` |
| O6 | dust particle size from optical depth and mass | closure | `src/model.rs` |
| O7 | infrared aerosol from visible optical depth by type | closure | `src/model.rs` |
| O8 | clouds in the dark | assumption | `app/src/driver.rs` |
| O9 | clouds over high ground | assumption | `app/src/driver.rs` |
| O10 | filling gaps in the albedo | data handling | `app/src/driver.rs` |
| O11 | standard atmosphere for any latitude and day | assumption | `src/atmosphere.rs` |
| O12 | spectral aerosol and PAR from bands | approximation | `src/particles.rs`, `src/model.rs` |
| O13 | fixed constants | assumption | see below |
| O14 | matrix form of the four-stream layer | own algebra for a published method | `src/four_stream.rs` |
| O15 | cloud heights and night optical depth from profiles | closure | `scripts/download.py` |

### O1. Quadrature matched to the sun's path

Section 6 has the equations. The parts are classical: the Stieltjes procedure, Golub & Welsch (1969), and the insolation-weighted
mean angle of Cronin (2014), which is the case n = 1. Own is their combination: the measure is the actual distribution of μ₀ at
that place in that interval, sampled along the real solar path, so sunrise, sunset, season and selected hours are included.
*Evidence:* 5 angles are within 0.04 W m⁻² of a sum over every 10 minutes (`docs/VALIDATION.md`, section 5). *Not shown:* that it
is new. Fixed Gauss angles over the day length are common; a short literature search found no program that builds
them from the insolation distribution, but that is not proof. The method assumes that clouds do not change within a step.

### O2. Exact sum over cloud-type combinations

With cloud types of cover c_i, the sky is cut into the areas of all combinations that the overlap rule allows:

- exclusive: a_i = c_i, clear a_0 = 1 − Σ c_i;
- random: for a set S of types, a_S = Π_{i∈S} c_i · Π_{i∉S} (1 − c_i). Types at the same height never overlap each other;
- maximum: every type covers [0, c_i] of the sky, which is cut at all the c_i.

Each combination is solved as a full column and F = Σ a_S F_S. This is the independent column approximation without random numbers.
*Evidence:* energy closes to rounding error; partial cover equals the weighted mean of its parts (`tests/physics.rs`). *Not shown:*
the true overlap of low, middle and high cloud is not random. That choice, not the sum, is the error.

### O3. Reuse of normalised sources

The upward diffuse source is stored per unit direct beam entering a level. Below the lowest cloud it is then the same for all
scenes. The albedo below each level does not depend on the sun, and is computed once for all angles. In the four-stream solver the scenes are
sorted from the ground up, and each keeps everything below its first difference from the scene before. Results do not change.

### O4. Tripleclouds solvers

The method, the overlap matrices and the thin/thick factors are published (Shonk & Hogan 2008; ecRad). The solvers that
use them were written for aktina. In the longwave solver, for every angle:

1. downward pass through the regions, without scattering; radiance is redistributed at each interface with the overlap matrix;
2. upward pass, with the light scattered up out of the downward field;
3. second downward pass, with the light scattered down out of the upward field.

*Evidence:* ecRad comparison: with the same tables, solar radiation at the ground agrees
within 0.4 W m⁻² rms, and the longwave effect of clouds within 0.5. Separate columns agree within 0.3 W m⁻² (`tests/longwave.rs`). *Not shown:* clear-sky longwave differs from ecRad by
0.7 W m⁻²; the reason was not traced.

### O5. Profile through a few known levels

`Atmosphere::pass_through`. A standard profile T₀(p), q₀(p) is corrected with the known values T_k, q_k at pressures p_k:

    T(p) = T₀(p) + D(p),           D(p_k) = T_k − T₀(p_k)
    q(p) = q₀(p) · exp(R(p)),      R(p_k) = ln(q_k / q₀(p_k))

D and R are linear in ln p between the levels and zero above 100 hPa. Below the lowest known level p_b, the air may not be warmer than a dry
adiabat from there: T(p) ≤ T(p_b) (p/p_b)^0.2857. Then q is scaled to the given total water vapour.
*Evidence:* on 50 columns the rms error of the flux to the ground falls from 12-13 to 5-8 W m⁻². *Not shown:* strong
inversions (polar night, stratocumulus) lie between the levels and are missed.

### O6. Dust particle size from optical depth and mass

At the same visible optical depth, coarse dust has far more effect in the infrared than fine dust. Reanalyses give two column numbers,
optical depth τ_d at 0.55 µm (`DUEXTTAU`) and mass M_d (`DUCMASS`). Their ratio E = τ_d/M_d depends mainly on size. aktina distributes
the mass over the five MERRA-2 size bins (radius r_b = 0.73, 1.4, 2.4, 4.5, 8.0 µm) as

    w_b ∝ s_b r_b^a,     Σ w_b = 1,     Σ w_b k_b(0.55 µm) = E

with the emitted shares s = (0.1, 0.25, 0.25, 0.25, 0.25) and the extinction k_b of the RRTMGP table for MERRA-2 dust. The exponent a is found by
bisection; E falls steadily with a, so there is one solution. Without a mass, E = 700 m² kg⁻¹ is used, near the 770 implied by a global load of
20 Tg and a global optical depth of 0.030 (Kok et al. 2017).
*Evidence:* unique solution, right direction (`tests/longwave.rs`). *Not shown:* the shape of the distribution is assumed. Two different mixtures can have the
same E. The 15 species on layers avoid this closure; a comparison of the two is still to be done.

### O7. Aerosol spectrum from visible optical depth by type

For each type s (dust, sea salt, sulfate, organic and black carbon) with optical depth τ_s and share h_l of layer l:

    τ_s,l(band) = τ_s h_l · k_s(band, RH_l) / k_s(0.55 µm, RH_l)

and likewise for scattering, with the RRTMGP tables for MERRA-2 aerosol and the relative humidity of the layer. h_l is the exponential
profile of the solar part. Organic carbon is taken as hydrophilic and black carbon as hydrophobic. Scattering uses the
rescaling of Tang et al. (2018), which was developed for clouds; applying it to dust is own.
For solar radiation the same relation gives the spectral shape. It is then bent by a power of the wavelength (up to 2 µm) so that the ratio between 0.53 and 0.98 µm is that
of the given Ångström exponent, and scaled to the given optical depth. The absorption of the types is scaled by up to 2 towards the given single-scattering albedo; what is still missing is
spread evenly over the spectrum. *Evidence:* a test checks that these given values hold; the solar spectrum itself was not compared with measurements.

*Evidence for longwave:* against 16-stream DISORT the effect of dust is 2 to 3 % too small (VALIDATION, section 8). Without scattering it would be
26 to 36 % too small at the top of the atmosphere. The size of the effect, 10 to 16 W m⁻² at the top
and 18 to 30 at the ground per unit optical depth, is of the same order as in field studies (16 at the ground, Hansell et al. 2010; 16-20 at
the top, Brindley & Russell 2009). *Not shown:* the height of the dust is not in 2D files. Raising the scale height from 2 to 4 km raises the
effect at the top by 70 %. This is the largest uncertainty.

### O8. Clouds in the dark

Without an optical depth at night, a fixed one is used per type (templates: 8 low, 6 middle, 1 high). Water clouds are nearly black above 5, so this
is safe only for thick water cloud. For high and for thin cloud the choice matters a lot: on 32 columns from pole to pole a fixed value gives an rms error of 31 W m⁻² to space
and 25 at the ground (`--example input_detail`). O15 replaces it where profiles are available.

### O9. Clouds over high ground

Cloud pressures given as constants are for a surface at sea level. With the surface at p_s, and pressures in hPa:

    p' = 200 + (p − 200) (p_s − 200) / (1013.25 − 200)

so clouds move up with the ground and keep their order. *Not shown:* no test against observed cloud heights over mountains.

### O10. Filling gaps in the albedo

Reanalyses leave the albedo empty in the dark, which would lose cells at sunrise and sunset. It is taken from the nearest hour within 3 hours, or
else from the nearest cell to the east or west within 5°. Such cells have low sun and little energy.

### O11. Standard atmosphere for any latitude and day

The AFGL profiles are mixed with weights linear in latitude (tropical to 15°, mid-latitude at 45°, sub-arctic from 60°) and a cosine in
time that peaks on 16 July. Temperature is shifted to the given 2 m value, fading out at 40 % of surface pressure. *Evidence:* solar radiation changes by
0.6 W m⁻² rms against full profiles.

### O12. Spectral aerosol and PAR from bands

Band values of column aerosol are averages weighted with a 5777 K Planck curve. PAR and UV are exact sums of g-points with ecCKD. With RRTMGP, PAR (0.4-0.7 µm) is
0.469 F₁ + F₂ + 0.526 F₃ from the bands 0.345-0.442, 0.442-0.625 and 0.625-0.778 µm; the factors are the shares of
each band inside 0.4-0.7 µm of the same curve.

### O13. Fixed constants

| constant | value | why |
|---|---|---|
| heights of low, middle, high cloud | 900-800, 620-540, 350-250 hPa | typical; not from data |
| effective radius, water and ice | 10 and 30 µm | typical |
| surface emissivity without data | 0.98 | most natural surfaces are 0.93-0.99; bare desert is lower |
| sea-salt mass in the five bins | 0, 0.02, 0.25, 0.5, 0.23 | assumed; the effect of sea salt on longwave is small |
| aerosol scale height | 2 km | common choice |

These can be set in the configuration, except the sea-salt shares. Also fixed in the code: the emitted dust shares (O6) and the amounts of six halocarbons.

### O14. Matrix form of the four-stream layer

The published solutions write the four-stream layer with eigenvectors and boundary-value coefficients. The form with h(YX) in section 4 was derived for aktina from the same equations. *Evidence:* the unit tests and
the comparison with 16 streams, which would show an algebraic error at once. *Not shown:* that nobody has written it this way before.

### O15. Cloud heights and night optical depth from profiles

Two-dimensional files give cover and optical depth of low (below 700 hPa), middle and high (above 400 hPa) cloud, but not the exact height. The
MERRA-2 scripts take it from the 3-hourly profiles of cloud water q_l and ice q_i. Layer k with pressure thickness Δp_k has the grid-mean optical depth

    τ_k = (3/2) (Δp_k / g) [ q_l / (ρ_w r_w) + q_i / (ρ_i r_i) ],     r_w = 10 µm, r_i = 30 µm

Within each type, top and base are the pressures above which 5 % and 95 % of the sum of τ_k lie. The optical depth inside the cloud at night is
Σ τ_k / C, where C is the largest cloud fraction of the type's layers. By day MERRA-2's own optical depth is used. Without cloud water in the profile, the constants of O8 and O13 remain.
*Evidence:* on 32 columns the rms error of the flux to space falls from 20.1 (fixed heights) to 4.5 W m⁻²; shares of 10 and 25 % gave 5.8 and 9.8. The reference is aktina itself with
the complete cloud profile. *Not shown:* that this optical depth agrees with the one MERRA-2's radiation uses; the radii are assumed. Three-hour means blur moving clouds.

## References

- Baum, B. A. et al. (2014), Ice cloud single-scattering property models with the full phase matrix at wavelengths from 0.2 to 100 µm, *J. Quant. Spectrosc. Radiat. Transfer* 146, 123-139
- Edwards, J. M. & Slingo, A. (1996), Studies with a flexible new radiation code. I, *Q. J. R. Meteorol. Soc.* 122, 689-719
- Hogan, R. J. & Matricardi, M. (2022), A tool for generating fast k-distribution gas-optics models for weather and climate applications, *J. Adv. Model. Earth Syst.* 14, doi:10.1029/2022MS003033
- Liou, K.-N., Fu, Q. & Ackerman, T. P. (1988), A simple formulation of the delta-four-stream approximation for radiative transfer parameterizations, *J. Atmos. Sci.* 45, 1940-1947
- Wiscombe, W. J. (1977), The delta-M method: rapid yet accurate radiative flux calculations for strongly asymmetric phase functions, *J. Atmos. Sci.* 34, 1408-1422
- Zhang, F., Shen, Z., Li, J., Zhou, X. & Ma, L. (2013), Analytical delta-four-stream doubling-adding method for radiative transfer parameterizations, *J. Atmos. Sci.* 70, 794-808, doi:10.1175/JAS-D-12-0122.1

- Brindley, H. E. & Russell, J. E. (2009), An assessment of Saharan dust loading and the corresponding cloud-free longwave direct radiative effect from geostationary satellite observations, *J. Geophys. Res.* 114, D23201, doi:10.1029/2008JD011635
- Ginoux, P. et al. (2001), Sources and global distributions of dust aerosols simulated with the GOCART model, *J. Geophys. Res.* 106, 20255-20273
- Hansell, R. A. et al. (2010), An assessment of the surface longwave direct radiative effect of airborne Saharan dust during the NAMMA field campaign, *J. Atmos. Sci.* 67, 1048-1065, doi:10.1175/2009JAS3257.1
- Kok, J. F. et al. (2017), Smaller desert dust cooling effect estimated from analysis of dust size and abundance, *Nat. Geosci.* 10, 274-278, doi:10.1038/ngeo2912
- Clough, S. A., Iacono, M. J. & Moncet, J.-L. (1992), Line-by-line calculations of atmospheric fluxes and cooling rates: application to water vapor, *J. Geophys. Res.* 97
- Hogan, R. J. (2024), What are the optimum discrete angles to use in thermal-infrared radiative transfer calculations?, *Q. J. R. Meteorol. Soc.*, doi:10.1002/qj.4598
- Tang, G. et al. (2018), Improvement of the simulation of cloud longwave scattering in broadband radiative transfer models, *J. Atmos. Sci.* 75, 2217-2233, doi:10.1175/JAS-D-18-0014.1
- Cronin, T. W. (2014), On the choice of average solar zenith angle, *J. Atmos. Sci.*, doi:10.1175/JAS-D-13-0392.1
- Golub, G. H. & Welsch, J. H. (1969), Calculation of Gauss quadrature rules, *Math. Comp.* 23
- Hogan, R. J. & Hirahara, S. (2016), Effect of solar zenith angle specification in models on mean shortwave fluxes and stratospheric temperatures, *Geophys. Res. Lett.*
- Hogan, R. J. & Matricardi, M. (2020), CKDMIP, *Geosci. Model Dev.* 13, 6501-6521, doi:10.5194/gmd-13-6501-2020
- Hogan, R. J. & Bozzo, A. (2018), A flexible and efficient radiation scheme for the ECMWF model, *J. Adv. Model. Earth Syst.* 10, doi:10.1029/2018MS001364
- Joseph, J. H., Wiscombe, W. J. & Weinman, J. A. (1976), The delta-Eddington approximation for radiative flux transfer, *J. Atmos. Sci.* 33
- Martin, G. M., Johnson, D. W. & Spice, A. (1994), Effective radius of droplets in warm stratocumulus, *J. Atmos. Sci.* 51
- Meador, W. E. & Weaver, W. R. (1980), Two-stream approximations to radiative transfer in planetary atmospheres, *J. Atmos. Sci.* 37
- Michalsky, J. J. (1988), The Astronomical Almanac's algorithm for approximate solar position, *Solar Energy* 40
- Pincus, R., Mlawer, E. J. & Delamere, J. S. (2019), Balancing accuracy, efficiency, and flexibility in radiation calculations for dynamical models, *J. Adv. Model. Earth Syst.* 11, 3074-3089, doi:10.1029/2019MS001621
- Rodgers, C. D. (1967), *Q. J. R. Meteorol. Soc.* 93
- Shonk, J. K. P. & Hogan, R. J. (2008), Tripleclouds, *J. Climate* 21
- Shonk, J. K. P. et al. (2010), Effect of improving representation of cloud structure, *Q. J. R. Meteorol. Soc.* 136
- Sun, Z. & Rikus, L. (1999), Parametrization of effective sizes of cirrus-cloud particles, *Q. J. R. Meteorol. Soc.* 125
- Taylor, J. P. et al. (1996), *Q. J. R. Meteorol. Soc.* 122
- Zdunkowski, W. G. et al. (1980), *Contrib. Atmos. Phys.* 53, 147-166

Entries without a DOI were cited from memory while writing this file; check them against the publisher before reuse.
