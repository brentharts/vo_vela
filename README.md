# vo_vela — Pinned Superfluid Vortices, Pulsar Glitches, and Orchestrated Mass Displacement

> **Why this repository exists beyond L₀:** see [PHILOSOPHY.md](PHILOSOPHY.md). It covers objective reduction in neutron stars, why a glitch can never be in superposition, the conditional creep floor, a test of whether the crust remembers its last glitch (it does not), and scarred pinning as a starquake memory.

Neutron stars contain quantized superfluid vortices pinned to their solid crystalline crusts. When millions of these vortices suddenly unpin and transfer angular momentum to the crust, the result is an observed **pulsar glitch**. This sudden, coherent shift of mass across distinct geometries acts as a large-scale physical analog to the "orchestrated" mass displacements that Penrose and Hameroff model in tubulin proteins (Orch-OR).

## papers

- https://www.researchsquare.com/article/rs-12216505/v1 "Proto-Experience in Dead Stars? Diósi–Penrose Bounds on Superfluid Vortices and Pulsar Glitches"

This repository models that process: how vortices pin, how stress builds, how collective unpinning happens, and how much mass moves, and in what pattern, during a glitch.

> **Scope note.** The Orch-OR connection is a *physical analogy*, not a claim that neutron star crusts compute or are conscious, or that glitches test Orch-OR. The analogy concerns the structure of the event: many quantized units shifting mass coherently between geometries. The code measures quantities on both sides of that analogy (displaced mass, coherence, timescales) so they can be compared directly.

---

## Physical picture

| | Pulsar glitch | Orch-OR (tubulin) |
|---|---|---|
| Quantized units | Superfluid vortex lines (circulation h/2mₙ) | Tubulin conformational / superposition states |
| Lattice | Nuclear crust lattice (pinning sites) | Microtubule lattice |
| Stored "tension" | Magnus force from rotational lag Ω_s − Ω_c | Gravitational self-energy E_G of superposed mass distributions |
| Trigger | Critical lag → collective unpinning (avalanche / shear instability) | Objective reduction at τ ≈ ħ / E_G |
| Outcome | Coherent mass/angular-momentum transfer → ΔΩ/Ω ~ 10⁻⁶ | Collapse of superposition to a definite mass configuration |

## Simulations: collective vortex unpinning

`scripts/crust_vorticity_rd.py` implements the two-field (pinned / free vorticity) reaction–diffusion–advection model of Perkins, Wood & Igoshev (2026) on a 2D disk of crust co-rotating with the spinning-down crust. Pinned vortices store the growing rotational lag. When the local Magnus-force proxy crosses threshold, vortices unpin collectively, the superfluid spins down, and the lag collapses: a glitch emerges from the dynamics rather than being imposed.

![Glitch regimes](figures/glitch_regimes.png)

*Superfluid–crust lag Ω_s − Ω_c for three parameter sets from the paper's Table 1 (64×128 grid, dimensionless units). Shaded bands are detected glitches. Regime I gives large, quasi-periodic sawtooth glitches. Slower pinned-vorticity diffusion (Regime II) gives smaller, irregular events.*

![Default run with vorticity fields](figures/glitch_rd_default_nr64.png)

*Default run: lag history (top), with pinned (bottom left) and free (bottom right) vorticity at t = 1500 Ω₀⁻¹. Unpinned vorticity concentrates in coherent arcs and rim structures. These are the spatially organised mass displacements that this project compares with Orch-OR.*

```bash
python scripts/crust_vorticity_rd.py --run regime1          # ~4 min at 64x128
python scripts/crust_vorticity_rd.py --run regime2
python scripts/plot_glitch_regimes.py default regime1 regime2
```

Presets: `default`, `regime1`, `regime2`, `regime3`, `large` (Table 1 of arXiv:2612.02115). Use `--nr 128 --nphi 256` for the paper's resolution.

`--v-crit X` overrides a preset's critical lag (the output tag gets `_vcX`). The aim was smaller glitches, nearer Vela's 10⁻⁶, but it does not work. With the default parameters, halving or quartering the critical lag (0.025, 0.0125) sends the model into continuous unpinning: the lag reaches 5–20 times the critical value and no glitches occur. Across all presets, the smallest glitches the model gives are about 0.006 of Ω (regime II and `large`).

### Anatomy of one glitch

![One simulated glitch, start to finish](figures/glitch_anatomy.png)

*Glitch 2 of the default run (`scripts/plot_glitch_anatomy.py`). Top: unpinned vorticity on the disk at five times. Middle: the superfluid–crust lag, with those times marked. Bottom: how many free vortices sit at each radius. Vortices come loose near the rim first. The free vorticity then reaches inward and gets to the centre about 30/Ω₀ after onset, and the steepest fall of the lag comes while it does. At most 4.6 % of the vortices are free at any one moment, although 18 % unpin over the whole event.*

## Mass displacement and the Orch-OR comparison

`scripts/glitch_mass_displacement.py` measures, for each glitch, how much mass moves, how coherently it moves, and the Penrose self-energy E_G of that redistribution.

**What carries the mass.** The model superfluid is incompressible and its glitch flow is azimuthal, so the *bulk* density barely changes: a literal E_G of the bulk fluid is ≈ 0. The mass that genuinely relocates sits in the vortex lines. Each core (radius ξ ~ 10 fm) is a line of depleted superfluid density, with mass deficit λ = ρₙπξ² per unit length. When vortices unpin and migrate, these deficits move, giving Δρ = −λ Δn_v and

  E_G = G ∬ Δρ(x) Δρ(y) / |x − y|,  τ = ħ / E_G.

![Mass displacement](figures/glitch_mass_displacement.png)

*Top: change in vortex density across each glitch of the default run. Vortices leave coherent spiral arms and re-collect along new arcs. Bottom: τ = ħ/E_G versus the physical size assigned to the modelled crust patch (Vela spin, ρₙ = 10¹⁷ kg/m³, ξ = 10 fm, vortex length 1 km).*

| Default run, R = 100 m patch | Glitch 1 | Glitch 2 | Glitch 3 | Glitch 4 |
|---|---|---|---|---|
| ΔΩ/Ω (model units) | 0.040 | 0.023 | 0.017 | 0.022 |
| Vortices that unpinned | 26 % | 18 % | 10 % | 12 % |
| Net vortices relocated | 1.4×10¹² | 7.6×10¹¹ | 5.1×10¹¹ | 5.7×10¹¹ |
| Angular-momentum coherence C_J | 0.98 | 0.89 | 0.86 | 0.91 |
| Core mass deficit moved | 4.5×10⁴ kg | 2.4×10⁴ kg | 1.6×10⁴ kg | 1.8×10⁴ kg |
| τ = ħ/E_G | 6×10⁻³¹ s | 2×10⁻³⁰ s | 4×10⁻³⁰ s | 2×10⁻³⁰ s |

**What this shows.**
- The displacement is strongly *orchestrated*. C_J ≈ 0.86–0.98 means nearly every fluid element gives up angular momentum in the same sense. Unpinning is collective: 10–26 % of all vortices unpin in a single event.
- At any scale where the continuum model applies, τ = ħ/E_G is many orders of magnitude *shorter* than Orch-OR's ~25 ms. It scales roughly as R⁻⁴ and is still only ~5 µs at the inter-vortex spacing (≈ 38 µm for Vela). Reaching 25 ms takes a sub-millimetre piece of a single vortex line (see below).
- In Penrose's terms, a macroscopic glitch redistribution could never stay in superposition. This makes the analogy sharper rather than weaker: the glitch sits at the opposite extreme of the same E_G criterion from tubulin.

### The timescale in detail: why τ is ~10⁻³⁰ s and how it scales

**Why τ ∝ R⁻⁴.** The model fixes the *fraction* of vortices that move (≈ 6.5 % net relocation in glitch 1), so the physical patch radius R sets everything else:

- Vortex count: N = 2Ω πR²/κ, with κ = h/2mₙ ≈ 1.98×10⁻⁷ m²/s. The displaced core mass deficit therefore grows as **M ∝ R²**.
- Gravitational kernel: for parallel vortex lines of length L ≫ R, the pair interaction ∬dz dz′/|x−y| ≈ 2L ln(2L/s). This gives **E_G ≈ G M² · 2 ln(L/R)/L**.
- Together: **E_G ∝ R⁴ ln(L/R)**, so **τ = ħ/E_G ∝ R⁻⁴** up to a slowly varying logarithm. The fitted slope over the scan is −3.86. Once R exceeds L, the kernel turns over to 1/R and the scaling steepens no further than R⁻³.

**τ across scales** (default run, glitch 1; Vela Ω = 70.34 rad/s, ρₙ = 10¹⁷ kg/m³, ξ = 10 fm, L = 1 km):

| Patch radius R | Vortices in patch | Net vortices moved | Core mass deficit moved | E_G | τ = ħ/E_G |
|---|---|---|---|---|---|
| 1 km | 2.2×10¹⁵ | 1.4×10¹⁴ | 4.5×10⁶ kg | 0.63 J | 1.7×10⁻³⁴ s |
| 100 m | 2.2×10¹³ | 1.4×10¹² | 4.5×10⁴ kg | 1.8×10⁻⁴ J | 5.8×10⁻³¹ s |
| 10 m | 2.2×10¹¹ | 1.4×10¹⁰ | 450 kg | 3.3×10⁻⁸ J | 3.2×10⁻²⁷ s |
| 1 m | 2.2×10⁹ | 1.4×10⁸ | 4.5 kg | 4.8×10⁻¹² J | 2.2×10⁻²³ s |
| 1 cm | 2.2×10⁵ | 1.4×10⁴ | 0.45 g | 7.9×10⁻²⁰ J | 1.3×10⁻¹⁵ s |
| 1 mm | 2.2×10³ | 140 | 4.5 mg | 9.4×10⁻²⁴ J | 1.1×10⁻¹¹ s |
| 100 µm | 22 | 1.4 | 45 µg | 1.1×10⁻²⁷ J | 9.6×10⁻⁸ s |
| 38 µm (= d_v) | 3 | 0.2 | 6 µg | 2.3×10⁻²⁹ J | 4.6×10⁻⁶ s |

Below roughly 100 µm the "patch" contains only a handful of vortices, so a continuum vortex density, and with it the whole model, stops being meaningful. The inter-vortex spacing is d_v = √(κ/2Ω) ≈ 37.5 µm for Vela.

**What it takes to reach 25 ms.** Orch-OR's 25 ms corresponds to E_G = ħ/0.025 s ≈ 4.2×10⁻³³ J. Going past the continuum to discrete vortices:

- **One whole vortex line** (1 km long, core mass deficit ≈ 3×10⁻⁸ kg) hopping one spacing d_v gives E_G ≈ 5.8×10⁻²⁷ J and **τ ≈ 18 ns**. That is still about 10⁶ times too fast.
- **25 ms** needs a vortex segment only **≈ 0.73 mm long**, with a core mass deficit of ≈ 2×10⁻¹⁴ kg, moving by one spacing. For a single line, E_G grows roughly linearly with segment length.

**Interpretation.** Every collective glitch event, and even a single vortex line, has E_G far above the Orch-OR threshold. Under Penrose's criterion, any superposition of these displacements would collapse almost instantly. The ~25 ms regime is reached only by sub-millimetre vortex segments moving one at a time, which is the "creep" scale of individual pinning-site hops, not a glitch. In Penrose–Hameroff terms, a glitch is an extreme, *massively over-threshold* instance of coherent mass displacement. It is not a near-threshold one like the tubulin model.

These numbers scale with the assumed inputs as τ ∝ (ρₙ ξ²)⁻² for density and core size, and as τ ∝ Ω⁻² for spin rate through vortex density. A ±10× change in ρₙξ² shifts τ by 10²: large, but irrelevant next to the ~28-decade gap at glitch scales.

**Caveat.** In Orch-OR, E_G separates two branches of a quantum superposition. Here it is computed between two classical states (before and after a glitch). It is an analogy metric, not evidence that glitches are objective-reduction events. The model's dimensionless parameters are also not Vela's, so the physical numbers depend on the chosen scaling (all settable on the command line).

```bash
python scripts/crust_vorticity_rd.py --run default --snap-every 2   # fine snapshots needed
python scripts/glitch_mass_displacement.py default regime1 --R 100 --L 1000
```

## Corrected Vela data (December 2026)

Several values in `data/` did not match their cited source. They now follow Grover et al. (2025), arXiv:2506.02100, Table 2 and its periodicity analysis, and every analysis script reads them through `src/observations.py` instead of hard-coding them.

| Quantity | Was | Is | Source |
|---|---|---|---|
| Vela ν̇ | −1.5643×10⁻¹³ Hz/s | −1.5643×10⁻¹¹ Hz/s | −Ṗ/P² from the file's own P, Ṗ |
| 2016 glitch | MJD 57736, Δν/ν = 1.6×10⁻⁶ | MJD 57734.4, 1.4332(9)×10⁻⁶ | Table 2 |
| 2019 glitch | 2019-11-05, 2.3×10⁻⁶ | 2019-02-03, 2.471(6)×10⁻⁶ | Table 2 |
| 2021 glitch | 2021-09-17, 1.1×10⁻⁶ | 2021-07-22, 1.235(5)×10⁻⁶ | Table 2 |
| 2024 glitch | missing | 2024-04-29, 2.396(2)×10⁻⁶ | Table 2 |
| G1 periodicity | 314.1 ± 0.2 d, 5.8σ | 315 ± 1 d, 5.0σ | Sec. 4 |
| G3 periodicities | 344.0 ± 1.5 d, 153.0 ± 2.0 d | 344.0 ± 0.7 d (7.2σ), 153.5 ± 0.7 d (4.1σ) | Sec. 4 |

![Vela glitch history](figures/vela_glitch_history.png)

*The four Vela glitches of December 2016 to April 2024 and the periodicities in their post-glitch residuals. Red crosses: the values used here before.*

**What it does to L₀.** The G1 error was five times too small, and the L₀ constraint scales with it: the model moves the period by 0.107 d per MeV, so ±1 d is ±9 MeV. Rerun with the published values, G1 gives **L₀ = 61.0 (+8.5/−7.0) MeV** (68%), and 60.5 ± 7.8 (stat) ± 6.5 (sys) = **60.5 ± 10.1 MeV** with systematics, against the earlier 60.5 ± 1.5 MeV. It still agrees with other determinations; it is no longer sharper than them.

![L0 before and after](figures/L0_update.png)

*L₀ from each periodicity and jointly, before and after the correction (`scripts/plot_L0_update.py`).*

**The ±10 MeV is not a measurement of L₀ yet.** `analysis/leff_degeneracy.py` shows why. The model predicts the frequency from ω₀² = α(R/L_eff)²Ωκ ln(b/ξ)/R² = αΩκ ln(b/ξ)/L_eff², so the period is proportional to L_eff/√α, and L₀ enters only through the slowly varying logarithm. Each is calibrated: α_cf0 = 0.08 by `analysis/calibrate_vortex_model.py` at a fiducial L₀ = 55 MeV, and L_eff = 7.51 km × P/314.1 d. The trade between them:

![L0 against L_eff](figures/L0_vs_Leff.png)

*The best-fitting L₀ for G1 as the effective vortex length is changed from its calibrated 7.53 km. Outside −1.2% to +0.7% no L₀ between 0 and 150 MeV reproduces 315 d.*

- **1% of L_eff is 24 MeV of L₀.** To claim ±10 MeV, L_eff must be known independently to 0.4%. The model's own rough estimate, L_eff ≈ 0.6 R = 7.2 km, is 4.4% shorter, and at that length no L₀ in 0–150 MeV fits the period.
- **The T, M and R systematic terms are zero by construction, not by measurement.** R cancels from ω₀ at fixed L_eff. M is passed in but never used. T enters only through the superfluid fraction, which sets ρₙ, and ρₙ does not enter the frequency. The systematics script now says so. Its ±6.5 MeV is the pairing-model term alone, and it does not vary L_eff.
- **The joint fit of G1, G3a and G3b is not three independent constraints.** Each L_eff is set from its own period by the same rule.

Until L_eff (or the product L_eff/√α) comes from something other than the period, the G1 period shows that the model is consistent with L₀ ≈ 60 MeV at its calibrated geometry. It does not constrain L₀.
- **`data/comparison_data/L0_literature_values.csv`** has not been re-verified against its references here.

Also fixed: `np.trapz`, removed in NumPy 2, is now `np.trapezoid` (requirements: `numpy>=2.0`); result files are written to `results/`; two files with corrupted UTF-8 (`tests/test_mode_calibration.py`, `scripts/demo_complete_analysis.py`) are repaired; and the test that loads `notebooks/10_mode_calibration.py`, which was never committed, skips with that reason.

## The vortex line, in closed form

`scripts/vortex_line_energy.py` gives the Diósi–Penrose self-energy of a vortex segment of length L displaced by b exactly: with the core a Gaussian of width ξ and the smearing length a added in quadrature (s² = ξ² + a²),

  E_G = 2Gλ²L · ½[γ + ln x + E₁(x)],  x = b²/4s²,  λ = fρₙπξ²,

in Penrose's convention (E_G = (G/2)∬…, the one in which a sphere far from its copy has (6/5)GM²/R). It is checked against numerical quadrature in `tests/test_line_energy.py`.

![Line energy and the length ladder](figures/vortex_line_tau.png)

*Left: τ = ħ/E_G against the coherently displaced length, for a hop of one 50 fm pinning site at a = 1 fm and at the Gran Sasso bound a = 0.54 Å, and for a move of one vortex spacing. Bands: core depletion f from 10⁻³ to 10⁻¹. Right: the 25 ms length of one vortex under four successive assumptions.*

The 0.73 mm quoted below for 25 ms and the 270 m of the companion paper are the same physics: Penrose's factor ½ doubles it to 1.5 mm, a core depleted by 1% rather than emptied multiplies it by 10⁴ to 15 m, and a hop of one pinning site instead of one vortex spacing (the logarithm falls from 21.6 to 1.2) takes it to 270 m. A single tunnelling hop of a nanometre of vortex would take two centuries to reduce: creep hops are not individually ended by gravity.

`scripts/glitch_mass_displacement.py` now takes `--f-core`, `--penrose` and `--amp` to run with those conventions and with an observed glitch amplitude. With `--R 12000 --f-core 1e-2 --penrose --amp 1e-4` (Vela's 2016 glitch, crustal reservoir 1.4% of the moment of inertia) the four default glitches give τ = 9×10⁻²⁹ to 1.4×10⁻²⁸ s: the alternatives "glitch" and "no glitch" could never coexist.

## The creep floor across the pulsar population

Between glitches, spin-down makes the vortex array creep outward. The rate at which (vortex length × pinning-site hops) is produced in a crust shell is H_L = π²(R⁴ − R_in⁴)|Ω̇|/(4κℓ), independent of Ω, and a superposition of that creep reduces when E₁H_Lt² = ħ. So if gravity ends creep at all, it does so at least f* = (E₁H_L/ħ)^½ times a second; if the crust decoheres the creep faster than 1/f*, never.

![Creep floor on the P-Pdot diagram](figures/creep_floor.png)

*f* on the P–Ṗ diagram for the two smearing lengths (`scripts/creep_floor.py`). Dashed: lines of constant characteristic age.*

| | f*, a = 1 fm | f*, a = 0.54 Å | coherence needed |
|---|---|---|---|
| Crab | 2.3×10¹³ /s | 6.9×10⁹ /s | 4×10⁻¹⁴ s |
| Vela | 4.7×10¹² /s | 1.4×10⁹ /s | 2×10⁻¹³ s |
| 1 s, 10 Myr | 4.8×10¹⁰ /s | 1.4×10⁷ /s | 2×10⁻¹¹ s |
| dead star, 5 s, 1 Gyr | 2.1×10⁹ /s | 6.4×10⁵ /s | 5×10⁻¹⁰ s |

With 10¹⁹ old neutron stars in the observable universe the floor is 2×10²⁸ reductions per second at a = 1 fm, 6.5×10¹⁶ times the 3.3×10¹¹ conscious moments per second of every human brain at 40 Hz, and 6×10²⁴ (2×10¹³ times) at the Gran Sasso bound.

**Whether the floor is a count or zero** depends on one number nobody has computed, the decoherence time of a pinned vortex. At fixed crust geometry f* depends on the star only through |Ω̇|, so the maps above collapse to one line for each smearing length:

![Coherence time the creep floor needs](figures/creep_coherence.png)

*The coherence time t\* = 1/f\* that the floor needs (`scripts/plot_creep_coherence.py`). Bands: core depletion f from 10⁻³ to 10⁻¹. Older, slower stars ask for longer coherence: 1.6 µs in a dead star at the Gran Sasso bound, against 0.7 ns in Vela. `--t-dec` marks a candidate decoherence time.*

### What is being counted

A referee can ask what "reductions per second" counts, because the answer depends on which theory is meant.

- **Penrose's criterion** says one superposition ends in one reduction after about ħ/E_G. A count follows directly, and f* is that count.
- **Diósi's dynamics** gives an equation for the average over many stars. It can be split into random events in a single star in infinitely many ways that no observation tells apart (Wiseman and Diósi, [quant-ph/0012016](https://arxiv.org/abs/quant-ph/0012016)). The number of events then depends on the split. In the family drawn here it runs from half an event per ħ/E_G, where no site is ever chosen, to no upper limit. In Diósi's own continuous form there are no separate events.

![Three ways to split the same collapse dynamics into events](figures/counting_reductions.png)

*A vortex superposed at two pinning sites, Λ = E_G/ħ (`scripts/counting_reductions.py`). (a) Single stars under three splits of the same equation. (b) Averaged over 20 000 stars, all three lose coherence as exp(−Λt). (c) The number of events per ħ/E_G against the split: b = 0 kicks, b = 1 choices of a site. Circles: simulation. Line: (1 + b²)/2.*

What survives in every reading is the time scale. If the creep superposition grows as assumed above, Penrose's criterion ends it after 1/f*, choices of a site (b = 1) after 1.25/f* on average, and its coherence is down to 1/e after 1.41/f*.

| dead star, 5 s, 1 Gyr | a = 0.54 Å | a = 1 fm |
|---|---|---|
| Penrose: one reduction per 1/f* | 6.4×10⁵ /s | 2.1×10⁹ /s |
| Diósi, split into choices of a site | 5.1×10⁵ /s | not allowed (excluded in this dynamics) |
| Diósi, any other split | no unique number | not allowed |
| Diósi, no events: coherence down to 1/e | after 2.2 µs | not allowed |

So the floor is a count under Penrose's criterion, or under Diósi's dynamics *if* one event per superposition is added as an assumption. Without that, it is a time: gravity ends creep superpositions within about 1/f*. The comparison with human brains uses 40 conscious moments a second as its input, so it needs the first reading. The condition on coherence is the same in all of them.

## Glitch statistics: the model against Vela

`scripts/glitch_statistics.py` runs the two-field model five times longer (t = 6000/Ω₀; 17 and 20 glitches), drops the start-up glitch, and compares regularity with Vela's four recent glitches.

![Glitch statistics](figures/glitch_statistics.png)

| | glitches | CV of waiting times | CV of sizes | size vs. next wait |
|---|---|---|---|---|
| regime I | 16 | 0.25 | 0.32 | r = +0.70 (p = 0.004) |
| regime II | 19 | 0.38 | 0.45 | r = +0.38 (p = 0.12) |
| Vela 2016–2024 | 4 | 0.10 | 0.29 | too few to test |

Both regimes are quasi-periodic (a Poisson process has CV = 1), regime II less so, as Perkins, Wood & Igoshev find. In regime I a larger glitch is followed by a longer wait, the sign Grover et al. report for Vela's large glitches over its full history; regime II instead couples size to the wait before. Vela's recent glitches are more regular than either regime.

```bash
python scripts/vela_glitch_history.py
python scripts/plot_L0_update.py                # after: make analysis
python analysis/leff_degeneracy.py               # L0 against the calibrated vortex length
python scripts/vortex_line_energy.py
python scripts/creep_floor.py
python scripts/plot_creep_coherence.py
python scripts/counting_reductions.py             # what a count of reductions means
python scripts/plot_reduction_ladder.py
python scripts/crust_vorticity_rd.py --run default --snap-every 2 --outdir ../vo_runs/results
python scripts/plot_glitch_anatomy.py --results ../vo_runs/results --glitch 2
python scripts/crust_vorticity_rd.py --run regime1 --tmax 6000 --snap-every 500 --outdir results/long
python scripts/crust_vorticity_rd.py --run regime2 --tmax 6000 --snap-every 500 --outdir results/long
python scripts/glitch_statistics.py --results results/long regime1 regime2
```

## Background literature

- **Grover et al. (2025)**, *Post-glitch Recovery and the Neutron Star Structure: The Vela Pulsar*, [arXiv:2506.02100](https://arxiv.org/abs/2506.02100): glitch epochs and sizes 2016–2024 and the post-glitch periodicities used in `data/`.
- **Perkins, Wood & Igoshev (2026)**, *Superfluid hydrodynamic model for glitches in neutron star crusts*, [arXiv:2612.02115](https://arxiv.org/abs/2612.02115). Uses coupled reaction–diffusion–advection equations for free and pinned vorticity, with Magnus-force-dependent pinning. It finds two glitch regimes, quasi-periodic large glitches and irregular small ones, both chaotic and unpredictable.
- **Penrose (1996); Hameroff & Penrose (2014)**: Orch-OR and the gravitational self-energy collapse criterion.
- **Original L₀ analysis** (this fork's upstream): vortex-oscillation measurement of the nuclear symmetry-energy slope, [doi:10.5281/zenodo.17537461](https://doi.org/10.5281/zenodo.17537461).

## Repository layout

```
src/         Physics modules: EoS, constants, stellar structure, superfluid, vortex dynamics
scripts/     Modelling and figure scripts (new glitch / mass-displacement scripts go here)
analysis/    Upstream L₀ measurement and calibration analyses
data/        Observational glitch data and loaders
results/     JSON outputs
figures/     Generated figures (PNG, PDF)
tests/       Tests
```

## Getting started

```bash
git clone https://github.com/brentharts/vo_vela.git
cd vo_vela
pip install -r requirements.txt
python -m pytest tests/
```

This is a Python research codebase. There is **no installer or executable** to download. Run the scripts directly from source.

## Roadmap

- [x] Implement the two-field (free/pinned vorticity) model of arXiv:2612.02115 on a crust slab.
- [x] Quantify displaced mass and its spatial coherence per glitch event.
- [x] Compute an E_G-style gravitational self-energy for the pre/post-glitch superfluid mass redistribution, and the corresponding ħ/E_G timescale, for direct comparison with tubulin-scale Orch-OR estimates.
- [x] Compare glitch-size and waiting-time statistics against Vela (`scripts/glitch_statistics.py`).
- [ ] The same against PSR J1522-5735, and against Vela's full glitch history.
- [x] Test whether successive glitches remember each other's pattern (`scripts/glitch_memory.py`: no, r ≈ chance).
- [x] Scarred pinning (`--scar-amp`, `scripts/scar_memory.py`): scars regularise the glitches toward Vela but still give no pattern memory.
- [ ] Quenched pinning heterogeneity and the magnetic field as places for glitch memory.
- [ ] A decoherence time for a pinned vortex segment, which the creep floor needs.
- [ ] Make `L_eff` (or L_eff/√α) independent of the period it is used to fit: 1% of it is 24 MeV of L₀ (`analysis/leff_degeneracy.py`).

## Credits & license

Original L₀ analysis code by [mangobanaani](https://github.com/mangobanaani/vo_vela). See `LICENSE`.

**Security notice.** Earlier commits of this fork, by a third party and all titled "Update README.md", added two archives, `src/vo_vela-2.9.zip` and `figures/vela_vo_v2.5-beta.4.zip`, and rewrote this README to tell readers to download and double-click them. They are not part of this project: each holds a `Launcher.cmd` that runs a bundled `luajit.exe` on a large text file, which in `src/vo_vela-2.9.zip` is an obfuscated Lua program. Both are removed. Do not download archives from older commits of this repository or from copies of it elsewhere. If you ran one on Windows, treat that machine as compromised.  This is an example of why we need better Linux education in schools, and supports my other thesis: https://osf.io/preprints/socarxiv/xyp2v_v1  and  https://ai.vixra.org/abs/2612.0036  and  https://ai.vixra.org/abs/2611.0051
