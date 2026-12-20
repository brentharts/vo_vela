# vo_vela — Pinned Superfluid Vortices, Pulsar Glitches, and Orchestrated Mass Displacement

Neutron stars contain quantized superfluid vortices pinned to their solid crystalline crusts. When millions of these vortices suddenly unpin and transfer angular momentum to the crust, the result is an observed **pulsar glitch**. This sudden, coherent shift of mass across distinct geometries acts as a large-scale physical analog to the "orchestrated" mass displacements that Penrose and Hameroff model in tubulin proteins (Orch-OR).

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

## Background literature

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
figures/     Generated figures (PDF)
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
- [ ] Compare glitch-size and waiting-time statistics against Vela and PSR J1522-5735 data.

## Credits & license

Original L₀ analysis code by [mangobanaani](https://github.com/mangobanaani/vo_vela). See `LICENSE`.
