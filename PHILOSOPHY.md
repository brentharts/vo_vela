# PHILOSOPHY.md: what this repository is for, beyond L₀

This repository began as a measurement of the nuclear symmetry energy slope L₀ from Vela's post-glitch periodicities. It is now also the physics engine of a philosophical question, asked in the companion repository [brentharts/philosophy](https://github.com/brentharts/philosophy): its book *The Hidden State Has No Address, Only the Words We Left* and its paper *A Glitch Cannot Be in Superposition: Gravitational State Reduction in Neutron-Star Vortices* (`papers/dead_stars/`).

The question: **if Penrose's objective reduction is real and, as Orch OR proposes, every reduction is a moment of proto-experience, then where in the universe is that experience happening?** Counting it leads to dead neutron stars, and to their vortices. This file sets out what vo_vela contributes, what it has shown, and where the argument is weakest. The physics here is tagged as in the book: **[E]** established, **[C]** conjectural, **[P]** postulated.

![Inside a neutron star, at four scales](figures/ns_or_scales.png)

*Inside a neutron star, at four scales (drawn by `figures/fig_ns_or_scales.py` in the philosophy repository from this repository's simulations). (a) A 12 km star with its vortex lines, pinned in the 1 km crust. (b) A simulated glitch scaled to Vela 2016: red where vortices arrive, blue where they leave. (c) The lattice before and after, each line shifted by part of its 38 µm spacing. (d) One vortex core pinned on a nucleus, superposed with a creep hop to the next site.*

## The chain of claims

1. **[P] Reduction is proto-experience.** This is Orch OR's identification, and nothing in this repository tests it. Everything below is conditional on it.
2. **[C] Reduction happens at τ = ħ/E_G** (Diósi–Penrose). There is one free parameter, the smearing length a. Two readings are carried throughout: Penrose's nucleon scale, a = 1 fm, and a = 0.54 Å, the lower bound from the Gran Sasso experiment. In Diósi's dynamics, neutron-star heating requires a ≳ 10⁻¹³ m (Tilloy and Stace 2019). That excludes 1 fm and leaves 0.54 Å untouched, so the 1 fm numbers hold only for Penrose's criterion without that dynamics.
3. **[E] Old neutron stars are threaded by quantized vortices that pin and creep,** and a glitch is a collective unpinning (`scripts/crust_vorticity_rd.py`, after Perkins, Wood and Igoshev 2026).
4. **[C] A vortex line has a closed-form E_G** (`scripts/vortex_line_energy.py`). A single creep hop is not ended by gravity: a nanometre of vortex takes 200 years. 270 m of one line hopping one pinning site reduces in 25 ms, the gamma period Orch OR rests on.
5. **[C] A glitch can never be in superposition.** Scaled to Vela's 2016 glitch, the simulated redistribution gives τ = 10⁻²⁸ to 4×10⁻²⁷ s (`scripts/glitch_mass_displacement.py`). The result is stable under grid, seed, crust geometry and cell merging; this is tested in the philosophy repository's `models/glitch_bridge.py`.
6. **[C] Creep sets a conditional floor** (`scripts/creep_floor.py`). *If* the superpositions of creep stay coherent for t* = 1/f*, gravity ends them at least f* times a second. In a dead star that is 6×10⁵ times a second at 0.54 Å (2×10⁹ at 1 fm), and with 10¹⁹ old neutron stars it is 2×10¹³ times the 3.3×10¹¹ conscious moments a second of all human brains. If creep decoheres sooner, the floor is zero.

![The ladder of reduction times](figures/reduction_ladder.png)

*The times in steps 4 to 6 on one axis (`scripts/plot_reduction_ladder.py`). Filled: a = 1 fm. Open: a = 0.54 Å. Black: the smearing length changes the time by less than a factor of two. Orch OR's 25 ms is that theory's premise, not a result of this repository, and the creep row holds only if creep stays coherent that long.*

## Orchestration: does the crust remember?

The count in step 6 is of reductions, not thoughts. Orch OR's whole content is in *orchestration*: reductions gathered into a sequence in which what comes next depends on what came before. The philosophy repository argued that a neutron star is the one object in the census that could qualify. It has a memory, the configuration of its vortex array; a coupling through its crust; and a boundary that the rest of the universe can read.

That argument can be tested here, at least in its weakest form. If the vortex array is a memory, one glitch's redistribution pattern should resemble the next. `scripts/glitch_memory.py` takes the change in vorticity across every simulated glitch (21 glitches in six runs) and correlates the patterns of successive glitches in the same run. Pairs of glitches from *different* runs serve as the chance baseline.

![Does the crust remember its last glitch?](figures/glitch_memory.png)

| pairs | n | median r, raw | median r, best rotation |
|---|---|---|---|
| successive glitches, same run | 15 | +0.02 | +0.20 |
| glitches from different runs | 182 | +0.01 | +0.20 |

**It does not.** Successive glitches are no more alike than glitches from unrelated runs, whether the patterns are compared as they are or after rotating one to match the other. The 0.2 after rotation is what any two arc-and-rim patterns share. In this model the crust's pinned vorticity stores *how much* lag has built up, which sets the regular waiting times found by `scripts/glitch_statistics.py`. It does not store *where* the last avalanche went. On the minimal reading of orchestration as memory of content, the simulated star is a metronome, not a mind.

This is one model and one test. A real crust has inhomogeneous pinning, magnetic stresses and a history of starquakes, and any of these could store position. Vela's own glitches might be compared through their post-glitch recoveries. But the result moves the burden: the case for orchestration in dead stars now needs a mechanism for memory that this model lacks.

## Could the memory live in the crust's scars?

If the superfluid is too fast and forgetful to remember, the solid crust might not be. Each glitch strains it, and quakes leave dislocations and cracks that change where vortices pin next. That memory would be classical, but it would sit in the star, in its coldest and most rigid part. (Memory cannot live in ejected matter that stays entangled with the star. By the no-signalling theorem, nothing done to a distant partner changes any probability for the star's next glitch. Information has to come back through a physical channel, and then it is ordinary memory with a travel time.)

`scripts/crust_vorticity_rd.py --scar-amp A --scar-tau T` adds this to the model. A scar field S grows where vortices unpin, dS/dt = 0.2·f·(1 − S) − S/T, and changes the local critical lag to v_crit·(1 − A·S). A > 0 means unpinning weakens the pinning, and A < 0 means it hardens it. `scripts/scar_memory.py` compares four runs of 3000/Ω₀, each with 5 to 11 glitches after the start-up glitch.

![Scarred pinning](figures/scar_memory.png)

| run | glitches | CV of waits | CV of sizes | memory (median r) | glitch follows scars (median r) |
|---|---|---|---|---|---|
| no scars | 8 | 0.24 | 0.41 | −0.02 | – |
| weakened 30%, heals in 300 | 9 | 0.17 | 0.30 | −0.02 | +0.12 |
| weakened 30%, heals in 1000 | 11 | 0.21 | 0.31 | −0.03 | +0.05 |
| hardened 30%, heals in 1000 | 5 | 0.34 | 0.42 | −0.05 | +0.15 |
| Vela 2016–2024 | 4 | 0.10 | 0.29 | (not measurable) | |

Chance, from glitches of different runs: median r = 0.00, 90% between −0.09 and +0.15.

**Scars change the rhythm but do not create memory.** The scar fields are strongly structured: their spatial spread is as large as their mean. Glitches start slightly preferentially where scars are, with r up to +0.15. Yet successive redistribution patterns stay at chance in every run. The avalanche is shaped by where the lag field crosses threshold and by advection of the freed vorticity, and that erases the imprint. What scars do change is the statistics. Weakened pinning gives more, smaller and more regular glitches, which moves the model toward Vela's regularity (panel c). Hardened pinning moves it away. With only four Vela glitches this comparison is suggestive, not a fit. Stronger scars (60%) push the model into continuous unpinning after a few thousand Ω₀⁻¹, like lowering `--v-crit`.

So the starquake hypothesis survives in one form and fails in another. As a memory of *how* the star glitches, setting its rhythm, it works and may even be needed to match Vela. As a memory of *what* the last glitch did, a content that the next one repeats or builds on, this model finds none. Orchestration in Orch OR's sense needs the second. Two places it could still hide: pinning that is heterogeneous from the start (a quenched landscape, so the same weak spots fail every time), and the magnetic field, which threads crust and core and is not in this model.

## Where the argument is weakest

- **The identification [P].** No physical result here bears on it.
- **Memory.** Neither the original model nor scarred pinning gives successive glitches any memory of each other's pattern. The case for orchestration needs quenched pinning heterogeneity or the magnetic field.
- **What is counted.** "Reductions per second" is a number only if each superposition ends in one reduction, as in Penrose's criterion. Diósi's dynamics fixes how fast coherence is lost, but not how many events that takes: the same equation can be split into half an event per ħ/E_G, or into any larger number, with no observable difference (`scripts/counting_reductions.py`; README, "What is being counted"). Claim 1 needs countable events, so it leans on Penrose's criterion or on an added assumption. The time scale 1/f* does not depend on this.
- **Coherence of creep.** The creep floor needs a decoherence time for a pinned vortex segment that nobody has computed. It is the most valuable calculation missing from the whole argument.
- **The amplitude bridge.** Simulated glitches are 10⁻² of Ω, and Vela's are 10⁻⁶. The model could not be pushed below about 0.006: lowering the critical lag (`--v-crit`) sends it into continuous unpinning. The glitch time rests on the pattern holding across 2.5 decades of size.
- **The L₀ result** that started this repository is a calibration statement, not a measurement: 1% of the effective vortex length is worth 24 MeV of L₀ (`analysis/leff_degeneracy.py`). The same honesty applies to the philosophical numbers. Each is conditional, and the conditions are listed.

## Reproducing

```bash
python scripts/vortex_line_energy.py        # step 4
python scripts/creep_floor.py               # step 6
python scripts/plot_reduction_ladder.py     # steps 4 to 6 on one axis
python scripts/counting_reductions.py       # what the count in step 6 means
python scripts/crust_vorticity_rd.py --run default --snap-every 2 --outdir ../vo_runs/results
python scripts/crust_vorticity_rd.py --run regime2 --snap-every 2 --outdir ../vo_runs/results
python scripts/glitch_mass_displacement.py default --R 12000 --f-core 1e-2 --penrose --amp 1e-4   # step 5
python scripts/glitch_memory.py --results ../vo_runs/results default_nr64 regime2_nr64
for A in 0.3 -0.3; do python scripts/crust_vorticity_rd.py --run default --tmax 3000 --snap-every 2 --scar-amp $A --scar-tau 1000 --outdir ../vo_runs/scar; done
python scripts/crust_vorticity_rd.py --run default --tmax 3000 --snap-every 2 --scar-amp 0.3 --scar-tau 300 --outdir ../vo_runs/scar
python scripts/crust_vorticity_rd.py --run default --tmax 3000 --snap-every 2 --outdir ../vo_runs/scar
python scripts/scar_memory.py --results ../vo_runs/scar default_nr64 default_nr64_scar+0.3_tau300 default_nr64_scar+0.3_tau1000 default_nr64_scar-0.3_tau1000
```

The full six-run comparison also uses a second seed (`--seed 7`), grids of 32×64 and 128×256 (`--nr 32 --nphi 64`, `--nr 128 --nphi 256`) and `--run regime3`.
