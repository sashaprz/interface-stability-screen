# interface-stability-screen

Which solid electrolyte / electrode pairs react when they are **co-fabricated** (printed or
laser-sintered together before cycling), and what do they form?

The screen uses 0 K DFT thermodynamics from the [Materials Project](https://materialsproject.org).

![heatmap](results/heatmap.png)

## Results at a glance

Each value is the minimum reaction energy in meV/atom for the pristine, lithiated materials in a
closed system. 0 means no driving force to react.

| | LMO | LTO | LCO | LiNiO2 (NMC) | LFP | Graphite |
|---|---|---|---|---|---|---|
| **LLZO** | −113 | −75 | **0** | **0** | −91 | **0** |
| **LATP\*** | −8 | −54 | −37 | −97 | **0** | **0** |
| **LLTO\*** | −57 | **0** | **0** | −12 | −26 | **0** |
| **LiPON\*** (Li3PO4) | **0** | **0** | **0** | **0** | **0** | **0** |
| **LPSCl** | −264 | −64 | −323 | **−425** | −143 | **0** |
| **Li3InCl6** | −4 | −32 | −16 | −86 | **0** | **0** |

\* proxy composition (see `config.yaml`)

- **Li3PO4 (LiPON proxy) is inert against every electrode.**
- **LLZO is stable against LCO, LiNiO2 and graphite.** It reacts with LMO, LFP and LTO, forming
  La2Zr2O7 or Li6Zr2O7 plus transition-metal oxides.
- **The sulfide LPSCl is by far the most reactive.** Against layered oxides it forms transition-metal
  sulfides, Li2SO4, Li3PO4 and LiCl. It needs a protective coating on any oxide cathode.
- **Ni-rich cathodes (LiNiO2) are the most aggressive oxide electrode.** LFP and graphite are the most
  benign.
- **Values within about ±25 meV/atom of 0 are marginal.** That is within DFT and correction error.
- **Reading the products.** `results/products.csv` lists the products and the balanced reaction for
  each pair. `results/reaction_curves/` has the full energy-vs-mixing-ratio curves.

## Run it

```bash
pip install -r requirements.txt
export MP_API_KEY=...            # Windows: $env:MP_API_KEY="..."
python screen.py                 # screen + validation
python screen.py --open-li       # + cycling (open-Li) extension
```

- **Materials:** edit `config.yaml` to add or remove materials.
- **Caching:** MP queries are cached in `cache/`. A cached rerun takes about 1 minute.
- **Errors:** a failed pair is logged and skipped.

## Method

For each pair, `screen.py` does the following:

1. Gets all MP entries in the combined chemical system (GGA/GGA+U, with MP2020 corrections) and
   builds a `PhaseDiagram`.
2. Runs `InterfacialReactivity(electrolyte, electrode, pd, norm=True, use_hull_energy=True)`. This
   computes the energy of every mixture *x*·electrolyte + (1−*x*)·electrode relative to the
   unmixed pair.
3. Records the most negative energy, its *x* (the atomic fraction of electrolyte) and the
   equilibrium phases there.
4. Records each input's energy above hull separately. For example, MP places Li6PS5Cl
   82 meV/atom above hull, and that metastability is *not* included in the reaction energy.

## Validation against Richards et al. 2016

Richards et al., *Chem. Mater.* **28**, 266 (2016), Fig. 4, report a different quantity from the
core screen: an **open-to-Li** reaction energy (ΔΦ) at the cathode's average voltage, per non-Li
atom. `screen.py` reproduces that quantity with `GrandPotentialInterfacialReactivity`. The reference
values were read off their bar chart, to about ±0.02 eV/atom.

| Pair | Richards ΔΦ | This code ΔΦ | Diff | |
|---|---|---|---|---|
| LLZO \| LiCoO2 | −0.23 | −0.232 | −0.002 | ✅ |
| LLZO \| LiFePO4 | −0.21 | −0.212 | −0.002 | ✅ |
| LLZO \| LiMnO2 | −0.13 | −0.223 | −0.093 | ⚠️ |
| LLZO \| LiNiO2 | −0.05 | −0.149 | −0.099 | ⚠️ |
| Li3PS4 \| LiCoO2 | −0.97 | −1.050 | −0.081 | ⚠️ |
| Li3PS4 \| LiFePO4 | −0.37 | −0.582 | −0.212 | ⚠️ |
| Li3PS4 \| LiMnO2 | −0.62 | −0.683 | −0.063 | ⚠️ |
| Li3PS4 \| LiNiO2 | −0.82 | −1.102 | −0.282 | ⚠️ |
| Li3PO4 \| LiCoO2 | 0.00 | −0.058 | −0.058 | ⚠️ |
| Li3PO4 \| LiFePO4 | 0.00 | −0.006 | −0.006 | ✅ |

The units are eV per non-Li atom.

**3 of 10 pairs agree within 50 meV/atom.** The other seven are all *more negative* here than in
Richards, and the endpoint energies point to two causes:

- **Cathode self-decomposition.** With current MP data, LiCoO2, LiNiO2 and LiMnO2 partially
  delithiate on their own at their own average voltage, for example to Li0.5CoO2. This adds −13 to
  −70 meV/atom to every pair with that cathode. It accounts for all of the Li3PO4 | LiCoO2 gap.
- **Electrolyte oxidation.** The electrolyte oxidizes more strongly at the cathode voltage with
  today's data. For example, Li3PS4 alone at 3.35 V gives −0.58 eV/atom, against Richards' −0.37.
  Richards anchored formation energies to experimental thermochemistry. MP has since been recomputed
  and uses MP2020 corrections.

The trends and ranking match (sulfides ≫ LLZO > Li3PO4; LiNiO2 and LiCoO2 are the worst cathodes),
but the absolute open-Li numbers should be treated as approximate. The core closed-system screen does
not suffer from the cathode-self-decomposition issue.

## Limitations

- **Thermodynamics, not kinetics.** A negative energy means a pair *can* react, not *how fast*. Laser
  sintering at 700 °C or more is also governed by diffusion, short dwell times, Li volatility (Li2O
  loss) and atmosphere.
- **0 K, no entropy or temperature effects.** Phase stability and O2 release at sintering temperature
  can differ.
- **Proxy compositions.** These are used for doped or non-stoichiometric materials: LATP without Al,
  LLTO as Li0.5La0.5TiO3 (not in MP, so hull phases are used), LiPON as Li3PO4 without N, and NMC as
  LiNiO2. MP's ordered LLZO is not the Ta- or Al-doped cubic LLZO used in practice.
- **Pristine (discharged) state only.** `--open-li` adds a first-pass cycling analysis at each
  electrode's average voltage. It is a stretch goal and has the caveats described under Validation.
  Graphite at 0.03 V reduces every electrolyte, as expected.
- **Structure-free.** The screen ignores strain, orientation, amorphous phases and the limited
  accuracy of DFT for some entries. For example, the unphysical "LiO8" appears in some open-Li
  products.
