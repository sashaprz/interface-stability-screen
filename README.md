# interface-stability-screen

This project predicts which solid electrolyte / electrode pairs react chemically on contact. It uses
thermodynamic data from the [Materials Project](https://materialsproject.org) (MP).

The use case is co-fabrication, where an electrolyte layer is printed or laser-sintered directly onto
an electrode before the cell is ever cycled. The screen answers three questions:

- Which interfaces are thermodynamically stable?
- Which ones have a driving force to react?
- What phases would they form?

## How to run

```bash
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
export MP_API_KEY=your_key_here                        # Windows: $env:MP_API_KEY="your_key_here"
python screen.py                 # core screen + validation
python screen.py --open-li       # also the open-Li (cycling) extension
```

- **API key:** get one at <https://next-gen.materialsproject.org/api>. The key is read only from the
  `MP_API_KEY` environment variable.
- **Caching:** every MP query is cached in `cache/` as gzipped JSON, one file per chemical system.
  Reruns do not refetch. Delete `cache/` to pull fresh MP data.
- **Progress:** progress is printed per pair. A failed pair is logged and skipped, and the run continues.
- **Materials:** to add or remove materials, edit `config.yaml`.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `heatmap.png` | Electrolytes (rows) × electrodes (columns). Colour and number are the minimum reaction energy in meV/atom. White / 0 means stable. |
| `products.csv` | One row per pair: minimum reaction energy, mixing ratio, predicted products, full balanced reaction, each input's energy above hull and MP id, and notes (proxies, metastable inputs). |
| `reaction_curves/` | One plot per pair of reaction energy against mixing ratio. The products are labelled at each kink, and the minimum is marked in red. |
| `validation.csv` | This code's results next to Richards et al. 2016 (see [Validation](#validation)). |

## Method

For each electrolyte × electrode pair:

1. **Get the MP entries.** Fetch every MP entry in the combined chemical system with
   `MPRester.get_entries_in_chemsys`, restricted to GGA/GGA+U. MP's default
   **MaterialsProject2020Compatibility** corrections are applied.
2. **Build the phase diagram.** Build a `PhaseDiagram`, which is the 0 K convex hull.
3. **Compute the reaction energy.** Run `InterfacialReactivity(electrolyte, electrode, pd, norm=True, use_hull_energy=True)`.
   - For every mixing ratio *x* it computes
     `ΔE(x) = E_hull[x·c_ely + (1−x)·c_ele] − x·E_hull[c_ely] − (1−x)·E_hull[c_ele]`.
     That is the energy released if the mixture goes to its equilibrium phases.
   - *x* is the **atomic fraction of the electrolyte** (`norm=True`).
4. **Record the minimum.** The minimum of ΔE(x) over the kinks from `get_kinks()` is the maximum driving
   force. Its *x* and the equilibrium phases at that point are the predicted reaction products.
5. **Record each input's energy above hull separately.** With `use_hull_energy=True`, each endpoint is
   represented by the hull energy at its composition. A metastable input's own decomposition energy is
   therefore *not* part of the reaction energy, and the notes column flags any input more than
   25 meV/atom above hull.

This is a **closed system**: no Li reservoir is involved. That matches fabrication, where the stack is
sintered in its pristine, discharged state before any cycling.

### Materials (`config.yaml`)

All electrodes are in the pristine, lithiated (discharged) state.

| Role | Name | Formula used | Note |
|---|---|---|---|
| Electrolyte | LLZO | Li7La3Zr2O12 | |
| Electrolyte | LATP | LiTi2(PO4)3 | **Proxy**: Al-free |
| Electrolyte | LLTO | Li0.5La0.5TiO3 | **Proxy** for Li0.33La0.56TiO3 |
| Electrolyte | LiPON | Li3PO4 | **Proxy**: N-free |
| Electrolyte | LPSCl | Li6PS5Cl | |
| Electrolyte | Li3InCl6 | Li3InCl6 | |
| Electrode | LMO | LiMn2O4 | |
| Electrode | LTO | Li4Ti5O12 | |
| Electrode | LCO | LiCoO2 | |
| Electrode | NMC (LiNiO2) | LiNiO2 | **Proxy** for Ni-rich NMC |
| Electrode | LFP | LiFePO4 | |
| Electrode | Graphite | C | |

If MP has no entry with exactly a proxy's composition, the screen uses the hull phase mixture at that
composition, and `products.csv` notes this.

## Validation

This screen is checked against Richards, Miara, Wang, Kim & Ceder, *"Interface Stability in Solid-State
Batteries"*, Chem. Mater. **28**, 266 (2016), Figure 4.

**These are not the same quantity as the core screen.** Richards et al. report
**ΔΦ**, a grand-potential reaction energy (their eq 4):

- The interface is **open to Li**, at the Li chemical potential set by the cathode's computed average
  voltage. In other words, the cathode is in contact during operation.
- Energies are normalised per **non-Li** atom.

To validate the method, `screen.py` computes the same quantity:

- The cathode voltage comes from MP hull energies (for example LiCoO2/CoO2).
- `μLi = μLi(metal) − eV`.
- `GrandPotentialInterfacialReactivity` is run with `include_no_mixing_energy=True`.

`validation.csv` reports their ΔΦ, this code's ΔΦ, the difference, and a flag for any difference above
50 meV/atom. For contrast, it also lists the closed-system (fabrication) value for the same pair.

The pairs cover LLZO and Li3PS4 (the paper's "LPS") against LiCoO2, LiFePO4, LiMnO2 and LiNiO2, and
Li3PO4 against LiCoO2 and LiFePO4. Richards used LiMnO2 rather than LiMn2O4.

Notes on the comparison:

- **Reading error.** The reference numbers were **read by eye off a bar chart**, so they carry about
  ±0.02 eV/atom of reading error on top of any physics differences.
- **Expected sources of difference:**
  - MP data has changed a lot since 2015: new structures, r2SCAN-era reruns, and the MP2020 correction
    scheme replacing the older MP correction scheme.
  - Richards et al. anchored electrolyte formation energies to experimental thermochemistry
    (NIST-JANAF/Kubaschewski) where possible. This code uses MP DFT energies with MP2020 corrections only.
  - The computed cathode voltages differ slightly.
- **Disagreements are reported, not hidden.** Large disagreements are printed at the end of the run and
  flagged in the CSV. Check the flag column before quoting numbers from this screen.

## Assumptions and limitations

- **This is thermodynamics only, at 0 K, from DFT.** A negative reaction energy means the interface
  *can* react. It says nothing about *how fast*. Real laser sintering at 700 °C or more is also
  governed by:
  - kinetics (diffusion, nucleation barriers, short dwell times);
  - Li volatility (Li2O loss);
  - atmosphere (O2 partial pressure);
  - local melting.

  A small driving force may never be realised in a fast process, and a "stable" pair can still fail
  through Li loss or interdiffusion.
- **No entropy or temperature effects.** These are 0 K formation energies with no vibrational or
  configurational entropy and no gas-phase chemical potentials. At sintering temperatures, phase
  stability and O2 release can differ from what is shown here.
- **Proxy compositions.** Doped or non-stoichiometric materials (LATP, LLTO, LiPON, Ni-rich NMC) are
  represented by simple stoichiometric proxies. Dopants such as Al, Ta or Ga, and N in LiPON, can shift
  reaction energies and products. Cubic, Ta- or Al-doped LLZO is not the same as MP's ordered LLZO.
- **The results reflect MP data and its corrections.** If an input is metastable in MP (see the
  energy-above-hull columns), the endpoint used is the hull energy at that composition. Reaction
  energies within roughly ±25 meV/atom of zero are within DFT and correction uncertainty, so treat them
  as "marginal", not as clearly stable or clearly reactive.
- **Pristine (discharged) state only.** The core screen is a closed system with no Li exchange, which
  is right for fabrication.

  Stability **during cycling** is a separate question. The electrode then sets the Li chemical
  potential (open-Li, the electrochemical-window problem), and charged cathodes are far more oxidising.
  `--open-li` adds an optional first pass at this: for each electrode with a `voltage_pair` in
  `config.yaml`, it adds open-Li columns to `products.csv`, computed at that electrode's average voltage.
  This is a stretch-goal extension and has not been validated beyond the Richards comparison above.
- **Structure-free.** The screen ignores interfacial strain, specific orientations and amorphous
  phases. It treats graphite as pure C.

## Project layout

```
config.yaml   materials + validation reference values (edit this)
screen.py     the whole pipeline
cache/        MP query cache (git-ignored)
results/      outputs
```
