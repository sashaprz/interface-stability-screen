"""
interface-stability-screen
==========================

Which solid electrolyte / electrode pairs react chemically when they are
co-fabricated (e.g. an electrolyte layer laser-sintered onto an electrode)?

For each pair we ask a purely thermodynamic question using Materials Project
(MP) DFT energies: if the two phases are mixed in some ratio x, is there a set
of phases whose total energy is LOWER than the two pristine phases side by side?
If so, the interface has a driving force to react, and the phases at the
deepest point of that energy-vs-x curve are the most likely reaction products.

Usage:
    python screen.py               # core screen + validation
    python screen.py --open-li     # also the open-Li (cycling) stretch goal
    python screen.py --skip-validation

The MP API key is read from the MP_API_KEY environment variable.
"""

import argparse
import gzip
import logging
import math
import os
import pickle
import re
import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless: write PNGs, never open windows
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import yaml
from pymatgen.analysis.interface_reactions import (
    GrandPotentialInterfacialReactivity,
    InterfacialReactivity,
)
from pymatgen.analysis.phase_diagram import GrandPotentialPhaseDiagram, PhaseDiagram
from pymatgen.core import Composition, Element

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / "cache"
RESULTS_DIR = ROOT / "results"
CURVES_DIR = RESULTS_DIR / "reaction_curves"

log = logging.getLogger("screen")


# --------------------------------------------------------------------------
# Data access: MP entries, cached on disk per chemical system
# --------------------------------------------------------------------------

def get_entries(chemsys: list[str]):
    """All MP entries in the chemical system (and all its subsystems).

    get_entries_in_chemsys applies MP's default energy corrections
    (MaterialsProject2020Compatibility), which fix the known GGA/GGA+U errors
    for O2 binding, transition-metal oxides, etc. Without them, oxide reaction
    energies are badly off. We restrict to the GGA/GGA+U thermo type because
    that is the data the MP2020 scheme is fitted for.
    """
    key = "-".join(sorted(chemsys))
    cache_file = CACHE_DIR / f"entries_{key}.pkl.gz"
    if cache_file.exists():
        with gzip.open(cache_file, "rb") as fh:
            return pickle.load(fh)

    from mp_api.client import MPRester  # imported lazily: not needed on a cached rerun

    api_key = os.environ.get("MP_API_KEY")
    if not api_key:
        sys.exit("MP_API_KEY is not set and %s is not cached." % key)

    log.info("    fetching %s from Materials Project ...", key)
    t0 = time.time()
    with MPRester(api_key) as mpr:
        entries = mpr.get_entries_in_chemsys(
            sorted(chemsys),
            additional_criteria={"thermo_types": ["GGA_GGA+U"]},
        )
    log.info("    %d entries in %.0f s", len(entries), time.time() - t0)
    CACHE_DIR.mkdir(exist_ok=True)
    # pickle, not JSON: some MP entry fields have Element keys that JSON cannot encode
    with gzip.open(cache_file, "wb") as fh:
        pickle.dump(entries, fh)
    return entries


def elements_of(*formulas: str) -> list[str]:
    els = set()
    for f in formulas:
        els |= {el.symbol for el in Composition(f).elements}
    return sorted(els)


# --------------------------------------------------------------------------
# Thermodynamic helpers
# --------------------------------------------------------------------------

def e_above_hull(pd_: PhaseDiagram, formula: str):
    """Energy above hull (eV/atom) of the lowest-energy MP polymorph of `formula`.

    InterfacialReactivity is run with use_hull_energy=True, i.e. each endpoint is
    represented by the hull energy at its composition. If the real material is
    metastable in MP (E_hull > 0), its own decomposition is NOT counted in the
    reaction energy, so we report it separately. Returns (E_hull, mp-id), or
    (nan, None) if MP has no entry with exactly this composition (in which case
    the screen is effectively for the hull phase mixture at that composition).
    """
    target = Composition(formula).reduced_composition
    matches = [e for e in pd_.all_entries if e.composition.reduced_composition == target]
    if not matches:
        return math.nan, None
    best = min(matches, key=lambda e: e.energy_per_atom)
    return pd_.get_e_above_hull(best, allow_negative=True), getattr(best, "entry_id", None) or "?"


def li_chempot_at_voltage(pd_: PhaseDiagram, lithiated: str, delithiated: str):
    """Average voltage of an electrode and the Li chemical potential it sets.

    For  delithiated + n Li -> lithiated,  the average voltage vs Li/Li+ is
        V = -[E(lithiated) - E(delithiated) - n * mu_Li(metal)] / n
    using hull energies at each composition (so it is the equilibrium voltage).
    The cathode then fixes the Li chemical potential at the interface to
        mu_Li = mu_Li(metal) - e*V
    which is how Richards et al. (2016) put the interface "at the cathode voltage".
    """
    mu_li0 = pd_.get_reference_energy_per_atom(Composition("Li"))
    c_rich, c_poor = Composition(lithiated), Composition(delithiated)
    # Scale the poor composition so both have the same amount of non-Li host.
    host_rich = sum(v for el, v in c_rich.items() if el.symbol != "Li")
    host_poor = sum(v for el, v in c_poor.items() if el.symbol != "Li")
    c_poor = c_poor * (host_rich / host_poor)
    n_li = c_rich["Li"] - c_poor["Li"]
    e_rich = pd_.get_hull_energy(c_rich)
    e_poor = pd_.get_hull_energy(c_poor)
    voltage = -(e_rich - e_poor - n_li * mu_li0) / n_li
    return voltage, mu_li0 - voltage


def reaction_minimum(ir):
    """Most negative reaction energy, its mixing ratio and its products.

    get_kinks() walks the tie-line between the two (normalized) compositions
    and returns every point where the set of equilibrium phases changes. The
    reaction energy is piecewise linear between kinks, so its minimum is
    always at one of them. x is the molar fraction of the FIRST reactant
    (here: the electrolyte) on a per-atom basis.
    """
    best = None
    for kink in ir.get_kinks():
        _, x, energy, reaction = kink[:4]
        if best is None or energy < best[1]:
            best = (x, energy, reaction)
    x, energy, reaction = best
    if energy > -1e-6:  # no driving force anywhere along the tie-line
        return float(x), 0.0, ["none (stable)"], "no reaction"
    products = sorted(p.reduced_formula for p in reaction.products)
    return float(x), float(energy), products, str(reaction)


def plot_curve(ir, title: str, path: Path, ylabel: str):
    """Reaction energy vs mixing ratio, with the products at every kink.

    Drawn with matplotlib from get_kinks() (InterfacialReactivity.plot() returns
    a plotly figure that needs extra packages to save as PNG).
    """
    kinks = list(ir.get_kinks())
    xs = [k[1] for k in kinks]
    es = [k[2] * 1000 for k in kinks]  # meV/atom
    i_min = int(np.argmin(es))
    fig, (ax, ax_txt) = plt.subplots(1, 2, figsize=(10, 4.2), gridspec_kw={"width_ratios": [1.6, 1]})
    ax.axhline(0, color="0.6", lw=0.8)
    ax.plot(xs, es, "-o", color="#2a5d9f", ms=5)
    ax.plot(xs[i_min], es[i_min], "o", color="#c0392b", ms=9, zorder=5)
    # Number each kink on the curve; list its equilibrium phases in the side panel.
    lines = []
    for n, k in enumerate(kinks[1:-1], 1):
        ax.annotate(str(n), (k[1], k[2] * 1000), textcoords="offset points", xytext=(0, -13),
                    ha="center", fontsize=8, color="#c0392b" if n == i_min else "0.2")
        phases = " + ".join(sorted(p.reduced_formula for p in k[3].products))
        lines.append(f"{n}{'*' if n == i_min else ' '} x={k[1]:.2f}  {k[2]*1000:6.0f}  {phases}")
    ax.set_xlim(-0.02, 1.02)
    ax.set_xlabel("x  (atomic fraction of electrolyte in the mixture)")
    ax.set_ylabel(ylabel)
    ax.set_title(title, fontsize=10)
    ax_txt.axis("off")
    ax_txt.text(0, 1, "Equilibrium phases at each kink\n(* = most negative)\n\n" + ("\n".join(lines) or "no kinks: stable"),
                va="top", ha="left", family="monospace", fontsize=7, transform=ax_txt.transAxes, wrap=True)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def safe_name(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s).strip("_")


# --------------------------------------------------------------------------
# Core screen: pristine (discharged) materials, closed system
# --------------------------------------------------------------------------

def screen_pair(ely_name, ely, ele_name, ele, open_li: bool):
    """Closed-system interface reaction for one electrolyte/electrode pair.

    Closed system = no Li exchange with an external reservoir. That is the
    right model for co-fabrication: the stack is assembled and sintered BEFORE
    any cycling, so the only Li available is what the two materials contain.
    """
    elements = elements_of(ely["formula"], ele["formula"])
    entries = get_entries(elements)
    pd_ = PhaseDiagram(entries)

    # norm=True: compare the two materials per atom, so x is an atomic fraction.
    # use_hull_energy=True: endpoint energies come from the convex hull, so a
    # metastable MP polymorph cannot create a spurious "reaction" with itself.
    ir = InterfacialReactivity(
        Composition(ely["formula"]), Composition(ele["formula"]), pd_,
        norm=True, use_hull_energy=True,
    )
    x, e_min, products, reaction = reaction_minimum(ir)

    ehull_ely, id_ely = e_above_hull(pd_, ely["formula"])
    ehull_ele, id_ele = e_above_hull(pd_, ele["formula"])

    notes = [n for n in (ely.get("note"), ele.get("note")) if n]
    for label, eh, mid in ((ely_name, ehull_ely, id_ely), (ele_name, ehull_ele, id_ele)):
        if mid is None:
            notes.append(f"{label}: composition not in MP, hull phases used")
        elif eh > 0.025:
            notes.append(f"{label} is metastable in MP ({eh*1000:.0f} meV/atom above hull)")

    row = {
        "electrolyte": ely_name,
        "electrode": ele_name,
        "pair": f"{ely_name} | {ele_name}",
        "electrolyte_formula": ely["formula"],
        "electrode_formula": ele["formula"],
        "min_rxn_energy_meV_atom": round(e_min * 1000, 1),
        "mixing_ratio_x_electrolyte": round(x, 3),
        "predicted_products": " + ".join(products),
        "reaction": reaction,
        "electrolyte_e_above_hull_meV": round(ehull_ely * 1000, 1),
        "electrolyte_mp_id": id_ely,
        "electrode_e_above_hull_meV": round(ehull_ele * 1000, 1),
        "electrode_mp_id": id_ele,
        "n_entries": len(entries),
        "notes": "; ".join(notes),
    }

    plot_curve(ir, f"{ely_name} ({ely['formula']})  |  {ele_name} ({ele['formula']})",
               CURVES_DIR / f"{safe_name(ely_name)}__{safe_name(ele_name)}.png",
               "Reaction energy (meV/atom)")

    if open_li and ele.get("voltage_pair"):
        row.update(open_li_pair(ely["formula"], ele["formula"], ele["voltage_pair"], entries))
    return row


# --------------------------------------------------------------------------
# Open-Li analysis (stretch goal, and needed to reproduce Richards 2016)
# --------------------------------------------------------------------------

def open_li_pair(ely_formula, ele_formula, voltage_pair, base_entries=None):
    """Interface reaction open to a Li reservoir at the electrode's voltage.

    During cycling the electrode fixes the Li chemical potential, so Li can
    leave or enter the interface region. This is the grand-potential version
    of the screen (Richards et al. 2016, eq 4). Energies are per NON-Li atom,
    because the number of Li atoms is no longer conserved.
    """
    elements = elements_of(ely_formula, ele_formula, *voltage_pair)
    entries = base_entries if base_entries is not None and set(elements) <= set(
        elements_of(ely_formula, ele_formula)) else get_entries(elements)
    pd_ = PhaseDiagram(entries)
    voltage, mu_li = li_chempot_at_voltage(pd_, *voltage_pair)
    gpd = GrandPotentialPhaseDiagram(entries, {Element("Li"): mu_li})

    # include_no_mixing_energy=True: at x=0 and x=1 the pure phases may already
    # react with the Li reservoir (e.g. the electrolyte is oxidized at a
    # 4 V cathode). That "no mixing" part is counted, as in Richards' ΔΦ.
    ir = GrandPotentialInterfacialReactivity(
        Composition(ely_formula), Composition(ele_formula), gpd, pd_non_grand=pd_,
        norm=True, include_no_mixing_energy=True, use_hull_energy=True,
    )
    x, e_min, products, _ = reaction_minimum(ir)
    # Li is the open species: it appears in the reaction only as exchange with
    # the electrode's Li reservoir, not as a new phase at the interface.
    products = [p for p in products if p != "Li"]
    kinks = list(ir.get_kinks())
    no_mixing = min(kinks[0][2], kinks[-1][2])  # energies at x=0 and x=1 only
    return {
        "open_li_voltage_V": round(voltage, 2),
        "open_li_min_energy_meV_atom": round(e_min * 1000, 1),
        "open_li_no_mixing_meV_atom": round(no_mixing * 1000, 1),
        "open_li_mixing_ratio_x": round(x, 3),
        "open_li_products": " + ".join(products),
    }


def run_validation(cfg):
    """Compare against Richards et al., Chem. Mater. 28, 266 (2016), Figure 4.

    Their values are open-to-Li (ΔΦ at the cathode's average voltage), so we
    compute the same quantity. The closed-system value from the core screen is
    shown alongside to make clear that the two are different questions.
    """
    thr = cfg.get("validation_flag_threshold", 0.05)
    rows = []
    for v in cfg["validation"]:
        ely, cat = v["electrolyte"], v["cathode"]
        log.info("  validation: %s | %s", ely, cat)
        try:
            gp = open_li_pair(ely, cat, v["voltage_pair"])
            entries = get_entries(elements_of(ely, cat))
            ir = InterfacialReactivity(Composition(ely), Composition(cat), PhaseDiagram(entries),
                                       norm=True, use_hull_energy=True)
            closed = reaction_minimum(ir)[1]
        except Exception as exc:  # noqa: BLE001 - keep going, report it
            log.exception("    failed: %s", exc)
            rows.append({"electrolyte": ely, "cathode": cat, "flag": f"ERROR: {exc}"})
            continue

        mine = gp["open_li_min_energy_meV_atom"] / 1000
        diff = mine - v["ref_total"]
        flag = "OK" if abs(diff) <= thr else f"DISAGREES (>{thr*1000:.0f} meV/atom)"
        rows.append({
            "electrolyte": ely,
            "cathode": cat,
            "cathode_voltage_V (mine)": gp["open_li_voltage_V"],
            "richards_dPhi_eV_atom": v["ref_total"],
            "mine_dPhi_eV_atom": round(mine, 3),
            "diff_eV_atom": round(diff, 3),
            "richards_no_mixing_eV_atom": v["ref_no_mixing"],
            "mine_no_mixing_eV_atom": round(gp["open_li_no_mixing_meV_atom"] / 1000, 3),
            "mine_products": gp["open_li_products"],
            "mine_closed_system_eV_atom": round(closed, 3),
            "flag": flag,
        })
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "validation.csv", index=False)

    print("\nValidation vs Richards et al. 2016 (Fig. 4; open to Li at cathode voltage; eV per non-Li atom)")
    print("Reference values read off a bar chart: uncertainty ~±0.02 eV/atom.\n")
    cols = ["electrolyte", "cathode", "cathode_voltage_V (mine)", "richards_dPhi_eV_atom",
            "mine_dPhi_eV_atom", "diff_eV_atom", "mine_closed_system_eV_atom", "flag"]
    print(df[[c for c in cols if c in df.columns]].to_string(index=False))
    n_bad = int((df["flag"] != "OK").sum())
    if n_bad:
        print(f"\n!! {n_bad} of {len(df)} validation pairs disagree beyond "
              f"{thr*1000:.0f} meV/atom (or failed). See validation.csv and README.")
    return df


# --------------------------------------------------------------------------
# Outputs
# --------------------------------------------------------------------------

def plot_heatmap(df, electrolytes, electrodes):
    grid = df.pivot(index="electrolyte", columns="electrode", values="min_rxn_energy_meV_atom")
    grid = grid.reindex(index=list(electrolytes), columns=list(electrodes))
    vmax = np.nanmax(np.abs(grid.values)) if grid.notna().any().any() else 1
    fig, ax = plt.subplots(figsize=(1.35 * len(electrodes) + 2.5, 0.75 * len(electrolytes) + 1.8))
    # Diverging map centred on 0: white = no driving force (stable interface),
    # red = reacts. Reaction energies are <= 0 by construction, so only the
    # red half is used; the blue half is kept so 0 stays visually neutral.
    sns.heatmap(grid, annot=True, fmt=".0f", cmap="RdBu", center=0, vmin=-vmax, vmax=vmax,
                linewidths=0.5, linecolor="white", ax=ax,
                cbar_kws={"label": "Min. reaction energy (meV/atom)"})
    ax.set_xlabel("Electrode (pristine, lithiated)")
    ax.set_ylabel("Electrolyte")
    ax.set_title("Chemical reactivity at co-fabricated interfaces\n"
                 "(0 K DFT, Materials Project, closed system; 0 = stable)", fontsize=10)
    plt.setp(ax.get_xticklabels(), rotation=30, ha="right")
    plt.setp(ax.get_yticklabels(), rotation=0)
    fig.tight_layout()
    fig.savefig(RESULTS_DIR / "heatmap.png", dpi=200)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default=ROOT / "config.yaml", type=Path)
    parser.add_argument("--open-li", action="store_true",
                        help="also compute open-Li (cycling) reaction energies at each electrode's voltage")
    parser.add_argument("--skip-validation", action="store_true")
    args = parser.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    logging.getLogger("mp_api").setLevel(logging.WARNING)
    cfg = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    electrolytes, electrodes = cfg["electrolytes"], cfg["electrodes"]
    CURVES_DIR.mkdir(parents=True, exist_ok=True)

    pairs = [(a, b) for a in electrolytes for b in electrodes]
    rows = []
    for i, (ely_name, ele_name) in enumerate(pairs, 1):
        ely, ele = electrolytes[ely_name], electrodes[ele_name]
        log.info("[%d/%d] %s (%s) | %s (%s)", i, len(pairs), ely_name, ely["formula"],
                 ele_name, ele["formula"])
        try:
            row = screen_pair(ely_name, ely, ele_name, ele, args.open_li)
            log.info("    min %.0f meV/atom at x=%.2f -> %s", row["min_rxn_energy_meV_atom"],
                     row["mixing_ratio_x_electrolyte"], row["predicted_products"])
        except Exception as exc:  # noqa: BLE001 - one bad pair must not stop the screen
            log.exception("    FAILED: %s", exc)
            row = {"electrolyte": ely_name, "electrode": ele_name, "pair": f"{ely_name} | {ele_name}",
                   "notes": f"FAILED: {exc}"}
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "products.csv", index=False)
    plot_heatmap(df, electrolytes, electrodes)
    log.info("\nWrote results/products.csv, results/heatmap.png, results/reaction_curves/")

    if not args.skip_validation and cfg.get("validation"):
        run_validation(cfg)


if __name__ == "__main__":
    main()
