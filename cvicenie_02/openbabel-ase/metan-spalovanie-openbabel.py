
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SPAĽOVANIE METÁNU – OPEN BABEL + ASE
Verzia 3

Reakcia:
CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)

Funkcie:
1. Open Babel ako zdroj klasických silových polí.
2. ASE optimalizácia geometrie.
3. Automatická diagnostika znamienka gradientu.
4. Numerická kontrola analytických síl.
5. Automatické prepnutie na numerické sily pri nezhode.
6. Explicitná definícia molekulových väzieb.
7. Kontrola jednotiek energie.
8. Kontrola geometrie.
9. Vibračná analýza.
10. Detekcia imaginárnych frekvencií.
11. ZPE a IdealGasThermo.
12. Súhrnná tabuľka piatich silových polí.
13. Export CSV.

UPOZORNENIE:
Klasické silové polia nemodelujú explicitne
elektronový tripletový stav kyslíka O2.
Výsledky reakčnej energetiky preto nie sú
automaticky porovnateľné s experimentom.
"""

import csv
import shutil
import warnings

from pathlib import Path

import numpy as np

from ase import Atoms
from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo

from ase.units import kJ, mol, invcm

from ase.calculators.calculator import (
    Calculator,
    all_properties,
    all_changes
)

from openbabel import openbabel as ob


# ============================================================
# 1. NASTAVENIA
# ============================================================

FORCEFIELDS = [
    "MMFF94",
    "MMFF94s",
    "GAFF",
    "UFF",
    "Ghemical"
]

FMAX = 0.0005
MAX_STEPS = 500

# Numerická derivácia energie
GRADIENT_DELTA = 1.0e-4

# Tolerancia analytického gradientu
GRADIENT_TOL = 1.0e-3

# Prah imaginárnych frekvencií
IMAGINARY_TOL = 20.0

# Geometrická tolerancia
BOND_TOL = 0.10
ANGLE_TOL = 5.0

TEMPERATURE = 298.15

OUTPUT_DIR = Path("vysledky_v3")

# Prevod kcal/mol -> eV
KCAL_TO_EV = 4.184 * kJ / mol

# Prevod kJ/mol -> eV
KJ_TO_EV = kJ / mol


# ============================================================
# 2. DEFINÍCIA MOLEKÚL A REFERENČNÝCH GEOMETRIÍ
# ============================================================

SPECS = {

    "CH4": {
        "geometry": "nonlinear",
        "symmetry": 12,
        "spin": 0,
        "bonds": [
            (0, 1, 1.087),
            (0, 2, 1.087),
            (0, 3, 1.087),
            (0, 4, 1.087)
        ],
        "angles": [
            (1, 0, 2, 109.47),
            (1, 0, 3, 109.47),
            (1, 0, 4, 109.47),
            (2, 0, 3, 109.47),
            (2, 0, 4, 109.47),
            (3, 0, 4, 109.47)
        ]
    },

    "O2": {
        "geometry": "linear",
        "symmetry": 2,
        "spin": 1,
        "bonds": [
            (0, 1, 1.208)
        ],
        "angles": []
    },

    "CO2": {
        "geometry": "linear",
        "symmetry": 2,
        "spin": 0,
        "bonds": [
            (0, 1, 1.160),
            (1, 2, 1.160)
        ],
        "angles": [
            (0, 1, 2, 180.0)
        ]
    },

    "H2O": {
        "geometry": "nonlinear",
        "symmetry": 2,
        "spin": 0,
        "bonds": [
            (0, 1, 0.958),
            (0, 2, 0.958)
        ],
        "angles": [
            (1, 0, 2, 104.5)
        ]
    }
}


# Explicitné väzby podľa chemickej štruktúry.
# Indexy atómov sú automaticky odvodené zo symbolov.

BOND_ORDERS = {
    "CH4": ("C", "H", 1),
    "O2": ("O", "O", 2),
    "CO2": ("C", "O", 2),
    "H2O": ("O", "H", 1)
}


# ============================================================
# 3. POMOCNÉ FUNKCIE
# ============================================================

def energy_conversion(unit):

    """
    Prevod energetických jednotiek Open Babel na eV.

    Open Babel bežne používa kcal/mol.
    Niektoré silové polia môžu používať kJ/mol.
    """

    unit = str(unit).lower().replace(" ", "")

    if "kcal" in unit:
        return KCAL_TO_EV

    if "kj" in unit:
        return KJ_TO_EV

    raise ValueError(
        f"Nepodporovaná energetická jednotka: {unit}"
    )


def get_bond_pairs(name, atoms):

    """
    Vytvorenie explicitnej konektivity molekuly.
    """

    first, second, order = BOND_ORDERS[name]

    symbols = atoms.get_chemical_symbols()

    pairs = []

    if name == "CH4":

        center = symbols.index("C")

        for i, symbol in enumerate(symbols):

            if symbol == "H":
                pairs.append((center, i, order))

    elif name == "O2":

        indices = [
            i for i, s in enumerate(symbols)
            if s == "O"
        ]

        pairs.append(
            (indices[0], indices[1], order)
        )

    elif name == "CO2":

        carbon = symbols.index("C")

        oxygens = [
            i for i, s in enumerate(symbols)
            if s == "O"
        ]

        for oxygen in oxygens:

            pairs.append(
                (carbon, oxygen, order)
            )

    elif name == "H2O":

        oxygen = symbols.index("O")

        hydrogens = [
            i for i, s in enumerate(symbols)
            if s == "H"
        ]

        for hydrogen in hydrogens:

            pairs.append(
                (oxygen, hydrogen, order)
            )

    return pairs


def angle_value(atoms, i, j, k):

    v1 = atoms.positions[i] - atoms.positions[j]
    v2 = atoms.positions[k] - atoms.positions[j]

    denominator = (
        np.linalg.norm(v1) * np.linalg.norm(v2)
    )

    if denominator < 1e-12:
        return np.nan

    cosine = np.dot(v1, v2) / denominator

    cosine = np.clip(cosine, -1.0, 1.0)

    return np.degrees(np.arccos(cosine))


def external_mode_count(geometry):

    return 5 if geometry == "linear" else 6


def frequency_string(energy):

    frequency = complex(energy / invcm)

    if abs(frequency.imag) > 1e-6:

        return f"i{abs(frequency.imag):.1f}"

    return f"{frequency.real:.1f}"


# ============================================================
# 4. VYTVORENIE OBMOL S EXPLICITNÝMI VÄZBAMI
# ============================================================

def atoms_to_obmol(atoms, name):

    obmol = ob.OBMol()

    obmol.BeginModify()

    for atom in atoms:

        a = obmol.NewAtom()

        a.SetAtomicNum(int(atom.number))

        a.SetVector(
            float(atom.position[0]),
            float(atom.position[1]),
            float(atom.position[2])
        )

    # Explicitné vytvorenie väzieb.
    # Nepoužívame ConnectTheDots ani PerceiveBondOrders.

    for i, j, order in get_bond_pairs(name, atoms):

        success = obmol.AddBond(
            int(i + 1),
            int(j + 1),
            int(order)
        )

        if not success:

            raise RuntimeError(
                f"Nepodarilo sa vytvoriť väzbu {i}-{j}"
            )

    obmol.EndModify()

    return obmol


# ============================================================
# 5. VYHODNOTENIE ENERGIE A SÍL OPEN BABEL
# ============================================================

def evaluate_openbabel(atoms, name, forcefield,
                       calculate_gradient=True):

    """
    Vytvorí nový OBMol a nový objekt silového poľa
    pre konkrétnu geometriu.

    Vracia:
        energy_ev
        forces_ev_angstrom
        analytical_gradient_available
        energy_unit
    """

    obmol = atoms_to_obmol(atoms, name)

    obff = ob.OBForceField.FindForceField(forcefield)

    if obff is None:

        raise RuntimeError(
            f"Silové pole {forcefield} nie je dostupné."
        )

    if not obff.Setup(obmol):

        raise RuntimeError(
            f"Setup zlyhal pre {forcefield}, molekula {name}"
        )

    unit = obff.GetUnit()

    conversion = energy_conversion(unit)

    analytical = bool(
        obff.HasAnalyticalGradients()
    )

    # Energia a prípadne gradient.
    energy = obff.Energy(
        bool(calculate_gradient)
    )

    energy_ev = energy * conversion

    forces = None

    if calculate_gradient:

        forces = np.zeros(
            (obmol.NumAtoms(), 3)
        )

        for i in range(obmol.NumAtoms()):

            atom = obmol.GetAtom(i + 1)

            grad = obff.GetGradient(atom)

            # Open Babel GetGradient vracia silu:
            # F = -grad(E).
            #
            # Preto znamienko NEOTÁČAME.

            forces[i] = np.array([
                grad.GetX(),
                grad.GetY(),
                grad.GetZ()
            ]) * conversion

    return (
        energy_ev,
        forces,
        analytical,
        unit
    )


# ============================================================
# 6. NUMERICKÉ SILY
# ============================================================

def numerical_forces(atoms, name, forcefield,
                     delta=GRADIENT_DELTA):

    """
    Výpočet síl pomocou centrálnej numerickej derivácie.

    F = -dE/dx
    """

    forces = np.zeros(
        (len(atoms), 3)
    )

    displaced = atoms.copy()

    for i in range(len(atoms)):

        for j in range(3):

            original = atoms.positions[i, j]

            displaced.positions[i, j] = original + delta

            e_plus = evaluate_openbabel(
                displaced,
                name,
                forcefield,
                calculate_gradient=False
            )[0]

            displaced.positions[i, j] = original - delta

            e_minus = evaluate_openbabel(
                displaced,
                name,
                forcefield,
                calculate_gradient=False
            )[0]

            displaced.positions[i, j] = original

            forces[i, j] = -(
                e_plus - e_minus
            ) / (2.0 * delta)

    return forces


# ============================================================
# 7. DIAGNOSTIKA GRADIENTOV
# ============================================================

def check_gradient(atoms, name, forcefield):

    print("\n  Diagnostika gradientov:")

    energy, analytical, has_analytical, unit = (
        evaluate_openbabel(
            atoms,
            name,
            forcefield,
            calculate_gradient=True
        )
    )

    numerical = numerical_forces(
        atoms,
        name,
        forcefield
    )

    # Porovnanie znamienok.
    error_plus = np.max(
        np.abs(analytical - numerical)
    )

    error_minus = np.max(
        np.abs(-analytical - numerical)
    )

    rms_plus = np.sqrt(
        np.mean((analytical - numerical) ** 2)
    )

    rms_minus = np.sqrt(
        np.mean((-analytical - numerical) ** 2)
    )

    print(f"    Jednotky Open Babel: {unit}")
    print(
        f"    Analytické gradienty: {has_analytical}"
    )

    print(
        f"    Chyba pri + znamienku: "
        f"{error_plus:.8e} eV/A"
    )

    print(
        f"    Chyba pri - znamienku: "
        f"{error_minus:.8e} eV/A"
    )

    print(
        f"    RMS pri + znamienku: "
        f"{rms_plus:.8e} eV/A"
    )

    print(
        f"    RMS pri - znamienku: "
        f"{rms_minus:.8e} eV/A"
    )

    if error_plus <= error_minus:

        selected_sign = 1
        best_error = error_plus
        best_rms = rms_plus

    else:

        selected_sign = -1
        best_error = error_minus
        best_rms = rms_minus

    passed = (
        has_analytical
        and best_error < GRADIENT_TOL
    )

    if passed:

        mode = "ANALYTICAL"

        print("    Výsledok: OK")
        print("    Použijú sa analytické sily.")

    else:

        mode = "NUMERICAL"

        print("    Výsledok: VAROVANIE")
        print(
            "    Analytické sily nesúhlasia s numerickými."
        )
        print(
            "    Kalkulátor prepne na numerické sily."
        )

    return {
        "mode": mode,
        "sign": selected_sign,
        "max_error": best_error,
        "rms_error": best_rms,
        "error_plus": error_plus,
        "error_minus": error_minus,
        "has_analytical": has_analytical,
        "passed": passed,
        "unit": unit
    }


# ============================================================
# 8. ASE KALKULÁTOR
# ============================================================

class OpenBabelFFCalculator(Calculator):

    implemented_properties = [
        "energy",
        "forces"
    ]

    def __init__(
        self,
        name,
        forcefield,
        force_mode="ANALYTICAL",
        force_sign=1,
        **kwargs
    ):

        super().__init__(**kwargs)

        self.name = name
        self.forcefield = forcefield

        self.force_mode = force_mode
        self.force_sign = force_sign

    def calculate(
        self,
        atoms=None,
        properties=all_properties,
        system_changes=all_changes
    ):

        super().calculate(
            atoms,
            properties,
            system_changes
        )

        energy, analytical, _, _ = evaluate_openbabel(
            atoms,
            self.name,
            self.forcefield,
            calculate_gradient=(
                self.force_mode == "ANALYTICAL"
            )
        )

        self.results["energy"] = energy

        if self.force_mode == "ANALYTICAL":

            self.results["forces"] = (
                analytical * self.force_sign
            )

        else:

            self.results["forces"] = numerical_forces(
                atoms,
                self.name,
                self.forcefield
            )


# ============================================================
# 9. GEOMETRICKÁ VALIDÁCIA
# ============================================================

def validate_geometry(name, atoms):

    spec = SPECS[name]

    print("\n  Geometrická validácia:")

    bond_errors = []
    angle_errors = []

    for i, j, reference in spec["bonds"]:

        distance = atoms.get_distance(i, j)

        error = distance - reference

        bond_errors.append(error)

        status = (
            "OK"
            if abs(error) <= BOND_TOL
            else "VAROVANIE"
        )

        print(
            f"    Väzba {i}-{j}: "
            f"{distance:.4f} A | "
            f"ref. {reference:.4f} A | "
            f"rozdiel {error:+.4f} A | "
            f"{status}"
        )

    for i, j, k, reference in spec["angles"]:

        angle = angle_value(atoms, i, j, k)

        error = angle - reference

        angle_errors.append(error)

        status = (
            "OK"
            if abs(error) <= ANGLE_TOL
            else "VAROVANIE"
        )

        print(
            f"    Uhol {i}-{j}-{k}: "
            f"{angle:.2f} stupnov | "
            f"ref. {reference:.2f} | "
            f"rozdiel {error:+.2f} | "
            f"{status}"
        )

    bond_rms = (
        np.sqrt(np.mean(np.array(bond_errors) ** 2))
        if bond_errors else np.nan
    )

    angle_rms = (
        np.sqrt(np.mean(np.array(angle_errors) ** 2))
        if angle_errors else np.nan
    )

    valid = (
        all(abs(x) <= BOND_TOL for x in bond_errors)
        and all(abs(x) <= ANGLE_TOL for x in angle_errors)
    )

    return {
        "valid": valid,
        "bond_rms": bond_rms,
        "angle_rms": angle_rms
    }


# ============================================================
# 10. VIBRAČNÁ ANALÝZA
# ============================================================

def vibrational_analysis(name, atoms, forcefield):

    print("\n  Vibračná analýza:")

    geometry = SPECS[name]["geometry"]

    vib_dir = Path(
        f"tmp_vib_{forcefield}_{name}"
    )

    if vib_dir.exists():

        shutil.rmtree(vib_dir)

    vib = Vibrations(
        atoms,
        name=str(vib_dir),
        delta=0.01
    )

    try:

        vib.run()

        energies = np.asarray(
            vib.get_energies()
        )

        # Vonkajšie módy identifikujeme ako módy
        # s najmenšou absolútnou frekvenciou.

        indices = sorted(
            range(len(energies)),
            key=lambda i: abs(complex(energies[i]))
        )

        n_external = external_mode_count(
            geometry
        )

        external = indices[:n_external]

        internal = indices[n_external:]

        internal_energies = [
            energies[i] for i in internal
        ]

        print("    Všetky frekvencie:")

        print(
            "    ",
            ", ".join(
                frequency_string(e)
                for e in energies
            )
        )

        print("    Vnútorné frekvencie:")

        print(
            "    ",
            ", ".join(
                frequency_string(e)
                for e in internal_energies
            )
        )

        # Kontrola imaginárnych módov.

        imaginary = []

        for energy in internal_energies:

            freq = complex(energy / invcm)

            if abs(freq.imag) > IMAGINARY_TOL:

                imaginary.append(
                    abs(freq.imag)
                )

            elif freq.real < -IMAGINARY_TOL:

                imaginary.append(
                    abs(freq.real)
                )

        stable = len(imaginary) == 0

        print(
            "    Počet imaginárnych módov:",
            len(imaginary)
        )

        for freq in imaginary:

            print(
                f"      i{freq:.2f} cm-1"
            )

        # ZPE: iba kladné reálne vnútorné módy.

        zpe = 0.0

        for energy in internal_energies:

            freq = complex(energy / invcm)

            if (
                abs(freq.imag) <= IMAGINARY_TOL
                and freq.real > 0
            ):

                zpe += 0.5 * float(energy.real)

        # Termochémia.

        h_298 = np.nan

        if stable:

            try:

                positive_energies = [
                    float(e.real)
                    for e in internal_energies
                    if (
                        abs(complex(e / invcm).imag)
                        <= IMAGINARY_TOL
                        and complex(e / invcm).real > 0
                    )
                ]

                thermo = IdealGasThermo(
                    vib_energies=positive_energies,
                    potentialenergy=atoms.get_potential_energy(),
                    atoms=atoms,
                    geometry=geometry,
                    symmetrynumber=SPECS[name]["symmetry"],
                    spin=SPECS[name]["spin"],
                    ignore_imag_modes=True
                )

                h_298 = thermo.get_enthalpy(
                    temperature=TEMPERATURE,
                    verbose=False
                )

            except Exception as exc:

                print(
                    "    Termochémia zlyhala:",
                    str(exc)
                )

        else:

            print(
                "    Termochémia preskočená."
            )

        return {
            "stable": stable,
            "imaginary_count": len(imaginary),
            "frequencies": [
                frequency_string(e)
                for e in internal_energies
            ],
            "zpe": zpe,
            "h_298": h_298
        }

    finally:

        try:
            vib.clean()
        except Exception:
            pass

        if vib_dir.exists():

            shutil.rmtree(vib_dir)


# ============================================================
# 11. ANALÝZA MOLEKULY
# ============================================================

def analyze_molecule(name, forcefield):

    print("\n" + "=" * 70)

    print(
        f"MOLEKULA {name} | SILOVÉ POLE {forcefield}"
    )

    print("=" * 70)

    atoms = molecule(name)

    atoms.center(vacuum=12.0)

    # --------------------------------------------------------
    # Diagnostika gradientov
    # --------------------------------------------------------

    gradient = check_gradient(
        atoms,
        name,
        forcefield
    )

    # --------------------------------------------------------
    # Kalkulátor podľa diagnostiky
    # --------------------------------------------------------

    atoms.calc = OpenBabelFFCalculator(
        name=name,
        forcefield=forcefield,
        force_mode=gradient["mode"],
        force_sign=gradient["sign"]
    )

    e_initial = atoms.get_potential_energy()

    print(
        f"\n  Počiatočná energia: {e_initial:.8f} eV"
    )

    # --------------------------------------------------------
    # Optimalizácia
    # --------------------------------------------------------

    print("\n  Optimalizácia:")

    optimizer = BFGS(
        atoms,
        logfile=None
    )

    converged = optimizer.run(
        fmax=FMAX,
        steps=MAX_STEPS
    )

    e_opt = atoms.get_potential_energy()

    forces = atoms.get_forces()

    max_force = np.max(
        np.linalg.norm(forces, axis=1)
    )

    print(
        f"    Konvergencia: {converged}"
    )

    print(
        f"    Kroky: {optimizer.nsteps}"
    )

    print(
        f"    E_opt: {e_opt:.8f} eV"
    )

    print(
        f"    Max. sila: {max_force:.6e} eV/A"
    )

    if not converged:

        return {
            "success": False,
            "gradient": gradient,
            "converged": False,
            "error": "Optimalizácia nekonvergovala."
        }

    # --------------------------------------------------------
    # Geometria
    # --------------------------------------------------------

    geometry = validate_geometry(
        name,
        atoms
    )

    # --------------------------------------------------------
    # Vibrácie
    # --------------------------------------------------------

    vibration = vibrational_analysis(
        name,
        atoms,
        forcefield
    )

    return {
        "success": True,
        "gradient": gradient,
        "converged": converged,
        "steps": optimizer.nsteps,
        "e_initial": e_initial,
        "e_opt": e_opt,
        "max_force": max_force,
        "geometry": geometry,
        "vibration": vibration,
        "atoms": atoms
    }


# ============================================================
# 12. REAKČNÁ ENERGETIKA
# ============================================================

def calculate_reaction(results):

    required = [
        "CH4",
        "O2",
        "CO2",
        "H2O"
    ]

    if not all(
        name in results
        and results[name]["success"]
        for name in required
    ):

        return None

    r = results

    dE = (
        r["CO2"]["e_opt"]
        + 2.0 * r["H2O"]["e_opt"]
        - r["CH4"]["e_opt"]
        - 2.0 * r["O2"]["e_opt"]
    )

    dZPE = (
        r["CO2"]["vibration"]["zpe"]
        + 2.0 * r["H2O"]["vibration"]["zpe"]
        - r["CH4"]["vibration"]["zpe"]
        - 2.0 * r["O2"]["vibration"]["zpe"]
    )

    dE0 = dE + dZPE

    enthalpies = [
        r[name]["vibration"]["h_298"]
        for name in required
    ]

    dH298 = np.nan

    if all(np.isfinite(x) for x in enthalpies):

        dH298 = (
            enthalpies[2]
            + 2.0 * enthalpies[3]
            - enthalpies[0]
            - 2.0 * enthalpies[1]
        )

    return {
        "dE": dE,
        "dZPE": dZPE,
        "dE0": dE0,
        "dH298": dH298,

        "dE_kJ": dE / KJ_TO_EV,
        "dZPE_kJ": dZPE / KJ_TO_EV,
        "dE0_kJ": dE0 / KJ_TO_EV,

        "dH298_kJ": (
            dH298 / KJ_TO_EV
            if np.isfinite(dH298)
            else np.nan
        )
    }


# ============================================================
# 13. SÚHRNNÁ TABUĽKA
# ============================================================

def print_summary(summary):

    print("\n\n")

    print("=" * 125)

    print(
        "SÚHRNNÉ POROVNANIE SILOVÝCH POLÍ"
    )

    print("=" * 125)

    print(
        f"{'Silové pole':<12}"
        f"{'Úspech':>9}"
        f"{'Gradient':>13}"
        f"{'Geom. OK':>11}"
        f"{'Imag.':>8}"
        f"{'dE':>14}"
        f"{'dZPE':>13}"
        f"{'dH298':>14}"
    )

    print("-" * 125)

    for ff, data in summary.items():

        molecules = data["molecules"]

        successful = sum(
            x["success"]
            for x in molecules.values()
        )

        gradient_modes = [
            x["gradient"]["mode"]
            for x in molecules.values()
            if "gradient" in x
        ]

        numeric_count = gradient_modes.count(
            "NUMERICAL"
        )

        geom_count = sum(
            x["geometry"]["valid"]
            for x in molecules.values()
            if x["success"]
        )

        imaginary = sum(
            x["vibration"]["imaginary_count"]
            for x in molecules.values()
            if x["success"]
        )

        reaction = data["reaction"]

        if reaction is None:

            dE = dZPE = dH = np.nan

        else:

            dE = reaction["dE_kJ"]
            dZPE = reaction["dZPE_kJ"]
            dH = reaction["dH298_kJ"]

        print(
            f"{ff:<12}"
            f"{successful:>5}/4"
            f"{numeric_count:>9} num."
            f"{geom_count:>7}/4"
            f"{imaginary:>8}"
            f"{dE:>14.2f}"
            f"{dZPE:>13.2f}"
            f"{dH:>14.2f}"
        )

    print("-" * 125)

    print(
        "\nExperimentálna reakčná entalpia "
        "pre H2O(g): približne -802.30 kJ/mol."
    )

    print(
        "Poznámka: Výsledky klasických silových polí "
        "nie sú automaticky porovnateľné s experimentom."
    )

    print(
        "Stĺpec Gradient udáva počet molekúl, "
        "pri ktorých sa použili numerické sily."
    )


# ============================================================
# 14. EXPORT CSV
# ============================================================

def export_csv(summary):

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    # --------------------------------------------------------
    # Molekuly
    # --------------------------------------------------------

    filename = OUTPUT_DIR / "molekuly.csv"

    with open(
        filename,
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.writer(
            file,
            delimiter=";"
        )

        writer.writerow([
            "Silove_pole",
            "Molekula",
            "Uspech",
            "Rezim_sil",
            "Gradient_max_eV_A",
            "Gradient_RMS_eV_A",
            "Konvergencia",
            "Kroky",
            "E_opt_eV",
            "Max_sila_eV_A",
            "Geometria_OK",
            "Bond_RMS_A",
            "Angle_RMS_deg",
            "Imaginarne_mody",
            "ZPE_eV",
            "H298_eV"
        ])

        for ff, data in summary.items():

            for name, result in data["molecules"].items():

                grad = result.get(
                    "gradient",
                    {}
                )

                if result["success"]:

                    geo = result["geometry"]
                    vib = result["vibration"]

                    writer.writerow([
                        ff,
                        name,
                        True,
                        grad.get("mode", ""),
                        grad.get("max_error", ""),
                        grad.get("rms_error", ""),
                        result["converged"],
                        result["steps"],
                        result["e_opt"],
                        result["max_force"],
                        geo["valid"],
                        geo["bond_rms"],
                        geo["angle_rms"],
                        vib["imaginary_count"],
                        vib["zpe"],
                        vib["h_298"]
                    ])

                else:

                    writer.writerow([
                        ff,
                        name,
                        False,
                        grad.get("mode", ""),
                        grad.get("max_error", ""),
                        grad.get("rms_error", ""),
                        result.get("converged", False),
                        "",
                        "",
                        "",
                        "",
                        "",
                        "",
                        "",
                        "",
                        ""
                    ])

    # --------------------------------------------------------
    # Reakčná energetika
    # --------------------------------------------------------

    filename = OUTPUT_DIR / "reakcna_energetika.csv"

    with open(
        filename,
        "w",
        newline="",
        encoding="utf-8"
    ) as file:

        writer = csv.writer(
            file,
            delimiter=";"
        )

        writer.writerow([
            "Silove_pole",
            "dE_kJ_mol",
            "dZPE_kJ_mol",
            "dE0_kJ_mol",
            "dH298_kJ_mol"
        ])

        for ff, data in summary.items():

            reaction = data["reaction"]

            if reaction is None:
                continue

            writer.writerow([
                ff,
                reaction["dE_kJ"],
                reaction["dZPE_kJ"],
                reaction["dE0_kJ"],
                reaction["dH298_kJ"]
            ])

    print(
        "\nCSV súbory uložené v:",
        OUTPUT_DIR
    )


# ============================================================
# 15. HLAVNÝ PROGRAM
# ============================================================

def main():

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    print("=" * 75)

    print(
        "SPAĽOVANIE METÁNU – OPEN BABEL + ASE – VERZIA 3"
    )

    print("=" * 75)

    print(
        "\nReakcia:"
        " CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)"
    )

    print("\nDostupnosť silových polí:")

    available_forcefields = []

    for ff in FORCEFIELDS:

        available = ob.OBForceField.FindForceField(ff)

        if available:

            print(f"  {ff:<12} DOSTUPNÉ")

            available_forcefields.append(ff)

        else:

            print(f"  {ff:<12} NEDOSTUPNÉ")

    print("\nNastavenia:")

    print("  fmax:", FMAX, "eV/A")
    print("  Max. kroky:", MAX_STEPS)

    print(
        "  Gradient delta:",
        GRADIENT_DELTA,
        "A"
    )

    print(
        "  Gradient tolerancia:",
        GRADIENT_TOL,
        "eV/A"
    )

    print(
        "  Imaginárna frekvencia:",
        IMAGINARY_TOL,
        "cm-1"
    )

    print(
        "\nEnergetické jednotky sa zisťujú cez GetUnit()."
    )

    print(
        "Väzby sa vytvárajú explicitne."
    )

    print(
        "Pri nezhode analytických síl sa použijú "
        "numerické sily."
    )

    summary = {}

    for ff in available_forcefields:

        print("\n\n")

        print("=" * 75)

        print(
            f"SILOVÉ POLE: {ff}"
        )

        print("=" * 75)

        ff_results = {}

        for name in SPECS:

            try:

                result = analyze_molecule(
                    name,
                    ff
                )

                ff_results[name] = result

                if result["success"]:

                    print(
                        f"\nVÝSLEDOK {name}: OK"
                    )

                else:

                    print(
                        f"\nVÝSLEDOK {name}: ZLYHANIE"
                    )

                    print(
                        result.get(
                            "error",
                            "Neznáma chyba"
                        )
                    )

            except Exception as exc:

                print(
                    f"\nVÝPOČET {name} ZLYHAL:"
                )

                print(str(exc))

                ff_results[name] = {
                    "success": False,
                    "error": str(exc)
                }

        reaction = calculate_reaction(
            ff_results
        )

        if reaction is not None:

            print("\n--- REAKČNÁ ENERGETIKA ---")

            print(
                f"dE elektronická: "
                f"{reaction['dE_kJ']:+.3f} kJ/mol"
            )

            print(
                f"dZPE: "
                f"{reaction['dZPE_kJ']:+.3f} kJ/mol"
            )

            print(
                f"dE(0 K): "
                f"{reaction['dE0_kJ']:+.3f} kJ/mol"
            )

            print(
                f"dH(298 K): "
                f"{reaction['dH298_kJ']:+.3f} kJ/mol"
            )

        else:

            print(
                "\nReakčná energetika nedostupná."
            )

        summary[ff] = {
            "molecules": ff_results,
            "reaction": reaction
        }

    print_summary(summary)

    export_csv(summary)

    print("\nVýpočet ukončený.")


if __name__ == "__main__":

    main()

