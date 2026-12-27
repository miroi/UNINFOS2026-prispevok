
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SPAĽOVANIE METÁNU – OPEN BABEL + ASE
Opravená verzia 4

Reakcia:
CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)

Funkcie:
1. Open Babel ako zdroj klasických silových polí.
2. ASE optimalizácia geometrie.
3. Diagnostika analytických gradientov.
4. Numerická kontrola analytických síl.
5. Automatické prepnutie na numerické sily.
6. Explicitná definícia molekulových väzieb.
7. Kontrola energetických jednotiek.
8. Geometrická validácia.
9. Vibračná analýza.
10. Detekcia imaginárnych frekvencií.
11. Výpočet ZPE.
12. Výpočet termochemických veličín.
13. Porovnanie piatich silových polí.
14. Export CSV.

UPOZORNENIE:
Klasické silové polia nemodelujú explicitne
elektronový tripletový stav kyslíka O2.
Výsledky reakčnej energetiky preto nie sú
automaticky porovnateľné s experimentom.
"""

import csv
import shutil
import traceback

from pathlib import Path

import numpy as np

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

GRADIENT_DELTA = 1.0e-4
GRADIENT_TOL = 1.0e-3

IMAGINARY_TOL = 20.0

BOND_TOL = 0.10
ANGLE_TOL = 5.0

TEMPERATURE = 298.15

OUTPUT_DIR = Path("vysledky_v4")

KCAL_TO_EV = 4.184 * kJ / mol
KJ_TO_EV = kJ / mol


# ============================================================
# 2. DEFINÍCIA MOLEKÚL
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


# ============================================================
# 3. POMOCNÉ FUNKCIE
# ============================================================

def energy_conversion(unit):

    unit = str(unit).lower().replace(" ", "")

    if "kcal" in unit:
        return KCAL_TO_EV

    if "kj" in unit:
        return KJ_TO_EV

    raise ValueError(
        f"Nepodporovaná energetická jednotka: {unit}"
    )


def get_bond_pairs(name, atoms):

    symbols = atoms.get_chemical_symbols()

    pairs = []

    if name == "CH4":

        carbon = symbols.index("C")

        for i, symbol in enumerate(symbols):

            if symbol == "H":
                pairs.append((carbon, i, 1))

    elif name == "O2":

        oxygens = [
            i for i, symbol in enumerate(symbols)
            if symbol == "O"
        ]

        if len(oxygens) != 2:
            raise ValueError("O2 musí obsahovať dva atómy O.")

        pairs.append((oxygens[0], oxygens[1], 2))

    elif name == "CO2":

        carbon = symbols.index("C")

        oxygens = [
            i for i, symbol in enumerate(symbols)
            if symbol == "O"
        ]

        if len(oxygens) != 2:
            raise ValueError("CO2 musí obsahovať dva atómy O.")

        for oxygen in oxygens:
            pairs.append((carbon, oxygen, 2))

    elif name == "H2O":

        oxygen = symbols.index("O")

        hydrogens = [
            i for i, symbol in enumerate(symbols)
            if symbol == "H"
        ]

        if len(hydrogens) != 2:
            raise ValueError("H2O musí obsahovať dva atómy H.")

        for hydrogen in hydrogens:
            pairs.append((oxygen, hydrogen, 1))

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
# 4. VYTVORENIE OBMOL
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
# 5. OPEN BABEL – ENERGIA A SILY
# ============================================================

def evaluate_openbabel(
    atoms,
    name,
    forcefield,
    calculate_gradient=True
):

    obmol = atoms_to_obmol(atoms, name)

    obff = ob.OBForceField.FindForceField(forcefield)

    if obff is None:

        raise RuntimeError(
            f"Silové pole {forcefield} nie je dostupné."
        )

    if not obff.Setup(obmol):

        raise RuntimeError(
            f"Setup zlyhal: {forcefield}, {name}"
        )

    unit = obff.GetUnit()
    conversion = energy_conversion(unit)

    analytical = bool(
        obff.HasAnalyticalGradients()
    )

    energy = obff.Energy(
        bool(calculate_gradient)
    )

    energy_ev = float(energy * conversion)

    forces = None

    if calculate_gradient:

        if not analytical:

            forces = None

        else:

            forces = np.zeros(
                (obmol.NumAtoms(), 3),
                dtype=float
            )

            for i in range(obmol.NumAtoms()):

                atom = obmol.GetAtom(i + 1)

                grad = obff.GetGradient(atom)

                # GetGradient vracia silu F = -dE/dx.
                # Znamienko preto nemeníme.

                forces[i] = np.array([
                    grad.GetX(),
                    grad.GetY(),
                    grad.GetZ()
                ]) * conversion

    return energy_ev, forces, analytical, unit


# ============================================================
# 6. NUMERICKÉ SILY
# ============================================================

def numerical_forces(
    atoms,
    name,
    forcefield,
    delta=GRADIENT_DELTA
):

    forces = np.zeros(
        (len(atoms), 3),
        dtype=float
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

    if analytical is None:

        print("    Analytické gradienty nie sú dostupné.")
        print("    Použijú sa numerické sily.")

        return {
            "mode": "NUMERICAL",
            "sign": 1,
            "max_error": np.nan,
            "rms_error": np.nan,
            "passed": False,
            "unit": unit,
            "has_analytical": False
        }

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
    print(f"    Analytické gradienty: {has_analytical}")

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
        print("    Použijú sa numerické sily.")

    return {
        "mode": mode,
        "sign": selected_sign,
        "max_error": best_error,
        "rms_error": best_rms,
        "error_plus": error_plus,
        "error_minus": error_minus,
        "passed": passed,
        "unit": unit,
        "has_analytical": has_analytical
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

        # Dôležité:
        # ASE Calculator má vlastnosť name iba na čítanie.
        # Preto používame vlastnú premennú molecule_name.

        self.molecule_name = name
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
            self.molecule_name,
            self.forcefield,
            calculate_gradient=(
                self.force_mode == "ANALYTICAL"
            )
        )

        self.results["energy"] = energy

        if self.force_mode == "ANALYTICAL":

            if analytical is None:

                raise RuntimeError(
                    "Analytické sily nie sú dostupné."
                )

            self.results["forces"] = (
                analytical * self.force_sign
            )

        else:

            self.results["forces"] = numerical_forces(
                atoms,
                self.molecule_name,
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

        indices = sorted(
            range(len(energies)),
            key=lambda i: abs(complex(energies[i]))
        )

        n_external = external_mode_count(geometry)

        internal = [
            energies[i]
            for i in indices[n_external:]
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
                for e in internal
            )
        )

        imaginary = []

        for energy in internal:

            freq = complex(energy / invcm)

            if abs(freq.imag) > IMAGINARY_TOL:

                imaginary.append(abs(freq.imag))

            elif freq.real < -IMAGINARY_TOL:

                imaginary.append(abs(freq.real))

        stable = len(imaginary) == 0

        print(
            "    Počet imaginárnych módov:",
            len(imaginary)
        )

        for freq in imaginary:

            print(f"      i{freq:.2f} cm-1")

        # ZPE iba z kladných reálnych módov.

        zpe = 0.0

        for energy in internal:

            freq = complex(energy / invcm)

            if (
                abs(freq.imag) <= IMAGINARY_TOL
                and freq.real > 0
            ):

                zpe += 0.5 * float(energy.real)

        # Termochemický výpočet.

        h_298 = np.nan

        if stable:

            try:

                positive_energies = [
                    float(e.real)
                    for e in internal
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
                    spin=SPECS[name]["spin"]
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

            print("    Termochémia preskočená.")

        return {
            "stable": stable,
            "imaginary_count": len(imaginary),
            "frequencies": [
                frequency_string(e)
                for e in internal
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
    print(f"MOLEKULA {name} | SILOVÉ POLE {forcefield}")
    print("=" * 70)

    atoms = molecule(name)

    atoms.center(vacuum=12.0)

    gradient = check_gradient(
        atoms,
        name,
        forcefield
    )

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

    print(f"    Konvergencia: {converged}")
    print(f"    Kroky: {optimizer.nsteps}")
    print(f"    E_opt: {e_opt:.8f} eV")
    print(f"    Max. sila: {max_force:.6e} eV/A")

    if not converged:

        return {
            "success": False,
            "gradient": gradient,
            "converged": False,
            "error": "Optimalizácia nekonvergovala."
        }

    geometry = validate_geometry(
        name,
        atoms
    )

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
        and results[name].get("success", False)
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
    print("SÚHRNNÉ POROVNANIE SILOVÝCH POLÍ")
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
            x.get("success", False)
            for x in molecules.values()
        )

        gradient_modes = [
            x["gradient"]["mode"]
            for x in molecules.values()
            if "gradient" in x
        ]

        numeric_count = gradient_modes.count("NUMERICAL")

        geom_count = sum(
            x["geometry"]["valid"]
            for x in molecules.values()
            if x.get("success", False)
            and "geometry" in x
        )

        imaginary = sum(
            x["vibration"]["imaginary_count"]
            for x in molecules.values()
            if x.get("success", False)
            and "vibration" in x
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
        "CH4 + 2 O2 -> CO2 + 2 H2O(g): "
        "približne -802.3 kJ/mol."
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
            "H298_eV",
            "Chyba"
        ])

        for ff, data in summary.items():

            for name, result in data["molecules"].items():

                grad = result.get("gradient", {})

                if result.get("success", False):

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
                        vib["h_298"],
                        ""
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
                        "",
                        result.get("error", "")
                    ])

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

    print("\nCSV súbory uložené v:", OUTPUT_DIR)


# ============================================================
# 15. HLAVNÝ PROGRAM
# ============================================================

def main():

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    print("=" * 75)
    print("SPAĽOVANIE METÁNU – OPEN BABEL + ASE – VERZIA 4")
    print("=" * 75)

    print(
        "\nReakcia: CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)"
    )

    print("\nDostupnosť silových polí:")

    available_forcefields = []

    for ff in FORCEFIELDS:

        try:

            available = ob.OBForceField.FindForceField(ff)

            if available:

                print(f"  {ff:<12} DOSTUPNÉ")
                available_forcefields.append(ff)

            else:

                print(f"  {ff:<12} NEDOSTUPNÉ")

        except Exception as exc:

            print(f"  {ff:<12} CHYBA: {exc}")

    print("\nNastavenia:")

    print("  fmax:", FMAX, "eV/A")
    print("  Max. krokov:", MAX_STEPS)
    print("  Gradient delta:", GRADIENT_DELTA, "A")
    print("  Gradient tolerancia:", GRADIENT_TOL, "eV/A")
    print("  Imaginárna frekvencia:", IMAGINARY_TOL, "cm-1")

    print("\nEnergetické jednotky sa zisťujú cez GetUnit().")
    print("Väzby sa vytvárajú explicitne.")
    print("Pri nezhode analytických síl sa použijú numerické sily.")

    summary = {}

    for ff in available_forcefields:

        print("\n\n")
        print("=" * 75)
        print(f"SILOVÉ POLE: {ff}")
        print("=" * 75)

        ff_results = {}

        for name in SPECS:

            try:

                result = analyze_molecule(name, ff)

                ff_results[name] = result

                if result.get("success", False):

                    print(f"\nVÝSLEDOK {name}: OK")

                else:

                    print(f"\nVÝSLEDOK {name}: ZLYHANIE")
                    print(result.get("error", "Neznáma chyba"))

            except Exception as exc:

                print(f"\nVÝPOČET {name} ZLYHAL:")
                print(str(exc))

                ff_results[name] = {
                    "success": False,
                    "error": str(exc)
                }

                traceback.print_exc()

        reaction = calculate_reaction(ff_results)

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

            print("\nReakčná energetika nedostupná.")

        summary[ff] = {
            "molecules": ff_results,
            "reaction": reaction
        }

    print_summary(summary)

    export_csv(summary)

    print("\nVýpočet ukončený.")


if __name__ == "__main__":
    main()

