#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
metan-spalovanie-openbabel.py

Modelová analýza reakcie:

    CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)

Použité silové polia Open Babel:
    MMFF94, MMFF94s, GAFF, UFF, Ghemical

Použité nástroje:
    - Open Babel: energia a sily silového poľa
    - ASE: optimalizácia geometrie, vibrácie a termochémia
    - CSV: uloženie výsledkov

OPRAVA:
Open Babel nemá jednotný systém jednotiek gradientu:
    - MMFF94/MMFF94s: kcal/mol/Å
    - GAFF/UFF/Ghemical: kJ/mol/Å
Prevod na eV/Å je preto podmienený podľa silového poľa.

UPOZORNENIE:
Klasické silové polia nie sú reaktívne modely.
Výsledné reakčné entalpie preto nemožno považovať
za kvantitatívne spoľahlivé predpovede spaľovania.
"""

import csv
import math
import os
import traceback

import numpy as np

from ase.build import molecule
from ase.calculators.calculator import Calculator, all_changes
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo

from openbabel import openbabel as ob


# ============================================================
# ZÁKLADNÉ NASTAVENIA
# ============================================================

FORCE_FIELDS = [
    "MMFF94",
    "MMFF94s",
    "GAFF",
    "UFF",
    "Ghemical",
]

MOLECULE_NAMES = ["CH4", "O2", "CO2", "H2O"]

TEMPERATURE = 298.15       # K
PRESSURE = 101325.0        # Pa

FMAX = 0.01                # eV/Å
MAX_STEPS = 1000

# Prevody jednotiek
KCAL_MOL_TO_EV = 0.0433641153087705
EV_TO_KJ_MOL = 96.4853321233
EV_TO_CM1 = 8065.544005

# Tolerancie geometrie
BOND_TOL = 0.15            # Å
ANGLE_TOL = 15.0           # stupne

# Počet vonkajších módov:
# lineárna molekula: 3 translácie + 2 rotácie = 5
# nelineárna molekula: 3 translácie + 3 rotácie = 6
EXTERNAL_MODES_LINEAR = 5
EXTERNAL_MODES_NONLINEAR = 6

OUTPUT_CSV = "vysledky_spalovania_metanu.csv"


# ============================================================
# REFERENČNÉ PARAMETRE MOLEKÚL
# ============================================================

SPECS = {
    "CH4": {
        "geometry": "nonlinear",
        "symmetry": 12,
        "spin": 0,
    },

    "O2": {
        "geometry": "linear",
        "symmetry": 2,
        "spin": 1,
    },

    "CO2": {
        "geometry": "linear",
        "symmetry": 2,
        "spin": 0,
    },

    "H2O": {
        "geometry": "nonlinear",
        "symmetry": 2,
        "spin": 0,
    },
}


# ============================================================
# POMOCNÉ FUNKCIE
# ============================================================

def distance(atoms, i, j):
    """Vzdialenosť dvoch atómov v Å."""
    return float(atoms.get_distance(i, j))


def angle(atoms, i, j, k):
    """Uhol i-j-k v stupňoch."""
    return float(atoms.get_angle(i, j, k))


def get_indices(atoms, symbol):
    """Vráti indexy všetkých atómov daného prvku."""
    return [
        i
        for i, atom_symbol in enumerate(
            atoms.get_chemical_symbols()
        )
        if atom_symbol == symbol
    ]


def get_bond_pairs(molecule_name, atoms):
    """
    Vytvorí dvojice atómov pre kontrolu dĺžok väzieb.

    Indexy sa určujú podľa chemických značiek.
    Funkcia teda nezávisí od poradia atómov v ASE.
    """

    indices = {
        symbol: get_indices(atoms, symbol)
        for symbol in set(atoms.get_chemical_symbols())
    }

    if molecule_name == "CH4":
        carbon = indices["C"][0]

        return [
            (carbon, hydrogen, 1.09)
            for hydrogen in indices["H"]
        ]

    if molecule_name == "O2":
        oxygen = indices["O"]

        return [
            (oxygen[0], oxygen[1], 1.21)
        ]

    if molecule_name == "CO2":
        carbon = indices["C"][0]

        return [
            (carbon, oxygen, 1.16)
            for oxygen in indices["O"]
        ]

    if molecule_name == "H2O":
        oxygen = indices["O"][0]

        return [
            (oxygen, hydrogen, 0.958)
            for hydrogen in indices["H"]
        ]

    raise ValueError(f"Neznáma molekula: {molecule_name}")


def get_angle_indices(molecule_name, atoms):
    """Vráti indexy atómov pre kontrolu väzbových uhlov."""

    indices = {
        symbol: get_indices(atoms, symbol)
        for symbol in set(atoms.get_chemical_symbols())
    }

    if molecule_name == "CH4":
        carbon = indices["C"][0]
        hydrogens = indices["H"]

        pairs = []

        for i in range(len(hydrogens)):
            for j in range(i + 1, len(hydrogens)):
                pairs.append(
                    (
                        hydrogens[i],
                        carbon,
                        hydrogens[j],
                        109.47,
                    )
                )

        return pairs

    if molecule_name == "CO2":
        oxygen = indices["O"]
        carbon = indices["C"][0]

        return [
            (oxygen[0], carbon, oxygen[1], 180.0)
        ]

    if molecule_name == "H2O":
        oxygen = indices["O"][0]
        hydrogens = indices["H"]

        return [
            (
                hydrogens[0],
                oxygen,
                hydrogens[1],
                104.5,
            )
        ]

    return []


# ============================================================
# OPEN BABEL ASE KALKULÁTOR
# ============================================================

class OpenBabelFFCalculator(Calculator):
    """
    ASE kalkulátor využívajúci silové pole Open Babel.

    Jednotky gradientu závisia od silového poľa:
        - MMFF94/MMFF94s: kcal/mol/Å
        - GAFF/UFF/Ghemical: kJ/mol/Å

    Prevod na eV/Å je preto podmienený.
    """

    implemented_properties = ["energy", "forces"]

    def __init__(self, forcefield_name, molecule_name):
        super().__init__()

        self.forcefield_name = forcefield_name
        self.molecule_name = molecule_name

        self.forcefield = ob.OBForceField.FindForceField(
            forcefield_name
        )

        if self.forcefield is None:
            raise RuntimeError(
                f"Silové pole {forcefield_name} nie je dostupné."
            )

        # Podmienený prevod jednotiek podľa silového poľa
        if forcefield_name in ("MMFF94", "MMFF94s"):
            self.unit_factor = KCAL_MOL_TO_EV
        else:
            # GAFF, UFF, Ghemical: gradient v kJ/mol/Å
            self.unit_factor = 1.0 / EV_TO_KJ_MOL

    def calculate(
        self,
        atoms=None,
        properties=("energy",),
        system_changes=all_changes,
    ):
        super().calculate(
            atoms,
            properties,
            system_changes,
        )

        # Vytvorenie XYZ reťazca z aktuálnej geometrie ASE.
        xyz_lines = [
            str(len(atoms)),
            f"{self.molecule_name} generated by ASE",
        ]

        for symbol, position in zip(
            atoms.get_chemical_symbols(),
            atoms.get_positions(),
        ):
            xyz_lines.append(
                f"{symbol:2s} "
                f"{position[0]: .12f} "
                f"{position[1]: .12f} "
                f"{position[2]: .12f}"
            )

        xyz_string = "\n".join(xyz_lines) + "\n"

        conversion = ob.OBConversion()
        conversion.SetInFormat("xyz")

        ob_mol = ob.OBMol()

        if not conversion.ReadString(ob_mol, xyz_string):
            raise RuntimeError(
                f"Open Babel nedokázal načítať "
                f"molekulu {self.molecule_name}."
            )

        if not self.forcefield.Setup(ob_mol):
            raise RuntimeError(
                f"Silové pole {self.forcefield_name} "
                f"nedokázalo nastaviť molekulu "
                f"{self.molecule_name}."
            )

        # Energia v jednotkách silového poľa (kcal/mol alebo kJ/mol).
        energy_raw = float(self.forcefield.Energy())

        # Prevod energie na eV.
        energy_ev = energy_raw * self.unit_factor

        forces = []

        # Atómy Open Babel sú iterované v poradí 1, 2, ...
        for atom in ob.OBMolAtomIter(ob_mol):

            gradient = self.forcefield.GetGradient(atom)

            fx = gradient.GetX() * self.unit_factor
            fy = gradient.GetY() * self.unit_factor
            fz = gradient.GetZ() * self.unit_factor

            forces.append([fx, fy, fz])

        forces = np.asarray(forces, dtype=float)

        if forces.shape != (len(atoms), 3):
            raise RuntimeError(
                "Počet vypočítaných síl nezodpovedá "
                "počtu atómov."
            )

        if not np.isfinite(energy_ev):
            raise RuntimeError(
                "Vypočítaná energia nie je konečná."
            )

        if not np.all(np.isfinite(forces)):
            raise RuntimeError(
                "Vypočítané sily obsahujú neplatné hodnoty."
            )

        self.results["energy"] = energy_ev
        self.results["forces"] = forces


# ============================================================
# KONTROLA DOSTUPNOSTI SILOVÝCH POLÍ
# ============================================================

def check_forcefields():

    print("\n" + "=" * 70)
    print("KONTROLA DOSTUPNOSTI SILOVÝCH POLÍ")
    print("=" * 70)

    available = []

    for name in FORCE_FIELDS:

        ff = ob.OBForceField.FindForceField(name)

        if ff is not None:
            print(f"[OK] {name}")
            available.append(name)
        else:
            print(f"[NEDOSTUPNÉ] {name}")

    if not available:
        raise RuntimeError(
            "Nie je dostupné žiadne požadované silové pole."
        )

    return available


# ============================================================
# VYTVORENIE MOLEKULY
# ============================================================

def create_molecule(name):
    """Vytvorí molekulu pomocou ASE."""

    atoms = molecule(name)

    # Dostatočne veľká bunka pre izolovanú molekulu.
    atoms.center(vacuum=8.0)

    atoms.info["molecule_name"] = name

    return atoms


# ============================================================
# KONTROLA GEOMETRIE
# ============================================================

def validate_geometry(molecule_name, atoms):
    """
    Skontroluje dĺžky väzieb a väzbové uhly.
    """

    errors = []
    measurements = []

    # Kontrola dĺžok väzieb.
    for i, j, reference in get_bond_pairs(
        molecule_name,
        atoms,
    ):

        value = distance(atoms, i, j)
        difference = abs(value - reference)

        measurements.append(
            f"d({i}-{j})={value:.3f} Å"
        )

        if difference > BOND_TOL:
            errors.append(
                f"Väzba {i}-{j}: {value:.3f} Å "
                f"(referencia {reference:.3f} Å)"
            )

    # Kontrola uhlov.
    for i, j, k, reference in get_angle_indices(
        molecule_name,
        atoms,
    ):

        value = angle(atoms, i, j, k)
        difference = abs(value - reference)

        measurements.append(
            f"uhol {i}-{j}-{k}={value:.2f}°"
        )

        if difference > ANGLE_TOL:
            errors.append(
                f"Uhol {i}-{j}-{k}: {value:.2f}° "
                f"(referencia {reference:.2f}°)"
            )

    return {
        "valid": len(errors) == 0,
        "measurements": measurements,
        "errors": errors,
    }


# ============================================================
# VIBRAČNÁ ANALÝZA
# ============================================================

def vibrational_analysis(atoms, label):
    """
    Vypočíta vibračné energie pomocou ASE Vibrations.

    DÔLEŽITÉ:
    Najprv sa musí zavolať vibrations.run().
    Ten vypočíta sily pre posunuté geometrie.
    Až následne možno načítať vibračné energie.

    Najnižších 5 alebo 6 módov sa približne považuje
    za translačné a rotačné módy izolovanej molekuly.

    Toto odfiltrovanie je zjednodušenie, nie presná
    projekcia translačných a rotačných pohybov.
    """

    vibration_name = (
        "vib_" + label.replace("/", "_").replace(" ", "_")
    )

    vibrations = Vibrations(
        atoms,
        name=vibration_name,
        delta=0.01,
        nfree=2,
    )

    try:
        vibrations.run()
        energies = vibrations.get_energies()
    finally:
        vibrations.clean()

    energies = np.asarray(energies, dtype=complex)

    # Zoradenie módov podľa absolútnej hodnoty energie.
    order = np.argsort(np.abs(energies))
    energies = energies[order]

    molecule_name = atoms.info["molecule_name"]

    if SPECS[molecule_name]["geometry"] == "linear":
        external_modes = EXTERNAL_MODES_LINEAR
    else:
        external_modes = EXTERNAL_MODES_NONLINEAR

    if len(energies) <= external_modes:
        raise RuntimeError(
            "Nedostatočný počet vibračných módov."
        )

    # Odstránenie približných vonkajších módov.
    internal = energies[external_modes:]

    frequencies = []
    imaginary_count = 0

    for energy in internal:

        if abs(energy.imag) > 1e-7:

            imaginary_count += 1

            frequencies.append(
                -abs(energy.imag) * EV_TO_CM1
            )

        else:

            frequencies.append(
                energy.real * EV_TO_CM1
            )

    stable = imaginary_count == 0

    # Kladné reálne vibračné energie pre termochémiu.
    positive_energies = [
        float(energy.real)
        for energy in internal
        if abs(energy.imag) <= 1e-7
        and energy.real > 0
    ]

    return {
        "frequencies_cm1": frequencies,
        "imaginary_count": imaginary_count,
        "stable": stable,
        "positive_energies_ev": positive_energies,
    }


# ============================================================
# TERMOCHEMICKÉ VÝPOČTY
# ============================================================

def calculate_thermochemistry(
    atoms,
    molecule_name,
    vibrational_data,
):
    """
    Vypočíta entalpiu ideálneho plynu pomocou ASE
    IdealGasThermo.

    Výsledok zahŕňa:
        - elektronickú energiu,
        - nulovú vibračnú energiu,
        - tepelné príspevky podľa harmonického modelu.
    """

    vib_energies = (
        vibrational_data["positive_energies_ev"]
    )

    if not vib_energies:
        raise RuntimeError(
            "Nie sú dostupné kladné vibračné energie."
        )

    spec = SPECS[molecule_name]

    thermo = IdealGasThermo(
        vib_energies=np.asarray(
            vib_energies,
            dtype=float,
        ),
        atoms=atoms,
        geometry=spec["geometry"],
        symmetrynumber=spec["symmetry"],
        spin=spec["spin"],
        potentialenergy=atoms.get_potential_energy(),
    )

    enthalpy_ev = thermo.get_enthalpy(
        temperature=TEMPERATURE,
        verbose=False,
    )

    return float(enthalpy_ev)


# ============================================================
# ANALÝZA JEDNEJ MOLEKULY
# ============================================================

def analyze_molecule(molecule_name, forcefield_name):

    print("\n" + "-" * 70)
    print(
        f"MOLEKULA: {molecule_name} | "
        f"SILOVÉ POLE: {forcefield_name}"
    )
    print("-" * 70)

    result = {
        "molecule": molecule_name,
        "forcefield": forcefield_name,

        "optimization_success": False,
        "geometry_valid": False,
        "vibration_stable": False,

        "energy_ev": None,
        "enthalpy_ev": None,
        "enthalpy_kj_mol": None,

        "imaginary_modes": None,
        "geometry": "",
        "error": "",
    }

    try:

        # Vytvorenie molekuly.
        atoms = create_molecule(molecule_name)

        # Pripojenie Open Babel kalkulátora.
        calculator = OpenBabelFFCalculator(
            forcefield_name,
            molecule_name,
        )

        atoms.calc = calculator

        # ----------------------------------------------------
        # OPTIMALIZÁCIA GEOMETRIE
        # ----------------------------------------------------

        optimizer = BFGS(
            atoms,
            logfile=None,
            trajectory=None,
        )

        converged = optimizer.run(
            fmax=FMAX,
            steps=MAX_STEPS,
        )

        result["optimization_success"] = bool(converged)

        energy_ev = atoms.get_potential_energy()

        result["energy_ev"] = float(energy_ev)

        print(
            "Optimalizácia: "
            + (
                "konvergovaná"
                if converged
                else "NEDOKONVERGOVANÁ"
            )
        )

        print(f"Energia: {energy_ev:.8f} eV")

        # ----------------------------------------------------
        # GEOMETRICKÁ KONTROLA
        # ----------------------------------------------------

        geometry_result = validate_geometry(
            molecule_name,
            atoms,
        )

        result["geometry_valid"] = (
            geometry_result["valid"]
        )

        result["geometry"] = "; ".join(
            geometry_result["measurements"]
        )

        for measurement in geometry_result["measurements"]:
            print("  " + measurement)

        if geometry_result["valid"]:

            print(
                "[OK] Geometria vyhovuje nastaveným toleranciám."
            )

        else:

            print("[VAROVANIE] Geometria nevyhovuje:")

            for error in geometry_result["errors"]:
                print("  - " + error)

        # ----------------------------------------------------
        # VIBRAČNÁ ANALÝZA
        # ----------------------------------------------------

        vibration_result = vibrational_analysis(
            atoms,
            f"{forcefield_name}_{molecule_name}",
        )

        result["vibration_stable"] = (
            vibration_result["stable"]
        )

        result["imaginary_modes"] = (
            vibration_result["imaginary_count"]
        )

        print("Vibračné frekvencie (cm⁻¹):")

        for frequency in vibration_result["frequencies_cm1"]:
            print(f"  {frequency: .2f}")

        print(
            "Imaginárne interné módy:",
            vibration_result["imaginary_count"],
        )

        if vibration_result["stable"]:

            print(
                "[OK] Bez zistených imaginárnych interných módov."
            )

        else:

            print(
                "[VAROVANIE] Molekula má imaginárne interné módy."
            )

        # ----------------------------------------------------
        # TERMOCHEMICKÝ VÝPOČET
        # ----------------------------------------------------

        if (
            converged
            and geometry_result["valid"]
            and vibration_result["stable"]
        ):

            enthalpy_ev = calculate_thermochemistry(
                atoms,
                molecule_name,
                vibration_result,
            )

            result["enthalpy_ev"] = enthalpy_ev

            result["enthalpy_kj_mol"] = (
                enthalpy_ev * EV_TO_KJ_MOL
            )

            print(
                f"Entalpia H({TEMPERATURE:.2f} K): "
                f"{result['enthalpy_kj_mol']:.3f} kJ/mol"
            )

        else:

            print(
                "[VAROVANIE] Termochémia sa nevypočíta, "
                "pretože neprešli všetky kontroly."
            )

    except Exception as exc:

        result["error"] = str(exc)

        print(f"[CHYBA] {exc}")

        if os.environ.get("DEBUG", "0") == "1":
            traceback.print_exc()

    return result


# ============================================================
# VÝPOČET REAKČNEJ ENTALPIE
# ============================================================

def calculate_reaction(results, forcefield_name):
    """
    Reakcia:

        CH4 + 2 O2 -> CO2 + 2 H2O

    Výpočet sa vykoná iba vtedy, ak všetky molekuly
    prešli optimalizáciou, geometrickou a vibračnou
    kontrolou a majú konečnú entalpiu.
    """

    by_name = {
        result["molecule"]: result
        for result in results
        if result["forcefield"] == forcefield_name
    }

    required = ["CH4", "O2", "CO2", "H2O"]

    if any(name not in by_name for name in required):

        print(
            f"\n[{forcefield_name}] Chýbajú výsledky "
            "pre niektoré molekuly."
        )

        return None

    for name in required:

        item = by_name[name]

        checks_passed = (
            item["optimization_success"]
            and item["geometry_valid"]
            and item["vibration_stable"]
            and item["enthalpy_ev"] is not None
            and math.isfinite(item["enthalpy_ev"])
        )

        if not checks_passed:

            print(
                f"\n[{forcefield_name}] Reakčná entalpia "
                f"nebola vypočítaná: molekula {name} "
                f"neprešla všetkými kontrolami."
            )

            return None

    h_ch4 = by_name["CH4"]["enthalpy_ev"]
    h_o2 = by_name["O2"]["enthalpy_ev"]
    h_co2 = by_name["CO2"]["enthalpy_ev"]
    h_h2o = by_name["H2O"]["enthalpy_ev"]

    # ΔH = H(produkty) - H(reaktanty)
    delta_h_ev = (
        h_co2
        + 2.0 * h_h2o
        - h_ch4
        - 2.0 * h_o2
    )

    delta_h_kj = delta_h_ev * EV_TO_KJ_MOL

    return {
        "forcefield": forcefield_name,
        "delta_h_ev": delta_h_ev,
        "delta_h_kj_mol": delta_h_kj,
        "valid": True,
    }


# ============================================================
# CSV VÝSTUP
# ============================================================

def save_csv(results, reaction_results, filename):
    """Uloží výsledky molekúl a reakcií do CSV."""

    with open(
        filename,
        "w",
        newline="",
        encoding="utf-8-sig",
    ) as csvfile:

        writer = csv.writer(
            csvfile,
            delimiter=";",
        )

        writer.writerow([
            "Typ",
            "Silové pole",
            "Molekula",
            "Optimalizácia",
            "Geometria OK",
            "Vibrácie stabilné",
            "Imaginárne módy",
            "Energia (eV)",
            "Entalpia (kJ/mol)",
            "Geometria",
            "Reakčná entalpia (kJ/mol)",
            "Chyba",
        ])

        # Výsledky jednotlivých molekúl.
        for item in results:

            writer.writerow([
                "Molekula",
                item["forcefield"],
                item["molecule"],
                item["optimization_success"],
                item["geometry_valid"],
                item["vibration_stable"],
                item["imaginary_modes"],
                item["energy_ev"],
                item["enthalpy_kj_mol"],
                item["geometry"],
                "",
                item["error"],
            ])

        # Výsledky reakcií.
        for item in reaction_results:

            if item is None:
                continue

            writer.writerow([
                "Reakcia",
                item["forcefield"],
                "CH4 + 2 O2 -> CO2 + 2 H2O",
                "",
                "",
                "",
                "",
                item["delta_h_ev"],
                "",
                "",
                item["delta_h_kj_mol"],
                "",
            ])

    print(
        f"\nVýsledky boli uložené do: {filename}"
    )


# ============================================================
# HLAVNÝ PROGRAM
# ============================================================

def main():

    print("=" * 70)
    print("SPAĽOVANIE METÁNU – OPEN BABEL + ASE")
    print("=" * 70)

    print(
        "\nReakcia: CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)"
    )

    print(f"Teplota: {TEMPERATURE:.2f} K")
    print(f"Tlak: {PRESSURE:.0f} Pa")
    print(f"Fmax: {FMAX} eV/Å")

    available_forcefields = check_forcefields()

    all_results = []
    all_reaction_results = []

    # --------------------------------------------------------
    # VÝPOČET PRE JEDNOTLIVÉ SILOVÉ POLIA
    # --------------------------------------------------------

    for forcefield_name in available_forcefields:

        print("\n\n")
        print("#" * 70)
        print(f"SILOVÉ POLE: {forcefield_name}")
        print("#" * 70)

        forcefield_results = []

        for molecule_name in MOLECULE_NAMES:

            result = analyze_molecule(
                molecule_name,
                forcefield_name,
            )

            forcefield_results.append(result)
            all_results.append(result)

        # Výpočet reakčnej entalpie.
        reaction = calculate_reaction(
            forcefield_results,
            forcefield_name,
        )

        all_reaction_results.append(reaction)

        # ----------------------------------------------------
        # SÚHRN SILOVÉHO POĽA
        # ----------------------------------------------------

        print("\n" + "=" * 70)
        print(f"ZHRNUTIE: {forcefield_name}")
        print("=" * 70)

        for item in forcefield_results:

            if (
                item["optimization_success"]
                and item["geometry_valid"]
                and item["vibration_stable"]
                and item["enthalpy_ev"] is not None
            ):

                status = (
                    "OPTIMALIZÁCIA, GEOMETRIA A VIBRÁCIE OK"
                )

            elif item["optimization_success"]:

                status = (
                    "OPTIMALIZÁCIA OK, KONTROLY NEVYHOVELI"
                )

            else:

                status = "OPTIMALIZÁCIA ZLYHALA"

            print(
                f"{item['molecule']:4s}: {status}"
            )

        if reaction is None:

            print(
                "\nREAKČNÁ ENTALPIA: NEVYPOČÍTANÁ "
                "(niektorá molekula neprešla kontrolami)"
            )

        else:

            print(
                "\nREAKČNÁ ENTALPIA: "
                f"{reaction['delta_h_kj_mol']:.3f} kJ/mol"
            )

    # --------------------------------------------------------
    # SÚHRN REAKČNÝCH ENTALPIÍ
    # --------------------------------------------------------

    print("\n\n")
    print("=" * 70)
    print("SÚHRN REAKČNÝCH ENTALPIÍ")
    print("=" * 70)

    for item in all_reaction_results:

        if item is None:
            continue

        print(
            f"{item['forcefield']:10s}: "
            f"{item['delta_h_kj_mol']: .3f} kJ/mol"
        )

    print("\nReferenčná experimentálna hodnota:")

    print(
        "ΔH° ≈ -802.3 kJ/mol pre reakciu "
        "CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)"
    )

    print(
        "\nPoznámka: Referenčná hodnota je štandardná "
        "reakčná entalpia pri 298.15 K pre vodu v plynnom "
        "skupenstve. Výsledky klasických silových polí "
        "nie sú priamo porovnateľné s experimentálnou "
        "hodnotou, pretože tieto modely neopisujú "
        "chemickú reakciu a zmenu väzbovej topológie."
    )

    print(
        "\nĎalšie obmedzenie: O2 má v základnom stave "
        "tripletovú elektronovú konfiguráciu. Bežné "
        "klasické silové polia explicitne neopisujú "
        "elektrónový spin."
    )

    # --------------------------------------------------------
    # ULOŽENIE CSV
    # --------------------------------------------------------

    save_csv(
        all_results,
        all_reaction_results,
        OUTPUT_CSV,
    )

    print("\nVýpočet dokončený.")


# ============================================================
# SPUSTENIE
# ============================================================

if __name__ == "__main__":
    main()
