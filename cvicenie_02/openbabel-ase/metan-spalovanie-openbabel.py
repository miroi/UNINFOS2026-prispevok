#
# Spaľovanie metánu: CH4 + 2 O2 -> CO2 + 2 H2O
# Open Babel všetky silové polia + ASE Vibrations + IdealGasThermo
# OPRAVA: jednotky gradientu (kcal/mol/A -> eV/A cez *4.184*kJ/mol)
#

import shutil
from pathlib import Path
import numpy as np
from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, invcm
from ase.calculators.calculator import Calculator, all_properties
from openbabel import openbabel as ob


# ============================================================
# 1. ASE Calculator obaľujúci Open Babel
# ============================================================
class OpenBabelFFCalculator(Calculator):
    """ASE Calculator používajúci Open Babel silové pole."""
    implemented_properties = ['energy', 'forces']

    def __init__(self, forcefield="MMFF94", **kwargs):
        super().__init__(**kwargs)
        self.forcefield = forcefield

    def calculate(self, atoms=None, properties=all_properties,
                  system_changes=all_properties):
        super().calculate(atoms, properties, system_changes)

        obmol = self._atoms_to_obmol(atoms)

        obff = ob.OBForceField.FindForceField(self.forcefield)
        if obff is None:
            raise ValueError(f"Silové pole {self.forcefield} nie je dostupné.")

        if not obff.Setup(obmol):
            raise RuntimeError(f"Setup zlyhal pre {self.forcefield}")

        # Energia: Open Babel vracia kcal/mol -> eV
        # 1 kcal/mol = 4.184 kJ/mol; kJ/mol -> eV cez ase.units.kJ/mol
        energy_kcal = obff.Energy()
        energy_ev = energy_kcal * 4.184 * kJ / mol
        self.results['energy'] = energy_ev

        # Sily: gradient v kcal/mol/A -> eV/A
        forces = np.zeros((obmol.NumAtoms(), 3))
        for i in range(obmol.NumAtoms()):
            atom = obmol.GetAtom(i + 1)
            grad = obff.GetGradient(atom)
            forces[i] = np.array([grad.GetX(), grad.GetY(), grad.GetZ()]) * 4.184 * kJ / mol
        self.results['forces'] = forces

    @staticmethod
    def _atoms_to_obmol(atoms):
        obmol = ob.OBMol()
        for atom in atoms:
            a = obmol.NewAtom()
            a.SetAtomicNum(int(atom.number))
            a.SetVector(atom.position[0], atom.position[1], atom.position[2])
        obmol.ConnectTheDots()
        obmol.PerceiveBondOrders()
        return obmol


# ============================================================
# 2. Analýza molekuly: relaxácia + vibrácie + termochémia
# ============================================================
def analyze_molecule(name, geometry, symmetrynumber, spin=0,
                     forcefield="MMFF94", fmax=0.0005):
    atoms = molecule(name)
    atoms.center(vacuum=12.0)
    atoms.calc = OpenBabelFFCalculator(forcefield=forcefield)

    # Relaxácia
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    e_opt = atoms.get_potential_energy()

    # Vibrácie
    vib_dir = Path(f"vib_{forcefield}_{name}")
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    vib_energies = vib.get_energies()
    zpe = vib.get_zero_point_energy()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    # Odstránenie translačných/rotačných módov
    n_tr = 5 if geometry == "linear" else 6
    internal_energies = vib_energies[n_tr:]
    internal_cm1 = [e.real / invcm for e in internal_energies]

    # Termochémia (ošetrenie imaginárnych frekvencií)
    try:
        thermo = IdealGasThermo(
            vib_energies=internal_energies,
            potentialenergy=e_opt,
            atoms=atoms,
            geometry=geometry,
            symmetrynumber=symmetrynumber,
            spin=spin,
            ignore_imag_modes=True,
        )
        h_298 = thermo.get_enthalpy(temperature=298.15, verbose=False)
    except Exception as e:
        print(f"  Termochémia zlyhala pre {name}: {e}")
        h_298 = np.nan

    return atoms, e_opt, zpe, h_298, internal_cm1, opt.nsteps


# ============================================================
# 3. Špecifikácia molekúl
# ============================================================
specs = {
    "CH4": ("nonlinear", 12, 0),
    "O2":  ("linear",     2, 1),
    "CO2": ("linear",     2, 0),
    "H2O": ("nonlinear",  2, 0),
}

# Všetky dostupné silové polia v Open Babel
forcefields = ["MMFF94", "MMFF94s", "GAFF", "UFF", "Ghemical"]

print("=== Open Babel všetky silové polia + ASE termochémia ===")
print("Reakcia: CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)")
print("OPRAVA: gradient * 4.184 (kcal/mol/A -> kJ/mol/A -> eV/A)")
print("POZNÁMKA: Open Babel nemá absolútne energetické referencie,")
print("          reakčná energia nie je porovnateľná s experimentom.\n")

# ============================================================
# 4. Cyklus cez všetky silové polia
# ============================================================
for ff in forcefields:
    print("=" * 70)
    print(f"SILOVÉ POLE: {ff}")
    print("=" * 70)

    results = {}
    for name, (geom, sym, spin) in specs.items():
        try:
            atoms, e_opt, zpe, h_298, freqs, steps = analyze_molecule(
                name, geom, sym, spin=spin, forcefield=ff, fmax=0.0005
            )
            results[name] = {
                "atoms": atoms, "e_opt": e_opt, "zpe": zpe,
                "h_298": h_298, "freqs": freqs,
            }
            state = "triplet" if spin == 1 else "singlet"
            print(f"[{name:<3} ({state})] kroky={steps:<2} | E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV")
            print("  Frekvencie (cm^-1):", ", ".join(f"{f:.1f}" for f in freqs))
        except Exception as e:
            print(f"[{name:<3}] ZLYHALO: {e}")

    # Dĺžky väzieb
    print("\n--- Dĺžky väzieb vs. experiment ---")
    if "CH4" in results:
        print(f"C-H v CH4          : {results['CH4']['atoms'].get_distance(0,1):.4f} A  (Expt: 1.087 A)")
    if "O2" in results:
        print(f"O=O v O2 (triplet) : {results['O2']['atoms'].get_distance(0,1):.4f} A  (Expt: 1.208 A)")
    if "CO2" in results:
        print(f"C=O v CO2          : {results['CO2']['atoms'].get_distance(0,1):.4f} A  (Expt: 1.160 A)")
    if "H2O" in results:
        print(f"O-H v H2O          : {results['H2O']['atoms'].get_distance(0,1):.4f} A  (Expt: 0.958 A)")

    # Reakčná energetika (len ak všetky molekuly uspeli)
    if all(k in results for k in ["CH4", "O2", "CO2", "H2O"]):
        dE_elec = (results["CO2"]["e_opt"] + 2.0 * results["H2O"]["e_opt"]) - (
            results["CH4"]["e_opt"] + 2.0 * results["O2"]["e_opt"]
        )
        dZPE = (results["CO2"]["zpe"] + 2.0 * results["H2O"]["zpe"]) - (
            results["CH4"]["zpe"] + 2.0 * results["O2"]["zpe"]
        )
        dE_0K = dE_elec + dZPE

        print("\n--- Reakčná energetika ---")
        print(f"Elektronická dE_rxn  : {dE_elec:8.4f} eV  ({dE_elec/(kJ/mol):8.2f} kJ/mol)")
        print(f"Zerový bod dZPE      : {dZPE:+8.4f} eV  ({dZPE/(kJ/mol):+8.2f} kJ/mol)")
        print(f"ZPE-korigovaná dE_0K : {dE_0K:8.4f} eV  ({dE_0K/(kJ/mol):8.2f} kJ/mol)")

        if not np.isnan(results["CH4"]["h_298"]):
            dH_298 = (results["CO2"]["h_298"] + 2.0 * results["H2O"]["h_298"]) - (
                results["CH4"]["h_298"] + 2.0 * results["O2"]["h_298"]
            )
            print(f"Entalpia dcH_298K    : {dH_298:8.4f} eV  ({dH_298/(kJ/mol):8.2f} kJ/mol)")

        print(f"Experimentálna ref.  : -802.30 kJ/mol")
        print("POZNÁMKA: Hodnota je fyzikálne nezmyselná (Open Babel nemá absolútne referencie).")
    print()
