import shutil
import time
import torch
from pathlib import Path
from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.thermochemistry import IdealGasThermo
from ase.units import kJ, mol, invcm
from mace.calculators import mace_mp

# 0. Meranie celkového času
t_start = time.perf_counter()

# 1. Výber zariadenia a inicializácia univerzálneho MACE modelu
device = "cuda" if torch.cuda.is_available() else "cpu"
model_variant = "medium"

print("=== Inicializácia MACE potenciálu ===")
print(f"Variant modelu     : MACE-MP-0 ({model_variant}) + D3 disperzia")
print(f"Výpočtové zariadenie: {device} (PyTorch {torch.__version__})")
print("Reakcia            : CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)")
print("Spinové ošetrenie  : Spin-polarizovaný PBE referencia (S=1 pre triplet O2 v IdealGasThermo)")

# Skúsime s disperziou, ak torch_dftd chýba, pokračujeme bez nej
try:
    calc = mace_mp(
        model=model_variant,
        dispersion=True,
        default_dtype="float64",
        device=device,
    )
    print("Disperzia          : D3 zapnutá")
except RuntimeError as e:
    print(f"Disperzia          : D3 nedostupná ({e})")
    print("                     pokračujem bez disperzie")
    calc = mace_mp(
        model=model_variant,
        dispersion=False,
        default_dtype="float64",
        device=device,
    )

# 2. Pomocná funkcia na tesnú relaxáciu pred výpočtom Hessovej matice
def relax_molecule(name, fmax=0.0005):
    atoms = molecule(name)
    atoms.center(vacuum=12.0)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    return atoms, atoms.get_potential_energy(), opt.nsteps

# 3. Pomocná funkcia na výpočet harmonických vibrácií, ZPE a entalpie pri 298,15 K
def analyze_vibrations(name, atoms, e_pot, geometry, symmetrynumber, spin=0):
    vib_dir = Path(f"vib_mace_{name}")
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    vib = Vibrations(atoms, name=str(vib_dir), delta=0.01)
    vib.run()
    vib_energies = vib.get_energies()
    zpe = vib.get_zero_point_energy()
    vib.clean()
    if vib_dir.exists():
        shutil.rmtree(vib_dir)

    # Odstránenie 5 (lineárne) alebo 6 (nelineárne) translačných/rotačných módov
    n_tr = 5 if geometry == "linear" else 6
    internal_energies = vib_energies[n_tr:]
    internal_cm1 = [e.real / invcm for e in internal_energies]

    thermo = IdealGasThermo(
        vib_energies=internal_energies,
        potentialenergy=e_pot,
        atoms=atoms,
        geometry=geometry,
        symmetrynumber=symmetrynumber,
        spin=spin,
    )
    h_298 = thermo.get_enthalpy(temperature=298.15, verbose=False)
    return internal_cm1, zpe, h_298

# 4. Špecifikácia molekúl: (geometria, symetrické číslo, celkový spin S)
specs = {
    "CH4": ("nonlinear", 12, 0),
    "O2":  ("linear",     2, 1),
    "CO2": ("linear",     2, 0),
    "H2O": ("nonlinear",  2, 0),
}

print("\n=== Tesná optimalizácia geometrie a harmonické vibrácie (delta = 0,01 A) ===")
results = {}
for name, (geom, sym, spin) in specs.items():
    t0 = time.perf_counter()
    atoms, e_opt, steps = relax_molecule(name, fmax=0.0005)
    freqs_cm1, zpe, h_298 = analyze_vibrations(name, atoms, e_opt, geom, sym, spin=spin)
    dt = time.perf_counter() - t0
    results[name] = {
        "atoms": atoms,
        "e_opt": e_opt,
        "zpe": zpe,
        "h_298": h_298,
        "freqs": freqs_cm1,
    }
    state_label = "triplet" if spin == 1 else "singlet"
    print(f"\n[{name:<3} ({state_label})] kroky={steps:<2} | E_opt={e_opt:11.6f} eV | ZPE={zpe:.4f} eV | čas={dt:.2f} s")
    print("  Interné frekvencie (cm^-1):", ", ".join(f"{f:.1f}" for f in freqs_cm1))

# 5. Kľúčové dĺžky väzieb po relaxácii
d_ch = results["CH4"]["atoms"].get_distance(0, 1)
d_oo = results["O2"]["atoms"].get_distance(0, 1)
d_co = results["CO2"]["atoms"].get_distance(0, 1)
d_oh = results["H2O"]["atoms"].get_distance(0, 1)

print("\n=== Dĺžky väzieb po relaxácii vs. experiment ===")
print(f"C-H v CH4          : {d_ch:.4f} A  (Expt: 1,087 A)")
print(f"O=O v O2 (triplet) : {d_oo:.4f} A  (Expt: 1,208 A)")
print(f"C=O v CO2          : {d_co:.4f} A  (Expt: 1,160 A)")
print(f"O-H v H2O          : {d_oh:.4f} A  (Expt: 0,958 A)")

# 6. Reakčná energetika: CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)
dE_elec = (results["CO2"]["e_opt"] + 2.0 * results["H2O"]["e_opt"]) - (
    results["CH4"]["e_opt"] + 2.0 * results["O2"]["e_opt"]
)
dZPE = (results["CO2"]["zpe"] + 2.0 * results["H2O"]["zpe"]) - (
    results["CH4"]["zpe"] + 2.0 * results["O2"]["zpe"]
)
dE_0K = dE_elec + dZPE
dH_298 = (results["CO2"]["h_298"] + 2.0 * results["H2O"]["h_298"]) - (
    results["CH4"]["h_298"] + 2.0 * results["O2"]["h_298"]
)

print("\n=== Súhrn spaľovania metánu v plynnej fáze (MACE-MP-0): CH4 + 2 O2 -> CO2 + 2 H2O ===")
print(f"Elektronická dE_rxn  : {dE_elec:8.4f} eV  ({dE_elec / (kJ / mol):8.2f} kJ/mol)")
print(f"Zerový bod dZPE      : {dZPE:+8.4f} eV  ({dZPE / (kJ / mol):+8.2f} kJ/mol)")
print(f"ZPE-korigovaná dE_0K : {dE_0K:8.4f} eV  ({dE_0K / (kJ / mol):8.2f} kJ/mol)")
print(f"Entalpia dcH_298K    : {dH_298:8.4f} eV  ({dH_298 / (kJ / mol):8.2f} kJ/mol)  [Expt ref: -802,30 kJ/mol]")

# 7. Celkový čas
t_total = time.perf_counter() - t_start
print(f"\n=== Celkový čas výpočtu: {t_total:.2f} s ===")
