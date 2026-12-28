import time

# Meranie času začíname pred importom knižnice ASE
start_time = time.perf_counter()

from pathlib import Path
from ase import Atoms
from ase.build import molecule
from ase.collections import g2
from ase.optimize import BFGS
from ase.units import kJ, mol
from ase.calculators.mopac import MOPAC
from ase.io import read, write

# Semiempirická metóda (hamiltonián) programu MOPAC
method = "PM7"

# Výstupný adresár pre trajektórie optimalizácie a konečné geometrie
out_dir = Path("geometries")
out_dir.mkdir(exist_ok=True)

print("=== Inicializácia kalkulátora MOPAC ===")
print(f"Metóda             : {method} (semiempirický hamiltonián NDDO)")
print("Reakcia            : C4H6(g, 1,3-butadién) + C2H4(g) -> C6H10(g, cyklohexén)")
print("Použitá energia    : zlučovacie teplo dHf(298.15 K), v MOPAC: FINAL HEAT OF FORMATION")


def make_mopac_calc(label):
    # 1SCF GRADIENTS: MOPAC spočíta energiu a sily, geometriu optimalizuje ASE
    return MOPAC(
        label=label,
        method=method,
        task="1SCF GRADIENTS PRECISE",
        command="mopac PREFIX.mop > /dev/null 2>&1",
    )


def build_species(name):
    # Vytvorí štartovaciu geometriu zadanej molekuly
    if name == "C4H6":
        return molecule("butadiene")
    elif name == "C2H4":
        return molecule("C2H4")
    elif name == "C6H10":
        if "cyclohexene" in g2.names:
            return molecule("cyclohexene")
        # Štartovacie súradnice cyklohexénu (C6H10) v konformácii polostoličky (v angströmoch)
        symbols = ["C"] * 6 + ["H"] * 10
        positions = [
            [ 0.000,  0.668,  1.258],
            [ 0.000, -0.668,  1.258],
            [-0.145, -1.495, -0.002],
            [ 0.258, -0.748, -1.275],
            [-0.258,  0.748, -1.275],
            [ 0.145,  1.495, -0.002],
            [ 0.032,  1.225,  2.193],
            [ 0.032, -1.225,  2.193],
            [ 0.453, -2.411,  0.088],
            [-1.193, -1.825, -0.082],
            [ 1.351, -0.822, -1.352],
            [-0.145, -1.262, -2.155],
            [-1.351,  0.822, -1.352],
            [ 0.145,  1.262, -2.155],
            [ 1.193,  1.825, -0.082],
            [-0.453,  2.411,  0.088],
        ]
        return Atoms(symbols=symbols, positions=positions)
    raise ValueError(f"Neznáma molekula: {name}")


def relax_and_get_dhf(label, display_name, fmax=0.001):
    atoms = build_species(label)
    atoms.pbc = False

    # Optimalizácia geometrie. Hodnota "FINAL HEAT OF FORMATION" (298.15 K)
    # je priamo zlučovacia entalpia, preto netreba vibračnú analýzu.
    calc = make_mopac_calc(f"mopac_opt_{label}")
    atoms.calc = calc
    traj_file = out_dir / f"{label}_opt.traj"
    opt = BFGS(atoms, logfile=None, trajectory=str(traj_file))
    opt.run(fmax=fmax)
    dhf_ev = calc.get_final_heat_of_formation()

    # Trajektória optimalizácie (všetky kroky BFGS vrátane štartu) vo formáte extxyz
    frames = read(str(traj_file), index=":")
    write(out_dir / f"{label}_opt_traj.xyz", frames, format="extxyz")

    # Konečná geometria vo formáte xyz (v riadku komentára je zlučovacie teplo PM7)
    write(
        out_dir / f"{label}_final.xyz",
        atoms,
        format="xyz",
        comment=f"{display_name} PM7 dHf(298.15 K) = {dhf_ev / (kJ / mol):.2f} kJ/mol",
    )

    print(
        f"[{label:<5} ({display_name:<14})] kroky={opt.nsteps:<3} | "
        f"dHf_298K={dhf_ev / (kJ / mol):+8.2f} kJ/mol"
    )
    return atoms, dhf_ev


print("\n=== Presná optimalizácia geometrie a zlučovacie teplo z MOPAC ===")
species_list = [
    ("C4H6",  "1,3-butadién"),
    ("C2H4",  "etén"),
    ("C6H10", "cyklohexén"),
]

results = {}
for label, disp in species_list:
    atoms, dhf_ev = relax_and_get_dhf(label, disp, fmax=0.001)
    results[label] = {"atoms": atoms, "dhf_ev": dhf_ev}

# Kontrola dĺžok kľúčových dvojitých väzieb
d_cc_diene = results["C4H6"]["atoms"].get_distance(0, 1)
d_cc_ene   = results["C2H4"]["atoms"].get_distance(0, 1)
d_cc_cyhex = results["C6H10"]["atoms"].get_distance(0, 1)

print("\n=== Dĺžky dvojitých väzieb C=C po optimalizácii ===")
print(f"C=C v 1,3-butadiéne  : {d_cc_diene:.4f} A  (experiment: 1.341 A)")
print(f"C=C v eténe          : {d_cc_ene:.4f} A  (experiment: 1.339 A)")
print(f"C=C v cyklohexéne    : {d_cc_cyhex:.4f} A  (experiment: 1.335 A)")

# Reakčná entalpia pri 298.15 K: produkt mínus reaktanty
dh_c4h6  = results["C4H6"]["dhf_ev"] / (kJ / mol)
dh_c2h4  = results["C2H4"]["dhf_ev"] / (kJ / mol)
dh_c6h10 = results["C6H10"]["dhf_ev"] / (kJ / mol)

dr_H_298 = dh_c6h10 - (dh_c4h6 + dh_c2h4)

print("\n=== Súhrn entalpie Dielsovej-Alderovej reakcie (PM7): C4H6 + C2H4 -> C6H10 ===")
print(f"dHf(1,3-butadién)  : {dh_c4h6:+8.2f} kJ/mol  (experiment: +110.00 kJ/mol)")
print(f"dHf(etén)          : {dh_c2h4:+8.2f} kJ/mol  (experiment:  +52.40 kJ/mol)")
print(f"dHf(cyklohexén)    : {dh_c6h10:+8.2f} kJ/mol  (experiment:   -4.30 kJ/mol)")
print(f"Reakčná drH_298K   : {dr_H_298:+8.2f} kJ/mol  ({dr_H_298 * (kJ / mol):+.4f} eV)  [experiment: -166.70 kJ/mol]")

# Odstránenie dočasných súborov MOPAC.
# POZOR: zmaže VŠETKY súbory .mop, .out, .arc a .aux v aktuálnom adresári!
for ext in ("*.mop", "*.out", "*.arc", "*.aux"):
    for f in Path(".").glob(ext):
        f.unlink()

# Celkový čas behu skriptu
elapsed = time.perf_counter() - start_time
minutes, seconds = divmod(elapsed, 60)
print(f"\nCelkový čas výpočtu: {elapsed:.1f} s ({int(minutes)} min {seconds:.1f} s)")
