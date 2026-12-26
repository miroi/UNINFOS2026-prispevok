import re
import time
import warnings
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import torch
from ase import Atoms
from ase.build import molecule, minimize_rotation_and_translation
from ase.optimize import BFGS
from mace.calculators import mace_mp, MACECalculator

warnings.filterwarnings("ignore")
torch.set_num_threads(6)

t_start = time.perf_counter()

# 0. Verzie
try:
    mace_version = version("mace-torch")
except PackageNotFoundError:
    mace_version = "neznáma (distribúcia 'mace-torch' nenájdená)"

print("=== Verzie softvéru ===")
print(f"ASE:   {__import__('ase').__version__}")
print(f"MACE:  {mace_version}")
print(f"torch: {torch.__version__}")
print()

# 0b. Poloha MACE modelu na disku
hub_dir = Path(torch.hub.get_dir())
mace_cache = Path.home() / ".cache" / "mace"
print("=== Poloha MACE modelu na disku ===")
print(f"torch.hub adresár:  {hub_dir}")
print(f"MACE cache adresár: {mace_cache}")
model_files = []
if hub_dir.exists():
    model_files += sorted(hub_dir.rglob("*.pt")) + sorted(hub_dir.rglob("*.model"))
if mace_cache.exists():
    model_files += [f for f in sorted(mace_cache.rglob("*")) if f.is_file()]
if model_files:
    print("Nájdené modelové súbory:")
    for f in model_files:
        print(f"  - {f}  ({f.stat().st_size / 1e6:.1f} MB)")
else:
    print("  (neboli nájdené žiadne modelové súbory)")
print()

# 0c. Výpočtové zariadenie
print("=== Výpočtové zariadenie ===")
cuda_available = torch.cuda.is_available()
print(f"CUDA dostupná:     {'áno' if cuda_available else 'nie'}")
if cuda_available:
    n_gpu = torch.cuda.device_count()
    print(f"Počet GPU:         {n_gpu}")
    for i in range(n_gpu):
        print(f"  GPU {i}:           {torch.cuda.get_device_name(i)}")
    print("Aktuálne zariadenie: cuda:0")
else:
    print("Aktuálne zariadenie: cpu")
    print("  (MACE kalkulátor bude bežať na CPU)")
print()

# 1. Kalkulátor
t_calc = time.perf_counter()
calc = mace_mp(model="small", device="cpu", default_dtype="float64")
t_calc_elapsed = time.perf_counter() - t_calc

# 1b. Rozšírené informácie o kalkulátore
print("=== Rozšírené informácie o MACE kalkulátore ===")
print(f"Typ kalkulátora:   {type(calc).__name__}")
print(f"Zariadenie:        {getattr(calc, 'device', '(nezistené)')}")

# Presnosť
dtype_val = None
for attr in ("dtype", "default_dtype", "torch_dtype"):
    if hasattr(calc, attr):
        v = getattr(calc, attr)
        if v is not None:
            dtype_val = str(v)
            break
if dtype_val is None and hasattr(calc, "models") and calc.models:
    m0 = calc.models[0]
    for attr in ("dtype", "default_dtype"):
        if hasattr(m0, attr):
            dtype_val = str(getattr(m0, attr))
            break
print(f"Presnosť (dtype):  {dtype_val or '(nezistené)'}")

print(f"CuEquivariance:    {'zapnuté' if getattr(calc, 'enable_cueq', False) else 'vypnuté'}")
print(f"D3 disperzia:      {'zapnutá' if getattr(calc, 'dispersion', False) else 'vypnutá'}")
print(f"Torch nite:        {torch.get_num_threads()}")
print(f"Čas inicializácie: {t_calc_elapsed:.3f} s")

# Cesta k modelu – skúsime atribúty kalkulátora, potom cache
model_path = None
for attr in ("model_path", "model_file", "path"):
    if hasattr(calc, attr):
        v = getattr(calc, attr)
        if v:
            model_path = v
            break
if model_path is None:
    for attr in ("model_paths",):
        if hasattr(calc, attr):
            v = getattr(calc, attr)
            if isinstance(v, (list, tuple)) and v:
                model_path = v[0]
                break
            elif isinstance(v, (str, Path)):
                model_path = v
                break

# Ak stále nemáme cestu, skúsime nájsť model v cache podľa veľkosti/typu
if model_path is None and mace_cache.exists():
    # Pre mace_mp(model="small") je typický súbor 20231210mace128L0_energy_epoch249model
    candidates = [f for f in mace_cache.rglob("*") if f.is_file()]
    if candidates:
        # Zoberieme najväčší alebo prvý
        candidates_sorted = sorted(candidates, key=lambda f: f.stat().st_size, reverse=True)
        model_path = candidates_sorted[0]
        print(f"Cesta k modelu:    {model_path}  (z cache, odhad)")
    else:
        print("Cesta k modelu:    (nezistená)")
else:
    if model_path:
        print(f"Cesta k modelu:    {model_path}")
        p = Path(str(model_path))
        if p.exists():
            print(f"Veľkosť modelu:    {p.stat().st_size / 1e6:.1f} MB")
    else:
        print("Cesta k modelu:    (nezistená)")

# Architektúra modelu
model = getattr(calc, "model", None)
if model is None and hasattr(calc, "models") and calc.models:
    model = calc.models[0]
if model is not None:
    # Prepnutie do eval módu (pre inferenciu)
    was_training = model.training
    if model.training:
        model.eval()
    print("\n--- Architektúra modelu ---")
    try:
        n_params = sum(p.numel() for p in model.parameters())
        print(f"Počet parametrov:  {n_params:,}")
    except Exception:
        pass
    for attr in (
        "r_max",
        "max_ell",
        "correlation",
        "num_interactions",
        "hidden_irreps",
        "radial_MLP",
        "num_channels",
        "atomic_numbers",
        "atomic_energies",
    ):
        if hasattr(model, attr):
            val = getattr(model, attr)
            if attr == "atomic_numbers" and val is not None:
                val = f"{len(val)} prvkov"
            elif attr == "atomic_energies" and val is not None:
                try:
                    val = f"tensor shape {tuple(val.shape)}"
                except Exception:
                    pass
            print(f"{attr:<18} {val}")
    print(f"Eval mód:          {not model.training}  (bolo training={was_training}, prepnuté do eval)")
print()

# 2. Experimentálna geometria H2O
r_exp = 0.9578
theta_exp = np.deg2rad(104.48)
exp_atoms = Atoms(
    "OH2",
    positions=[
        [0.0, 0.0, 0.0],
        [0.0,  r_exp * np.sin(theta_exp / 2), -r_exp * np.cos(theta_exp / 2)],
        [0.0, -r_exp * np.sin(theta_exp / 2), -r_exp * np.cos(theta_exp / 2)],
    ],
)

# 3. Optimalizácia
t_opt = time.perf_counter()
atoms = molecule("H2O")
atoms.rattle(stdev=0.05, seed=42)
atoms.calc = calc
opt = BFGS(atoms, logfile=None)
opt.run(fmax=0.01)
t_opt_elapsed = time.perf_counter() - t_opt

# 4. Zarovnanie a RMSD
t_align = time.perf_counter()
minimize_rotation_and_translation(exp_atoms, atoms)
rmsd = np.sqrt(np.mean(np.sum((atoms.positions - exp_atoms.positions) ** 2, axis=1)))
t_align_elapsed = time.perf_counter() - t_align

# 5. Interné súradnice
r_mace = atoms.get_distance(0, 1)
angle_mace = atoms.get_angle(1, 0, 2)

print(f"Finálna energia: {atoms.get_potential_energy():.6f} eV\n")
print("=== Interné súradnice (MACE vs. experiment) ===")
print(f"Väzba O-H:   {r_mace:.4f} Å  (exp: {r_exp:.4f} Å | rozdiel: {r_mace - r_exp:+.4f} Å)")
print(f"Uhol H-O-H:  {angle_mace:.2f}°   (exp: 104.48°  | rozdiel: {angle_mace - 104.48:+.2f}°)\n")

print("=== Zarovnané kartézske súradnice (Å) ===")
print(f"RMSD všetkých atómov: {rmsd:.5f} Å\n")
for i, sym in enumerate(atoms.get_chemical_symbols()):
    p_m = atoms.positions[i]
    p_e = exp_atoms.positions[i]
    print(
        f"{sym}{i}: MACE=({p_m[0]:+.4f}, {p_m[1]:+.4f}, {p_m[2]:+.4f}) | "
        f"exp=({p_e[0]:+.4f}, {p_e[1]:+.4f}, {p_e[2]:+.4f})"
    )

# 6. Deskriptory
print("\n=== Deskriptory ===")
t_desc = time.perf_counter()
try:
    desc = calc.get_descriptors(atoms, invariants_only=True)
    print(f"Tvar deskriptorov (invariants_only=True): {desc.shape}")
    desc_full = calc.get_descriptors(atoms, invariants_only=False)
    print(f"Tvar deskriptorov (invariants_only=False): {desc_full.shape}")
except Exception as e:
    print(f"  (nepodarilo sa získať deskriptory: {e})")
t_desc_elapsed = time.perf_counter() - t_desc
print(f"Čas deskriptorov: {t_desc_elapsed:.3f} s")

# 7. Hessian
print("\n=== Hessian ===")
t_hess = time.perf_counter()
try:
    hess = calc.get_hessian(atoms)
    print(f"Tvar Hessianu (surový): {hess.shape}")
    if hess.ndim == 3 and hess.shape[1] == 3 and hess.shape[2] == 3:
        n3 = hess.shape[0]
        hess_2d = hess.reshape(n3, n3) if n3 == 3 * len(atoms) else hess.reshape(n3, -1)
        print(f"Tvar Hessianu (2D): {hess_2d.shape}")
        if hess_2d.shape[0] == hess_2d.shape[1]:
            sym = np.allclose(hess_2d, hess_2d.T, atol=1e-8)
            print(f"Symetria (2D): {'symetrický' if sym else 'NIE je symetrický'}")
        else:
            print("Symetria: (tvar nie je štvorcový, preskočené)")
    elif hess.ndim == 2:
        print(f"Tvar Hessianu (2D): {hess.shape}")
        sym = np.allclose(hess, hess.T, atol=1e-8)
        print(f"Symetria: {'symetrický' if sym else 'NIE je symetrický'}")
    else:
        print("Neznámy tvar Hessianu")
except Exception as e:
    print(f"  (nepodarilo sa získať Hessian: {e})")
t_hess_elapsed = time.perf_counter() - t_hess
print(f"Čas Hessianu: {t_hess_elapsed:.3f} s")

# 8. Konzistencia kalkulátorov
print("\n=== Konzistencia kalkulátorov ===")
t_cons = time.perf_counter()
try:
    if model_path and Path(str(model_path)).exists():
        calc2 = MACECalculator(
            model_paths=str(model_path),
            device="cpu",
            default_dtype="float64",
        )
        e1 = calc.get_potential_energy(atoms)
        e2 = calc2.get_potential_energy(atoms)
        print(f"mace_mp energia:        {e1:.6f} eV")
        print(f"MACECalculator energia: {e2:.6f} eV")
        print(f"Rozdiel:                {e1 - e2:+.6e} eV")
    else:
        print("  (cesta k modelu nie je dostupná, preskočené)")
except Exception as e:
    print(f"  (konzistencia zlyhala: {e})")
t_cons_elapsed = time.perf_counter() - t_cons
print(f"Čas konzistencie: {t_cons_elapsed:.3f} s")

# 9. Metadáta modelu
print("\n=== Metadáta modelu ===")
if model_path:
    name = Path(str(model_path)).name
    print(f"Názov súboru modelu: {name}")
    m = re.match(r"(\d{8})mace(\d+)L(\d+)_energy_epoch(\d+)model", name)
    if m:
        print(f"Dátum tréningu:      {m.group(1)}")
        print(f"Architektúra:        mace{m.group(2)}L{m.group(3)}")
        print(f"Epocha:              {m.group(4)}")
    else:
        print("  (názov nezodpovedá očakávanému formátu)")
else:
    print("  (cesta k modelu nie je dostupná)")

# 10. Celkový čas
t_total = time.perf_counter() - t_start
print("\n=== Celkový strávený čas ===")
print(f"Celkový čas skriptu: {t_total:.3f} s")
print(f"  - inicializácia MACE: {t_calc_elapsed:.3f} s")
print(f"  - optimalizácia:      {t_opt_elapsed:.3f} s")
print(f"  - zarovnanie/RMSD:    {t_align_elapsed:.3f} s")
print(f"  - deskriptory:        {t_desc_elapsed:.3f} s")
print(f"  - Hessian:            {t_hess_elapsed:.3f} s")
print(f"  - konzistencia:       {t_cons_elapsed:.3f} s")
