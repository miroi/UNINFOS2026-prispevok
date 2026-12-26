#!/usr/bin/env python3
"""
polarizabilita_h2_dft.py
========================

Výpočet statickej polarizovateľnosti molekuly H2 pomocou NWChem DFT (B3LYP/aug-cc-pVTZ).

Používa ručne napísaný vstupný súbor NWChem s blokom property.
Poznámka: kľúčové slovo "respaxis" patrí iba do TCE modulu, nie do modulu property.
Pre DFT polarizovateľnosť stačí "response 1 0.0" – vypočítajú sa všetky zložky tenzora.

Parser hľadá blok "DFT Linear Response polarizability" a z neho
tenzor (3x3) a izotropnú hodnotu (Isotropic = ...).
"""

import os
import re
import subprocess
import time
from pathlib import Path

import numpy as np

# ============================================================
# 0. Nastavenia
# ============================================================
n_cores = os.cpu_count() or 6
os.environ["OMP_NUM_THREADS"] = "1"

ALPHA_EXP_AU = 5.31   # experimentálna hodnota (NIST/CCCBDB)
AU_TO_A3 = 0.148184

# ============================================================
# 1. Vytvorenie pracovného adresára
# ============================================================
work_dir = Path("nwchem_pol_h2")
work_dir.mkdir(exist_ok=True)

# ============================================================
# 2. Ručné napísanie vstupného súboru NWChem
# ============================================================
nw_input = work_dir / "h2_pol.nw"

input_content = """start h2_pol
title "H2 polarizability B3LYP/aug-cc-pVTZ"

geometry units angstroms
  H 0.0 0.0 0.3714
  H 0.0 0.0 -0.3714
end

basis spherical
  * library aug-cc-pvtz
end

dft
  xc b3lyp
  convergence energy 1e-10
  convergence density 1e-10
  convergence gradient 1e-10
end

task dft energy

property
  response 1 0.0
end

task dft property
"""

with open(nw_input, "w") as f:
    f.write(input_content)

print(f"Vstupný súbor NWChem: {nw_input}")
print("Obsahuje: task dft energy + property / response 1 0.0 (bez respaxis)\n")

# ============================================================
# 3. Spustenie NWChem
# ============================================================
nwo_file = work_dir / "h2_pol.nwo"

print(f"Spúšťam NWChem (mpirun -np {n_cores} nwchem)...")
t0 = time.perf_counter()

with open(nwo_file, "w") as f_out:
    result = subprocess.run(
        ["mpirun", "-np", str(n_cores), "nwchem", nw_input.name],
        cwd=str(work_dir),
        stdout=f_out,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )

elapsed = time.perf_counter() - t0

if result.returncode != 0:
    print(f"NWChem varovanie: returncode={result.returncode}")
    if result.stderr:
        print(f"stderr: {result.stderr[:500]}")

print(f"NWChem hotový ({elapsed:.2f} s)\n")

# ============================================================
# 4. Parsovanie polarizovateľnosti
# ============================================================
def parse_polarizability(path):
    """
    Parsuje polarizovateľnosť z NWChem .nwo výstupu.

    Hľadá blok "DFT Linear Response polarizability" a z neho:
    - tenzor (3x3)
    - izotropnú hodnotu (Isotropic = ...)
    """
    with open(path, "r") as f:
        text = f.read()

    # Hľadáme blok "DFT Linear Response polarizability"
    m = re.search(
        r"DFT Linear Response polarizability.*?\n.*?\n.*?\n"
        r"\s*X\s+Y\s+Z\s*\n"
        r"\s*-+\s*\n"
        r"\s*X\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\n"
        r"\s*Y\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\n"
        r"\s*Z\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s*\n"
        r"\s*-+\s*\n"
        r".*?Isotropic\s*=\s*([-\d.]+)",
        text,
        re.DOTALL,
    )
    if m:
        vals = [float(x) for x in m.groups()[:9]]
        tensor = np.array(vals).reshape(3, 3)
        alpha_iso = float(m.group(10))
        return tensor, alpha_iso

    # Fallback: hľadáme "Isotropic = <cislo>"
    m = re.search(r"Isotropic\s*=\s*([-\d.]+)", text)
    if m:
        return None, float(m.group(1))

    return None, None


tensor, alpha_iso_au = parse_polarizability(nwo_file)

# ============================================================
# 5. Výpočet a porovnanie
# ============================================================
if alpha_iso_au is not None:
    alpha_iso_a3 = alpha_iso_au * AU_TO_A3

    print("=" * 70)
    print("TENZOR POLARIZOVATEĽNOSTI (a.u.)")
    print("=" * 70)
    if tensor is not None:
        print(tensor)
        print()
        print(f"α_xx = {tensor[0,0]:.4f} a.u.")
        print(f"α_yy = {tensor[1,1]:.4f} a.u.")
        print(f"α_zz = {tensor[2,2]:.4f} a.u.  (pozdĺž osi väzby)")
        print()
    else:
        print("(tenzor sa nepodarilo parsovať, ale izotropná hodnota je dostupná)")
        print()

    print("=" * 70)
    print("POROVNANIE S EXPERIMENTOM")
    print("=" * 70)
    print(f"{'Veličina':<30} | {'Hodnota':<15} | {'Jednotka':<10}")
    print("-" * 70)
    print(f"{'α_iso (vypočítané)':<30} | {alpha_iso_au:<15.4f} | a.u.")
    print(f"{'α_iso (vypočítané)':<30} | {alpha_iso_a3:<15.4f} | Å³")
    print(f"{'α_iso (experiment, NIST)':<30} | {ALPHA_EXP_AU:<15.4f} | a.u.")
    print("-" * 70)
    diff_au = alpha_iso_au - ALPHA_EXP_AU
    pct = (diff_au / ALPHA_EXP_AU) * 100
    print(f"{'Rozdiel (vyp - exp)':<30} | {diff_au:<+15.4f} | a.u.")
    print(f"{'Odchýlka':<30} | {pct:<+15.2f} | %")
    print("=" * 70)
else:
    print("CHYBA: Nepodarilo sa parsovať polarizovateľnosť z výstupu.")
    print(f"Skontrolujte súbor: {nwo_file}")
