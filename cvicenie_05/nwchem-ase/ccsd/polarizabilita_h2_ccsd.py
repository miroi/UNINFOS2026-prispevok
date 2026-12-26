#!/usr/bin/env python3
"""
polarizabilita_h2_ccsd.py
=========================

Výpočet statickej polarizovateľnosti molekuly H2 pomocou NWChem TCE CCSD.

TCE (Tensor Contraction Engine) poskytuje lineárnu odozvu pre CCSD a CCSDT.
Pre CCSD stačí nastaviť:
  set tce:lineresp T
  set tce:afreq 0.0
  set tce:respaxis T T T

Poznámka: TCE vyžaduje blok "tce" s metódou (ccsd) a "task tce energy".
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
work_dir = Path("nwchem_ccsd_h2")
work_dir.mkdir(exist_ok=True)

# ============================================================
# 2. Ručné napísanie vstupného súboru NWChem (TCE CCSD)
# ============================================================
nw_input = work_dir / "h2_ccsd.nw"

# TCE vstup: blok "tce" s ccsd, io ga, 2eorb (úspora pamäte)
# set tce:lineresp T -> lineárna odozva (polarizovateľnosť)
# set tce:afreq 0.0 -> statická polarizovateľnosť
# set tce:respaxis T T T -> všetky osi
input_content = """start h2_ccsd
title "H2 polarizability TCE CCSD/aug-cc-pVTZ"

geometry units angstroms
  H 0.0 0.0 0.3714
  H 0.0 0.0 -0.3714
end

basis spherical
  * library aug-cc-pvtz
end

tce
  freeze atomic
  ccsd
  io ga
  2eorb
  tilesize 16
end

set tce:lineresp T
set tce:afreq 0.0
set tce:respaxis T T T

task tce energy
"""

with open(nw_input, "w") as f:
    f.write(input_content)

print(f"Vstupný súbor NWChem: {nw_input}")
print("Obsahuje: tce ccsd + set tce:lineresp T + task tce energy\n")

# ============================================================
# 3. Spustenie NWChem
# ============================================================
nwo_file = work_dir / "h2_ccsd.nwo"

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
# 4. Parsovanie polarizovateľnosti z TCE výstupu
# ============================================================
def parse_tce_polarizability(path):
    """
    Parsuje polarizovateľnosť z NWChem TCE .nwo výstupu.

    TCE vypisuje blok "Linear Response polarizability / au" s tenzorom
    a riadkom "Isotropic = ...".
    """
    with open(path, "r") as f:
        text = f.read()

    # Hľadáme blok "Linear Response polarizability / au"
    # Formát:
    #   Linear Response polarizability / au
    #   Frequency  =       0.0000000 / au
    #   Wavelength = -999999.0000000 / nm
    #                 X              Y              Z
    #    -----------------------------------------------
    #    X       4.8786413      0.0000000     -0.0000000
    #    Y       0.0000000      4.8786413      0.0000000
    #    Z      -0.0000000     -0.0000000      6.7931178
    #    -----------------------------------------------
    #    Eigenvalues =       4.8786413      4.8786413      6.7931178
    #    Isotropic   =       5.5168001
    #    Anisotropic =       1.9144765
    m = re.search(
        r"Linear Response polarizability / au.*?\n"
        r".*?Frequency.*?\n"
        r".*?Wavelength.*?\n"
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


tensor, alpha_iso_au = parse_tce_polarizability(nwo_file)

# ============================================================
# 5. Výpočet a porovnanie
# ============================================================
if alpha_iso_au is not None:
    alpha_iso_a3 = alpha_iso_au * AU_TO_A3

    print("=" * 70)
    print("TENZOR POLARIZOVATEĽNOSTI (TCE CCSD, a.u.)")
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
    print(f"{'α_iso (TCE CCSD)':<30} | {alpha_iso_au:<15.4f} | a.u.")
    print(f"{'α_iso (TCE CCSD)':<30} | {alpha_iso_a3:<15.4f} | Å³")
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
