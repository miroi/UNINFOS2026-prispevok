"""Statická dipólová polarizovateľnosť H2 modelom MACE-MDP (cez ASE).

Spustenie:  python polarizabilita_h2_mace.py
"""
import time

start_time = time.perf_counter()  # čas meriame vrátane importu torch a mace

import json
from pathlib import Path

import numpy as np
from ase import units
from ase.build import molecule
from mace.calculators import mace_mdp  # vyžaduje mace-torch s podporou MACE-MDP

# Prevod polarizovateľnosti z e*Å^2/V na polarizovateľnostný objem v Å^3:
# alfa' = alfa / (4*pi*eps0), výsledný faktor je približne 14,39964
TO_ANG3 = units._e / (4.0 * np.pi * units._eps0 * 1e-10)

# --- Experimentálne údaje ----------------------------------------------------
CCCBDB = "NIST CCCBDB, https://cccbdb.nist.gov/exp2x.asp?casno=1333740"

EXP_R = 0.7414             # rovnovážna dĺžka väzby H-H v Å (CCCBDB)
EXP_ALPHA_STATIC = 0.787   # statická <alfa> v Å^3 (Olney a kol., 1997)

# Optické (dynamické) hodnoty pri 632,8 nm: NIE SÚ to statické hodnoty
EXP_WAVELENGTH_NM = 632.8
AU_TO_ANG3 = 0.529177210903 ** 3
EXP_ALPHA_OPT = 5.527 * AU_TO_ANG3  # Bridge a Buckingham (1966)
# model Victora a Dalgarna (1969) prispôsobený meraniu
EXP_ANISO_OPT = 2.092 * AU_TO_ANG3


def compute_polarizability(device: str = "cpu", dtype: str = "float64") -> dict:
    """Vypočíta tenzor polarizovateľnosti H2 a prevedie ho na Å^3."""
    h2 = molecule("H2")  # geometria z ASE, neoptimalizuje sa
    calc = mace_mdp(device=device, default_dtype=dtype)

    raw = calc.get_property("polarizability", h2)
    tensor = np.asarray(raw, dtype=float).reshape(3, 3)
    tensor = 0.5 * (tensor + tensor.T)  # symetrizácia (numerický šum)

    tensor_ang3 = tensor * TO_ANG3
    eig = np.linalg.eigvalsh(tensor_ang3)  # vzostupne
    # H2 je lineárna molekula: dve rovnaké kolmé a jedna rovnobežná zložka
    perp = float(eig[:2].mean())
    par = float(eig[2])

    return {
        "model": "MACE-MDP",
        "device": device,
        "dtype": dtype,
        "bond_length_ang": float(h2.get_distance(0, 1)),
        "tensor_e_ang2_per_v": tensor.tolist(),
        "tensor_ang3": tensor_ang3.tolist(),
        "alpha_mean_ang3": float(eig.mean()),
        "alpha_parallel_ang3": par,
        "alpha_perp_ang3": perp,
        "anisotropy_ang3": par - perp,
    }


def compare(calc: float, ref: float) -> str:
    return (f"výpočet {calc:.4f} | experiment {ref:.4f} | "
            f"rozdiel {calc - ref:+.4f} ({100 * (calc - ref) / ref:+.1f} %)")


def matrix_text(matrix: list) -> str:
    return "\n".join(
        "  [" + "".join(f"{x:11.6f}" for x in row) + " ]" for row in matrix)


def format_report(res: dict) -> str:
    return "\n".join([
        "=== ASE + MACE: statická dipólová polarizovateľnosť H2 ===",
        f"Model:                   {res['model']} "
        f"({res['device']}, {res['dtype']})",
        "",
        "--- Geometria (z ASE, bez optimalizácie) ---",
        f"r(H-H) v Å:              {compare(res['bond_length_ang'], EXP_R)}",
        "",
        "--- Tenzor polarizovateľnosti (e*Å^2/V, priamy výstup modelu) ---",
        matrix_text(res["tensor_e_ang2_per_v"]),
        "",
        f"--- Tenzor polarizovateľnosti (Å^3, faktor {TO_ANG3:.5f}) ---",
        matrix_text(res["tensor_ang3"]),
        "",
        "--- Porovnanie so statickým experimentom (Å^3) ---",
        f"<alfa>:                  "
        f"{compare(res['alpha_mean_ang3'], EXP_ALPHA_STATIC)}",
        f"alfa rovnobežná:         {res['alpha_parallel_ang3']:.4f}",
        f"alfa kolmá:              {res['alpha_perp_ang3']:.4f}",
        f"anizotropia:             {res['anisotropy_ang3']:.4f}",
        "",
        f"--- Orientačne: optický experiment, {EXP_WAVELENGTH_NM} nm (Å^3) ---",
        "(statický výpočet a dynamické meranie nie sú priamo porovnateľné)",
        f"<alfa>:                  "
        f"{compare(res['alpha_mean_ang3'], EXP_ALPHA_OPT)}",
        f"anizotropia:             "
        f"{compare(res['anisotropy_ang3'], EXP_ANISO_OPT)}",
        "",
        "Upozornenie: MACE-MDP je určený pre organické systémy, H2 je pre neho",
        "netypická molekula.",
        "",
        "--- Zdroje ---",
        f"r(H-H), statická <alfa>: {CCCBDB}",
        "  (<alfa>: Olney a kol., Chem. Phys. 223 (1997) 59)",
        "Optické údaje: Bridge a Buckingham, Proc. R. Soc. A 295 (1966) 334;",
        "  Victor a Dalgarno, J. Chem. Phys. 50 (1969) 2535",
        "Model: https://github.com/Nilsgoe/MACE-MDP",
    ])


def main() -> None:
    res = compute_polarizability()
    res["elapsed_seconds"] = time.perf_counter() - start_time

    report = format_report(res)
    report += f"\n\nCelkový čas výpočtu:     {res['elapsed_seconds']:.3f} s"
    print(report)

    outdir = Path("mace_h2_polar")
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "h2_polarizability.summary.txt").write_text(
        report + "\n", encoding="utf-8")
    (outdir / "h2_polarizability.json").write_text(
        json.dumps(res, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
