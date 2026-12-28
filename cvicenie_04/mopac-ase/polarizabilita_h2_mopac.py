"""Statická dipólová polarizovateľnosť H2 v programe MOPAC (cez ASE).

Spustenie:  python polarizabilita_h2_mopac.py [PM7|PM6|PM3|AM1|MNDO]
"""
import time

start_time = time.perf_counter()  # čas meriame vrátane importu ASE

import json
import re
import sys
from pathlib import Path

import numpy as np
from ase.build import molecule
from ase.calculators.mopac import MOPAC

AU_TO_ANG3 = 0.529177210903 ** 3  # 1 a.u. polarizovateľnosti v Å^3

# --- Experimentálne údaje ----------------------------------------------------
CCCBDB = "NIST CCCBDB, https://cccbdb.nist.gov/exp2x.asp?casno=1333740"

EXP_R = 0.7414  # rovnovážna dĺžka väzby H-H v Å (CCCBDB)

# Statická stredná polarizovateľnosť v Å^3
EXP_ALPHA_STATIC = 0.787  # Olney a kol. (1997), prevzaté z CCCBDB

# Optické (dynamické) hodnoty pri 632,8 nm: NIE SÚ to statické hodnoty
EXP_WAVELENGTH_NM = 632.8
EXP_ALPHA_OPT = 5.527 * AU_TO_ANG3  # Bridge a Buckingham (1966)
# anizotropia z modelu Victora a Dalgarna (1969) prispôsobeného meraniu
# Bridgea a Buckinghama
EXP_ANISO_OPT = 2.092 * AU_TO_ANG3

# --- Empirická korekcia MOPAC (funkcia pol_vol v zdrojovom kóde) -------------
# alfa_kor = C1 * alfa_surová + C2 + súčet atómových príspevkov   [Å^3]
# hodnoty: (C1, C2, príspevok jedného atómu H)
CORRECTION = {
    "MNDO": (0.5651170, 0.2859620, 0.1836440),
    "AM1":  (0.546870, 0.321973, 0.1719890),
    "PM3":  (0.2465020, 0.0, 0.1785810),
    "PM6":  (0.791396, 0.373638, 0.262114),
    "PM7":  (0.445109, 0.351109, 0.229769),
}

NUM = r"[+-]?\d+\.\d+"


def run_mopac(method: str, workdir: Path) -> tuple:
    """Spustí jednobodový výpočet a vráti atómy a cestu k výstupu MOPAC."""
    workdir.mkdir(parents=True, exist_ok=True)
    label = workdir / f"h2_static_{method}"
    h2 = molecule("H2")  # geometria z ASE, neoptimalizuje sa
    # metódu pridáva ASE samo, preto ju neuvádzame v task
    h2.calc = MOPAC(label=str(label), method=method, task="1SCF STATIC")
    h2.get_potential_energy()
    return h2, Path(f"{label}.out")


def parse_output(out_path: Path) -> dict:
    """Načíta zlučovacie teplo a tenzor (z rozvoja zlučovacieho tepla)."""
    text = out_path.read_text(encoding="utf-8", errors="replace")

    hof = re.search(rf"FINAL HEAT OF FORMATION\s*=\s*({NUM})", text)
    section = re.search(
        r"Polarizability Tensor from Heat of Formation:(.*?)ROOT NO\.",
        text, re.DOTALL)
    if not hof or not section:
        raise RuntimeError(f"Vo výstupe {out_path} chýbajú očakávané údaje.")

    # dolná trojuholníková matica 3x3
    tensor = np.zeros((3, 3))
    found = set()
    for line in section.group(1).splitlines():
        parts = line.split()
        if parts and parts[0] in ("1", "2", "3"):
            row = int(parts[0]) - 1
            values = parts[1:]
            if len(values) == row + 1 and all("." in v for v in values):
                for col, value in enumerate(values):
                    tensor[row, col] = tensor[col, row] = float(value)
                found.add(row)
    if found != {0, 1, 2}:
        raise RuntimeError("Tenzor polarizovateľnosti sa nepodarilo spracovať.")

    return {"hof_kcal_mol": float(hof.group(1)), "tensor_au": tensor}


def analyse(tensor_au: np.ndarray, method: str, natoms: int) -> dict:
    """Vypočíta priemer, zložky a oddelí empirickú korekciu."""
    c1, c2, atom_h = CORRECTION[method]
    constant = c2 + natoms * atom_h

    eig = np.linalg.eigvalsh(tensor_au) * AU_TO_ANG3  # vzostupne
    perp = float(eig[:2].mean())
    par = float(eig[2])
    mean = float(eig.mean())

    return {
        "mean": mean,
        "par": par,
        "perp": perp,
        "aniso": par - perp,
        "constant": constant,
        "raw_par": (par - constant) / c1,
        "raw_perp": (perp - constant) / c1,
        "constant_share_pct": 100.0 * constant / mean,
    }


def compare(calc: float, ref: float) -> str:
    return (f"výpočet {calc:.4f} | experiment {ref:.4f} | "
            f"rozdiel {calc - ref:+.4f} ({100 * (calc - ref) / ref:+.1f} %)")


def format_report(method, h2, data, res, out_path) -> str:
    r = h2.get_distance(0, 1)
    matrix = "\n".join(
        "  [" + "".join(f"{x:11.6f}" for x in row) + " ]"
        for row in data["tensor_au"])

    return "\n".join([
        "=== MOPAC: statická dipólová polarizovateľnosť H2 ===",
        f"Metóda:                  {method}",
        f"Výstup MOPAC:            {out_path}",
        f"Zlučovacie teplo:        {data['hof_kcal_mol']:.4f} kcal/mol",
        "",
        "--- Geometria (z ASE, bez optimalizácie) ---",
        f"r(H-H) v Å:              {compare(r, EXP_R)}",
        "",
        "--- Tenzor polarizovateľnosti z rozvoja zlučovacieho tepla (a.u.) ---",
        matrix,
        "",
        "--- Porovnanie so statickým experimentom (Å^3) ---",
        f"<alfa>:                  {compare(res['mean'], EXP_ALPHA_STATIC)}",
        f"alfa rovnobežná:         {res['par']:.4f}",
        f"alfa kolmá:              {res['perp']:.4f}",
        f"anizotropia:             {res['aniso']:.4f}",
        "",
        f"--- Orientačne: optický experiment, {EXP_WAVELENGTH_NM} nm (Å^3) ---",
        "(statický výpočet a dynamické meranie nie sú priamo porovnateľné)",
        f"<alfa>:                  {compare(res['mean'], EXP_ALPHA_OPT)}",
        f"anizotropia:             {compare(res['aniso'], EXP_ANISO_OPT)}",
        "",
        "--- Empirická korekcia MOPAC (Å^3) ---",
        f"konštantný príspevok:    {res['constant']:.4f} "
        f"({res['constant_share_pct']:.1f} % z <alfa>)",
        f"surová alfa rovnobežná:  {res['raw_par']:.4f}",
        f"surová alfa kolmá:       {abs(res['raw_perp']):.4f}",
        "H má len orbitál s, preto je surová kolmá zložka nulová a celá",
        "uvedená kolmá zložka pochádza z empirickej korekcie.",
        "",
        "--- Zdroje ---",
        f"r(H-H), statická <alfa>: {CCCBDB}",
        "  (<alfa>: Olney a kol., Chem. Phys. 223 (1997) 59)",
        "Optické údaje: Bridge a Buckingham, Proc. R. Soc. A 295 (1966) 334;",
        "  Victor a Dalgarno, J. Chem. Phys. 50 (1969) 2535",
    ])


def main() -> None:
    method = sys.argv[1].upper() if len(sys.argv) > 1 else "PM7"
    if method not in CORRECTION:
        sys.exit(f"Neznáma metóda {method}. Možnosti: {', '.join(CORRECTION)}")

    h2, out_path = run_mopac(method, Path("mopac_h2_polar"))
    data = parse_output(out_path)
    res = analyse(data["tensor_au"], method, len(h2))

    report = format_report(method, h2, data, res, out_path)
    report += f"\n\nCelkový čas výpočtu:     {time.perf_counter() - start_time:.3f} s"
    print(report)

    out_path.with_suffix(".summary.txt").write_text(report + "\n", encoding="utf-8")
    out_path.with_suffix(".polarizability.json").write_text(
        json.dumps({"method": method,
                    "hof_kcal_mol": data["hof_kcal_mol"],
                    "tensor_au": data["tensor_au"].tolist(),
                    "results_ang3": res}, indent=2),
        encoding="utf-8")


if __name__ == "__main__":
    main()
