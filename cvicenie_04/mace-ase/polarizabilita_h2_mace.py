from pathlib import Path
import json
import time
import numpy as np
from ase.build import molecule
from mace.calculators import mace_mdp  # vyžaduje mace-torch s podporou MACE-MDP

EXP_GEOMETRY_REF = {
    "source": "Experimentálna rovnovážna geometria H2 (plyn)",
    "citation": "DOPLŇTE PRIMÁRNY ZDROJ (napr. Huber & Herzberg)",
    "bond_length_ang": 0.7414,
}

# Referenčné dáta ostávajú uložené len ako metadáta; priame porovnanie s Å^3
# je zámerne vypnuté, kým nie je overená konverzia z e * Å^2 / V na Å^3.
EXP_STATIC_REF_ANG3 = {
    "regime": "static",
    "source": "NIST CCCBDB — Experimental data for H2 (1997Oln)",
    "url": "https://cccbdb.nist.gov/exp2x.asp?casno=1333740",
    "alpha_avg_ang3": 0.787,
    "alpha_parallel_ang3": None,
    "alpha_perp_ang3": None,
}


def compute_h2_polarizability_mace(
    device: str = "cpu",
    dtype: str = "float64",
    exp_ref: dict = EXP_STATIC_REF_ANG3,
) -> dict:
    """Vypočíta 3x3 tenzor polarizovateľnosti H2 cez ASE + MACE-MDP v jednotkách e*Å^2/V."""
    h2 = molecule("H2")
    bond_len = float(h2.get_distance(0, 1))
    diff_bond = bond_len - EXP_GEOMETRY_REF["bond_length_ang"]
    rel_bond_pct = (diff_bond / EXP_GEOMETRY_REF["bond_length_ang"]) * 100.0

    calc = mace_mdp(device=device, default_dtype=dtype)
    h2.calc = calc

    raw_alpha = calc.get_property("polarizability", h2)
    alpha_raw = np.asarray(raw_alpha, dtype=float).reshape(3, 3)

    # Symetrizácia pre numerickú kontrolu a vlastné čísla (vzostupne)
    alpha_sym = 0.5 * (alpha_raw + alpha_raw.T)
    eigvals = np.sort(np.linalg.eigvalsh(alpha_sym))

    alpha_perp = float(0.5 * (eigvals[0] + eigvals[1]))
    alpha_par = float(eigvals[2])
    anisotropy = float(alpha_par - alpha_perp)
    iso_avg = float(np.trace(alpha_sym) / 3.0)

    return {
        "calculator": "MACE-MDP (mace.calculators.mace_mdp)",
        "device": device,
        "dtype": dtype,
        "tensor_units": "e * Ang^2 / V",
        "geometry": {
            "source": "ase.build.molecule('H2')",
            "bond_length_ang": bond_len,
            "ref_bond_length_ang": EXP_GEOMETRY_REF["bond_length_ang"],
            "ref_source": EXP_GEOMETRY_REF["source"],
            "ref_citation": EXP_GEOMETRY_REF["citation"],
            "diff_bond_ang": diff_bond,
            "rel_error_pct": rel_bond_pct,
            "positions_ang": h2.get_positions().tolist(),
        },
        "polarizability_tensor_e_ang2_per_v": alpha_sym.tolist(),
        "eigenvalues_e_ang2_per_v": eigvals.tolist(),
        "alpha_parallel_e_ang2_per_v": alpha_par,
        "alpha_perp_e_ang2_per_v": alpha_perp,
        "anisotropy_e_ang2_per_v": anisotropy,
        "isotropic_average_e_ang2_per_v": iso_avg,
        "experiment_comparison": {
            "status": "skipped_unit_mismatch",
            "reason": (
                "Priame porovnanie s referenciou v Å^3 je vypnuté: výstup MACE-MDP "
                "je v e*Å^2/V a bez overenej konverznej konštanty by išlo o nesúlad jednotiek."
            ),
            "regime": exp_ref.get("regime", "static"),
            "source": exp_ref["source"],
            "url": exp_ref.get("url"),
            "ref_avg_ang3": exp_ref.get("alpha_avg_ang3"),
            "ref_parallel_ang3": exp_ref.get("alpha_parallel_ang3"),
            "ref_perp_ang3": exp_ref.get("alpha_perp_ang3"),
        },
    }


def format_mace_report(data: dict, elapsed_seconds: float) -> str:
    """Vytvorí čitateľnú textovú správu z výsledkov ASE-MACE bez priameho porovnania v Å^3."""
    mat = np.asarray(data["polarizability_tensor_e_ang2_per_v"], dtype=float)
    eigs = data["eigenvalues_e_ang2_per_v"]
    geom = data["geometry"]
    exp = data["experiment_comparison"]

    lines = [
        "=== ASE + MACE: Polarizovateľnosť molekuly H2 ===",
        f"Kalkulátor:            {data['calculator']} ({data['device']}, {data['dtype']})",
        f"Jednotky tenzora:      {data['tensor_units']}",
        "\n--- Geometria H2 ---",
        f"Zdroj:                 {geom['source']}",
        f"r(H-H):                {geom['bond_length_ang']:.5f} Å (ref: {geom['ref_bond_length_ang']:.5f} Å, diff: {geom['diff_bond_ang']:+.5f} Å, {geom['rel_error_pct']:+.2f} %)",
        "\n--- Tenzor polarizovateľnosti (e*Å^2/V) ---",
    ]
    for row in mat:
        lines.append(f"  [ {row[0]:10.6f}  {row[1]:10.6f}  {row[2]:10.6f} ]")

    lines.extend([
        f"Vlastné čísla (e*Å^2/V): {format(', '.join(f'{x:.5f}' for x in eigs))}",
        f"α∥ (odhad):            {data['alpha_parallel_e_ang2_per_v']:.5f} e*Å^2/V",
        f"α⊥ (odhad):            {data['alpha_perp_e_ang2_per_v']:.5f} e*Å^2/V",
        f"Anizotropia Δα:        {data['anisotropy_e_ang2_per_v']:.5f} e*Å^2/V",
        f"Izotropný priemer <α>: {data['isotropic_average_e_ang2_per_v']:.5f} e*Å^2/V",
        f"\n--- Porovnanie s experimentom (režim: {exp['regime']}) ---",
        f"Stav:                  {exp['status']}",
        f"Zdroj referencie:      {exp['source']}",
    ])
    if exp.get("url"):
        lines.append(f"URL:                   {exp['url']}")
    if exp.get("ref_avg_ang3") is not None:
        lines.append(f"Referenčné <α> (Å^3):  {exp['ref_avg_ang3']:.4f} Å^3 (neporovnávané priamo)")
    lines.append(f"Poznámka:              {exp['reason']}")
    lines.append(f"\nCelkový spotrebovaný čas: {elapsed_seconds:.3f} s")
    return "\n".join(lines)


if __name__ == "__main__":
    t0 = time.perf_counter()
    result = compute_h2_polarizability_mace(device="cpu", dtype="float64")
    elapsed = time.perf_counter() - t0
    result["elapsed_seconds"] = round(elapsed, 6)

    report = format_mace_report(result, elapsed)
    print(report)

    outdir = Path("mace_h2_polar")
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "h2_polarizability.summary.txt").write_text(report + "\n", encoding="utf-8")
    (outdir / "h2_polarizability.json").write_text(json.dumps(result, indent=2), encoding="utf-8")

