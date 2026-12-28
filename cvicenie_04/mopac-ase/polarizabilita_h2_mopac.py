from pathlib import Path
import json
import re
import time
from ase.build import molecule
from ase.calculators.mopac import MOPAC

# Experimentálna / referenčná geometria H2
EXP_GEOMETRY_REF = {
    "source": "Experimentálna rovnovážna geometria H2 (plyn)",
    "citation": "DOPLŇTE PRIMÁRNY ZDROJ (napr. Huber & Herzberg / NIST CCCBDB)",
    "bond_length_ang": 0.7414,
}

# Statická referenčná polarizovateľnosť H2 (v Å^3)
# Doplňte priamo citovaný zdroj (citation) a ak máte v tabuľke aj zložky,
# vyplňte alpha_parallel_ang3 a alpha_perp_ang3.
EXP_REFERENCE_ANG3 = {
    "regime": "static",
    "source": "Plynný H2 (statická referencia; doplňte priamo citovaný zdroj)",
    "citation": "DOPLŇTE_CITÁCIU_PRE_STATICKÉ_ALPHA",
    "alpha_avg_ang3": 0.802,        # ~ 5.41 a.u.
    "alpha_parallel_ang3": None,    # voliteľné: doplňte z tabuľky
    "alpha_perp_ang3": None,        # voliteľné: doplňte z tabuľky
}

# Voliteľná optická (dynamická / frekvenčne závislá) referencia pre H2.
# Vždy uvádzajte vlnovú dĺžku wavelength_nm, aby sa nemiešala so statickou hodnotou.
OPTICAL_REFERENCE_ANG3 = None
# Príklad šablóny po doplnení zdroja:
# OPTICAL_REFERENCE_ANG3 = {
#     "regime": "dynamic_optical",
#     "wavelength_nm": 632.8,
#     "source": "Optické meranie (rozptyl / Kerr)",
#     "citation": "DOPLŇTE_CITÁCIU_OPTICKÉHO_MERANIA",
#     "alpha_avg_ang3": None,
#     "anisotropy_ang3": None,
# }

AU3_TO_ANG3 = 0.529177210903 ** 3  # ~ 0.1481847 Å^3 / a.u.


def _parse_lower_triangular_3x3(block_text: str) -> list[list[float]] | None:
    """Rozparsuje dolnú trojuholníkovú maticu 3x3 z MOPAC výstupu (pred ROOT NO.)."""
    matrix_part = re.split(
        r"\bROOT NO\.", block_text, maxsplit=1, flags=re.IGNORECASE
    )[0]

    sep_match = re.search(r"-{5,}\s*\n(.*)", matrix_part, re.DOTALL)
    target = sep_match.group(1) if sep_match else matrix_part

    rows: dict[int, list[float]] = {}
    for line in target.splitlines():
        m = re.match(
            r"^\s*([123])\s+([+-]?\d+\.\d+(?:\s+[+-]?\d+\.\d+){0,2})\s*$",
            line,
        )
        if m:
            idx = int(m.group(1))
            if idx not in rows:
                vals = [float(x) for x in m.group(2).split()]
                if len(vals) == idx:
                    rows[idx] = vals

    if not {1, 2, 3}.issubset(rows.keys()):
        return None

    m11 = rows[1][0]
    m21, m22 = rows[2][0], rows[2][1]
    m31, m32, m33 = rows[3][0], rows[3][1], rows[3][2]

    return [
        [m11, m21, m31],
        [m21, m22, m32],
        [m31, m32, m33],
    ]


def build_geometry_info(h2, exp_geom: dict = EXP_GEOMETRY_REF) -> dict:
    """Zozbiera informácie o použitej geometrii H2 a porovná väzbu s experimentom."""
    bond_len = float(h2.get_distance(0, 1))
    ref_len = float(exp_geom["bond_length_ang"])
    diff = bond_len - ref_len
    rel_pct = (diff / ref_len) * 100.0 if ref_len else None

    return {
        "source": "ase.build.molecule('H2') (bez predchádzajúcej optimalizácie, 1SCF)",
        "bond_length_ang": bond_len,
        "positions_ang": h2.get_positions().tolist(),
        "experiment_comparison": {
            "source": exp_geom["source"],
            "citation": exp_geom.get("citation"),
            "reference_bond_length_ang": ref_len,
            "diff_ang": diff,
            "rel_error_pct": rel_pct,
        },
    }


def run_h2_static_polarizability(
    workdir: Path = Path("mopac_h2_polar"),
    method: str = "PM7",
    label: str = "h2_static",
) -> tuple[Path, dict]:
    """Spustí jednobodový výpočet statickej polarizovateľnosti H2 cez ASE + MOPAC."""
    workdir.mkdir(parents=True, exist_ok=True)

    h2 = molecule("H2")
    geom_info = build_geometry_info(h2)

    calc = MOPAC(
        label=str(workdir / label),
        task=f"{method} 1SCF STATIC BONDS AUX",
    )
    h2.calc = calc
    h2.get_potential_energy()

    out_path = workdir / f"{label}.out"
    if not out_path.exists():
        raise FileNotFoundError(f"Výstupný súbor MOPAC sa nenašiel: {out_path}")
    return out_path, geom_info


def parse_mopac_static_polarizability(out_path: Path) -> dict:
    """Extrahuje tenzory, vlastné čísla a priemernú statickú polarizovateľnosť (MOPAC v23+)."""
    text = out_path.read_text(encoding="utf-8", errors="replace")

    data: dict = {
        "source_file": str(out_path),
        "heat_of_formation_kcal_mol": None,
        "tensors_au": {"hof": None, "dipole": None},
        "eigenvalues_au": {"hof": None, "dipole": None},
        "averages": {
            "au": {"hof": None, "dipole": None},
            "ang3": {"hof": None, "dipole": None},
            "esu": {"hof": None, "dipole": None},
        },
        "mopac_job_time_s": None,
    }

    hof_match = re.search(
        r"FINAL HEAT OF FORMATION\s*=\s*([+-]?\d+(?:\.\d+)?)\s*KCAL/MOL",
        text,
        re.IGNORECASE,
    )
    if hof_match:
        data["heat_of_formation_kcal_mol"] = float(hof_match.group(1))

    tensor_specs = [
        (
            "hof",
            r"Polarizability Tensor from Heat of Formation:(.*?)(?=Polarizability Tensor from Dipole Moment:|Average Polarizability|\Z)",
        ),
        (
            "dipole",
            r"Polarizability Tensor from Dipole Moment:(.*?)(?=Average Polarizability|\Z)",
        ),
    ]
    for key, pattern in tensor_specs:
        m = re.search(pattern, text, re.DOTALL | re.IGNORECASE)
        if m:
            sec = m.group(1)
            data["tensors_au"][key] = _parse_lower_triangular_3x3(sec)
            root_m = re.search(
                r"ROOT NO\.\s+1\s+2\s+3\s*\n\s*([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)",
                sec,
            )
            if root_m:
                data["eigenvalues_au"][key] = [float(x) for x in root_m.groups()]

    avg_block = re.search(
        r"Average Polarizability from:\s*H\.o\.F\s+Dipole\s*\n"
        r"\s*([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s+A\.U\.\s*\n"
        r"\s*([+-]?\d+(?:\.\d+)?)\s+([+-]?\d+(?:\.\d+)?)\s+ANG\.\*\*3\s*\n"
        r"\s*([+-]?\d+(?:\.\d+(?:[DE][+-]?\d+)?))\s+([+-]?\d+(?:\.\d+(?:[DE][+-]?\d+)?))\s+ESU",
        text,
        re.IGNORECASE,
    )
    if avg_block:
        g = avg_block.groups()
        data["averages"]["au"] = {"hof": float(g[0]), "dipole": float(g[1])}
        data["averages"]["ang3"] = {"hof": float(g[2]), "dipole": float(g[3])}
        data["averages"]["esu"] = {
            "hof": float(g[4].replace("D", "E")),
            "dipole": float(g[5].replace("D", "E")),
        }

    job_t = re.search(
        r"TOTAL JOB TIME:\s*([+-]?\d+(?:\.\d+)?)\s*SECONDS", text, re.IGNORECASE
    )
    if job_t:
        data["mopac_job_time_s"] = float(job_t.group(1))

    return data


def build_experiment_comparison(
    data: dict,
    ref: dict = EXP_REFERENCE_ANG3,
    optical_ref: dict | None = OPTICAL_REFERENCE_ANG3,
) -> dict:
    """Porovná vypočítanú statickú polarizovateľnosť so statickou referenciou (a voliteľne optickou)."""
    calc_avg_ang3 = data["averages"]["ang3"]["hof"]
    ref_avg_ang3 = ref.get("alpha_avg_ang3")

    comp: dict = {
        "regime": ref.get("regime", "static"),
        "reference_source": ref["source"],
        "reference_citation": ref.get("citation"),
        "reference_avg_ang3": ref_avg_ang3,
        "calculated_avg_ang3": calc_avg_ang3,
        "diff_avg_ang3": None,
        "rel_error_avg_pct": None,
        "alpha_parallel_calc_ang3": None,
        "alpha_perp_calc_ang3": None,
        "alpha_parallel_ref_ang3": ref.get("alpha_parallel_ang3"),
        "alpha_perp_ref_ang3": ref.get("alpha_perp_ang3"),
        "anisotropy_calc_ang3": None,
        "anisotropy_ref_ang3": None,
        "optical_reference": None,
    }

    if calc_avg_ang3 is not None and ref_avg_ang3:
        diff = calc_avg_ang3 - ref_avg_ang3
        comp["diff_avg_ang3"] = diff
        comp["rel_error_avg_pct"] = (diff / ref_avg_ang3) * 100.0

    eigs = data["eigenvalues_au"]["hof"]
    if eigs and len(eigs) == 3:
        e_sorted = sorted(eigs)
        alpha_perp_ang3 = 0.5 * (e_sorted[0] + e_sorted[1]) * AU3_TO_ANG3
        alpha_par_ang3 = e_sorted[2] * AU3_TO_ANG3
        comp["alpha_perp_calc_ang3"] = alpha_perp_ang3
        comp["alpha_parallel_calc_ang3"] = alpha_par_ang3
        comp["anisotropy_calc_ang3"] = alpha_par_ang3 - alpha_perp_ang3

    ref_par = ref.get("alpha_parallel_ang3")
    ref_perp = ref.get("alpha_perp_ang3")
    if ref_par is not None and ref_perp is not None:
        comp["anisotropy_ref_ang3"] = ref_par - ref_perp

    if optical_ref is not None:
        opt_entry = dict(optical_ref)
        if opt_entry.get("wavelength_nm") is None:
            opt_entry["warning"] = "Chýba wavelength_nm pre optickú (dynamickú) referenciu."
        comp["optical_reference"] = opt_entry

    return comp


def _fmt_matrix(mat: list[list[float]] | None) -> str:
    if not mat:
        return "  (nepodarilo sa sparsovať)"
    return "\n".join(
        f"  [ {row[0]:10.6f}  {row[1]:10.6f}  {row[2]:10.6f} ]" for row in mat
    )


def format_report(
    data: dict,
    geom_info: dict,
    comparison: dict,
    elapsed_seconds: float | None = None,
) -> str:
    g_exp = geom_info["experiment_comparison"]
    pos = geom_info["positions_ang"]

    lines = [
        "=== MOPAC: Statická dipólová polarizovateľnosť (H2) ===",
        f"Zdrojový súbor: {data['source_file']}",
        "\n--- Geometria H2 ---",
        f"Zdroj geometrie:       {geom_info['source']}",
        f"Dĺžka väzby r(H-H):    {geom_info['bond_length_ang']:.5f} Å",
        f"H1 súradnice (Å):      ({pos[0][0]:+.5f}, {pos[0][1]:+.5f}, {pos[0][2]:+.5f})",
        f"H2 súradnice (Å):      ({pos[1][0]:+.5f}, {pos[1][1]:+.5f}, {pos[1][2]:+.5f})",
        f"Referencia (geom.):    {g_exp['source']} [{g_exp.get('citation') or 'bez citácie'}]",
        f"  r_exp(H-H):          {g_exp['reference_bond_length_ang']:.5f} Å",
        f"  Rozdiel (calc - exp): {g_exp['diff_ang']:+.5f} Å ({g_exp['rel_error_pct']:+.2f} %)",
    ]

    if data["heat_of_formation_kcal_mol"] is not None:
        lines.append(
            f"\nHeat of formation: {data['heat_of_formation_kcal_mol']:.4f} kcal/mol"
        )

    lines.append("\n--- H.o.F. ---")
    lines.append("Tenzor polarizovateľnosti (a.u.):")
    lines.append(_fmt_matrix(data["tensors_au"]["hof"]))
    eigs = data["eigenvalues_au"]["hof"]
    if eigs:
        lines.append(
            f"Vlastné čísla (a.u.): {', '.join(f'{x:.5f}' for x in eigs)}"
        )

    avg = data["averages"]
    lines.append("\nIzotropný priemer <alpha>:")
    if avg["au"]["hof"] is not None:
        lines.append(
            f"  H.o.F.:  {avg['au']['hof']:.6f} a.u. | "
            f"{avg['ang3']['hof']:.6f} Å^3 | {avg['esu']['hof']:.6e} esu"
        )
        lines.append(
            f"  Dipole: {avg['au']['dipole']:.6f} a.u. | "
            f"{avg['ang3']['dipole']:.6f} Å^3 | {avg['esu']['dipole']:.6e} esu"
        )

    lines.append("\n--- Porovnanie polarizovateľnosti (režim: static) ---")
    lines.append(f"Referencia: {comparison['reference_source']}")
    lines.append(f"Citácia:    {comparison.get('reference_citation') or 'neuvedená'}")

    if comparison["calculated_avg_ang3"] is not None and comparison["reference_avg_ang3"] is not None:
        lines.append(
            f"  <alpha>: calc={comparison['calculated_avg_ang3']:.4f} Å^3 | "
            f"ref={comparison['reference_avg_ang3']:.4f} Å^3 | "
            f"diff={comparison['diff_avg_ang3']:+.4f} Å^3 ({comparison['rel_error_avg_pct']:+.2f} %)"
        )

    if comparison["alpha_parallel_calc_ang3"] is not None:
        ref_par = comparison["alpha_parallel_ref_ang3"]
        ref_txt = f"{ref_par:.4f} Å^3" if ref_par is not None else "neuvedené"
        lines.append(
            f"  α∥:      calc={comparison['alpha_parallel_calc_ang3']:.4f} Å^3 | ref={ref_txt}"
        )

    if comparison["alpha_perp_calc_ang3"] is not None:
        ref_perp = comparison["alpha_perp_ref_ang3"]
        ref_txt = f"{ref_perp:.4f} Å^3" if ref_perp is not None else "neuvedené"
        lines.append(
            f"  α⊥:      calc={comparison['alpha_perp_calc_ang3']:.4f} Å^3 | ref={ref_txt}"
        )

    if comparison["anisotropy_calc_ang3"] is not None:
        ref_ani = comparison["anisotropy_ref_ang3"]
        ref_txt = f"{ref_ani:.4f} Å^3" if ref_ani is not None else "neuvedené"
        lines.append(
            f"  Δα:      calc={comparison['anisotropy_calc_ang3']:.4f} Å^3 | ref={ref_txt}"
        )

    opt_ref = comparison.get("optical_reference")
    if opt_ref is not None:
        wl = opt_ref.get("wavelength_nm")
        wl_txt = f"{wl} nm" if wl is not None else "CHÝBA vlnová dĺžka"
        lines.append(
            f"\n--- Oddelená optická / dynamická referencia (λ = {wl_txt}) ---"
        )
        lines.append(
            f"  Zdroj: {opt_ref.get('source')} [{opt_ref.get('citation') or 'bez citácie'}]"
        )
        if opt_ref.get("alpha_avg_ang3") is not None:
            lines.append(f"  <alpha>(λ): {opt_ref['alpha_avg_ang3']:.4f} Å^3")
        if opt_ref.get("anisotropy_ang3") is not None:
            lines.append(f"  Δα(λ):      {opt_ref['anisotropy_ang3']:.4f} Å^3")
        if "warning" in opt_ref:
            lines.append(f"  Upozornenie: {opt_ref['warning']}")

    if data["mopac_job_time_s"] is not None:
        lines.append(f"\nČas úlohy MOPAC:          {data['mopac_job_time_s']:.2f} s")
    if elapsed_seconds is not None:
        lines.append(f"Celkový spotrebovaný čas: {elapsed_seconds:.3f} s")

    return "\n".join(lines)


if __name__ == "__main__":
    start_time = time.perf_counter()

    out_file, geom_info = run_h2_static_polarizability()
    parsed = parse_mopac_static_polarizability(out_file)
    comparison = build_experiment_comparison(parsed)

    elapsed = time.perf_counter() - start_time
    parsed["geometry"] = geom_info
    parsed["elapsed_seconds"] = round(elapsed, 6)
    parsed["comparison_with_experiment"] = comparison

    report = format_report(parsed, geom_info, comparison, elapsed_seconds=elapsed)
    print(report)

    out_file.with_suffix(".summary.txt").write_text(report + "\n", encoding="utf-8")
    out_file.with_suffix(".polarizability.json").write_text(
        json.dumps(parsed, indent=2), encoding="utf-8"
    )

    print(f"\nHotovo za {elapsed:.3f} s.")

