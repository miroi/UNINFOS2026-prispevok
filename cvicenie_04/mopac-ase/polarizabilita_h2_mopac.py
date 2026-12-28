from pathlib import Path
import json
import re
import time
from ase.build import molecule
from ase.calculators.mopac import MOPAC

# Orientačné experimentálne / referenčné hodnoty pre H2 (v Å^3)
# Pozn.: V literatúre sa priemerná polarizovateľnosť H2 typicky uvádza okolo 0.80 - 0.82 Å^3
# (pre porovnanie s presnými tabuľkami napr. NIST CCCBDB si hodnoty upravte).
EXP_REFERENCE_ANG3 = {
    "source": "Literatúra / orientačný experiment (H2, plyn)",
    "alpha_avg_ang3": 0.804,      # ~ 5.43 a.u.
    "alpha_parallel_ang3": 0.94,    # pozdĺž osi väzby (orientačne)
    "alpha_perp_ang3": 0.72,        # kolmo na os väzby (orientačne)
}

AU3_TO_ANG3 = 0.529177210903 ** 3  # ~ 0.1481847 Å^3 / a.u.


def _parse_lower_triangular_3x3(block_text: str) -> list[list[float]] | None:
    """Rozparsuje dolnú trojuholníkovú maticu 3x3 z MOPAC výstupu a vráti symetrickú 3x3."""
    rows: dict[int, list[float]] = {}
    for line in block_text.splitlines():
        m = re.match(
            r"^\s*([123])\s+([+-]?\d+(?:\.\d+)?(?:\s+[+-]?\d+(?:\.\d+)?){0,2})\s*$",
            line,
        )
        if m:
            rows[int(m.group(1))] = [float(x) for x in m.group(2).split()]

    if not {1, 2, 3}.issubset(rows.keys()):
        return None
    if len(rows[1]) < 1 or len(rows[2]) < 2 or len(rows[3]) < 3:
        return None

    m11 = rows[1][0]
    m21, m22 = rows[2][0], rows[2][1]
    m31, m32, m33 = rows[3][0], rows[3][1], rows[3][2]

    return [
        [m11, m21, m31],
        [m21, m22, m32],
        [m31, m32, m33],
    ]


def run_h2_static_polarizability(
    workdir: Path = Path("mopac_h2_polar"),
    method: str = "PM7",
    label: str = "h2_static",
) -> Path:
    """Spustí jednobodový výpočet statickej polarizovateľnosti H2 cez ASE + MOPAC."""
    workdir.mkdir(parents=True, exist_ok=True)

    h2 = molecule("H2")
    calc = MOPAC(
        label=str(workdir / label),
        task=f"{method} 1SCF STATIC BONDS AUX",
    )
    h2.calc = calc
    h2.get_potential_energy()

    out_path = workdir / f"{label}.out"
    if not out_path.exists():
        raise FileNotFoundError(f"Výstupný súbor MOPAC sa nenašiel: {out_path}")
    return out_path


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


def build_experiment_comparison(data: dict, ref: dict = EXP_REFERENCE_ANG3) -> dict:
    """Porovná vypočítaný izotropný priemer a anizotropiu (z vlastných čísel) s referenciou."""
    calc_avg_ang3 = data["averages"]["ang3"]["hof"]
    ref_avg_ang3 = ref["alpha_avg_ang3"]

    comp: dict = {
        "reference_source": ref["source"],
        "reference_avg_ang3": ref_avg_ang3,
        "calculated_avg_ang3": calc_avg_ang3,
        "diff_ang3": None,
        "rel_error_pct": None,
        "anisotropy_calc_ang3": None,
        "anisotropy_ref_ang3": None,
    }

    if calc_avg_ang3 is not None and ref_avg_ang3:
        diff = calc_avg_ang3 - ref_avg_ang3
        comp["diff_ang3"] = diff
        comp["rel_error_pct"] = (diff / ref_avg_ang3) * 100.0

    eigs = data["eigenvalues_au"]["hof"]
    if eigs and len(eigs) == 3:
        # Pre lineárnu molekulu H2: max eigenvalue ~ alpha_parallel, ostatné ~ alpha_perp
        e_sorted = sorted(eigs)
        alpha_perp_au = 0.5 * (e_sorted[0] + e_sorted[1])
        alpha_par_au = e_sorted[2]
        comp["anisotropy_calc_ang3"] = (alpha_par_au - alpha_perp_au) * AU3_TO_ANG3

    if "alpha_parallel_ang3" in ref and "alpha_perp_ang3" in ref:
        comp["anisotropy_ref_ang3"] = ref["alpha_parallel_ang3"] - ref["alpha_perp_ang3"]

    return comp


def _fmt_matrix(mat: list[list[float]] | None) -> str:
    if not mat:
        return "  (nepodarilo sa sparsovať)"
    return "\n".join(
        f"  [ {row[0]:10.6f}  {row[1]:10.6f}  {row[2]:10.6f} ]" for row in mat
    )


def format_report(
    data: dict,
    comparison: dict,
    elapsed_seconds: float | None = None,
) -> str:
    lines = [
        "=== MOPAC: Statická dipólová polarizovateľnosť (H2) ===",
        f"Zdrojový súbor: {data['source_file']}",
    ]
    if data["heat_of_formation_kcal_mol"] is not None:
        lines.append(
            f"Heat of formation: {data['heat_of_formation_kcal_mol']:.4f} kcal/mol"
        )

    for label, key in [("H.o.F.", "hof"), ("Dipole", "dipole")]:
        lines.append(f"\n--- {label} ---")
        lines.append("Tenzor polarizovateľnosti (a.u.):")
        lines.append(_fmt_matrix(data["tensors_au"][key]))
        eigs = data["eigenvalues_au"][key]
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

    lines.append("\n--- Porovnanie s experimentom / referenciou ---")
    lines.append(f"Referencia: {comparison['reference_source']}")
    if comparison["calculated_avg_ang3"] is not None:
        lines.append(
            f"  <alpha> výpočet (H.o.F.): {comparison['calculated_avg_ang3']:.4f} Å^3"
        )
        lines.append(
            f"  <alpha> referencia:        {comparison['reference_avg_ang3']:.4f} Å^3"
        )
        lines.append(
            f"  Rozdiel (výpočet - ref):  {comparison['diff_ang3']:+.4f} Å^3 "
            f"({comparison['rel_error_pct']:+.2f} %)"
        )
    if comparison["anisotropy_calc_ang3"] is not None:
        lines.append(
            f"  Anizotropia Δα (výpočet): {comparison['anisotropy_calc_ang3']:.4f} Å^3"
        )
    if comparison["anisotropy_ref_ang3"] is not None:
        lines.append(
            f"  Anizotropia Δα (ref):     {comparison['anisotropy_ref_ang3']:.4f} Å^3"
        )

    if data["mopac_job_time_s"] is not None:
        lines.append(f"\nČas úlohy MOPAC:          {data['mopac_job_time_s']:.2f} s")
    if elapsed_seconds is not None:
        lines.append(f"Celkový spotrebovaný čas: {elapsed_seconds:.3f} s")

    return "\n".join(lines)


if __name__ == "__main__":
    start_time = time.perf_counter()

    out_file = run_h2_static_polarizability()
    parsed = parse_mopac_static_polarizability(out_file)
    comparison = build_experiment_comparison(parsed)

    elapsed = time.perf_counter() - start_time
    parsed["elapsed_seconds"] = round(elapsed, 6)
    parsed["comparison_with_experiment"] = comparison

    report = format_report(parsed, comparison, elapsed_seconds=elapsed)
    print(report)

    out_file.with_suffix(".summary.txt").write_text(report + "\n", encoding="utf-8")
    out_file.with_suffix(".polarizability.json").write_text(
        json.dumps(parsed, indent=2), encoding="utf-8"
    )

    print(f"\nHotovo za {elapsed:.3f} s.")

