import argparse
import shutil
import time
from pathlib import Path

from ase.build import molecule
from ase.optimize import BFGS
from ase.vibrations import Vibrations
from ase.units import kJ, mol, invcm
from ase.calculators.mopac import MOPAC

# ---------------------------------------------------------------------------
# Konfigurácia
# ---------------------------------------------------------------------------
METÓDA = "PM7"

ŠPECIFIKÁCIE = {
    # názov: (geometria, je_triplet)
    "CH4": ("nonlinear", False),
    "O2":  ("linear",    True),
    "CO2": ("linear",    False),
    "H2O": ("nonlinear", False),
}

# Experimentálne štandardné tvárné entalpie pri 298,15 K (kJ/mol), len na porovnanie
EXPT_DHF = {
    "CH4": -74.87,
    "O2":    0.00,
    "CO2": -393.51,
    "H2O": -241.83,
}
EXPT_DC_H = -802.30  # kJ/mol, plynná fáza CH4 + 2 O2 -> CO2 + 2 H2O


# ---------------------------------------------------------------------------
# Pomocné funkcie pre MOPAC
# ---------------------------------------------------------------------------
def vytvor_mopac_kalkulator(označenie: str, je_triplet: bool = False) -> MOPAC:
    """Vráti MOPAC kalkulátor; základný stav O2 je triplet."""
    spin_kľúč = " TRIPLET UHF" if je_triplet else ""
    return MOPAC(
        label=označenie,
        method=METÓDA,
        task=f"1SCF GRADIENTS PRECISE{spin_kľúč}",
        command="mopac PREFIX.mop > /dev/null 2>&1",
    )


def relaxuj_a_získaj_dhf(názov: str, je_triplet: bool = False, fmax: float = 5e-4):
    """Optimalizuje molekulu a vráti (atoms, dHf v eV, počet krokov)."""
    atoms = molecule(názov)
    atoms.pbc = False
    calc = vytvor_mopac_kalkulator(f"mopac_opt_{názov}", je_triplet=je_triplet)
    atoms.calc = calc
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=fmax)
    dhf_ev = calc.get_final_heat_of_formation()  # eV
    return atoms, dhf_ev, opt.nsteps


def analyzuj_vibrácie(názov: str, atoms, geometria: str, je_triplet: bool = False):
    """Voliteľné: harmonické frekvencie a ZPE. Nepoužíva sa pre dcH z dHf."""
    vib_priečinok = Path(f"vib_mopac_{názov}")
    if vib_priečinok.exists():
        shutil.rmtree(vib_priečinok)

    atoms.calc = vytvor_mopac_kalkulator(f"mopac_vib_{názov}", je_triplet=je_triplet)
    vib = Vibrations(atoms, name=str(vib_priečinok), delta=0.01)
    vib.run()
    vib_energie = vib.get_energies()
    zpe = vib.get_zero_point_energy()
    vib.clean()
    if vib_priečinok.exists():
        shutil.rmtree(vib_priečinok)

    n_tr = 5 if geometria == "linear" else 6
    interné_cm1 = [e.real / invcm for e in vib_energie[n_tr:]]
    return interné_cm1, zpe


# ---------------------------------------------------------------------------
# Jadro: spaľovacia entalpia iba z dHf(298,15 K)
# ---------------------------------------------------------------------------
def spaľovacia_entalpia_z_dhf(dhf_ev: dict) -> dict:
    """
    Vypočíta spaľovaciu entalpiu metánu v plynnej fáze pri 298,15 K čisto
    z hodnôt FINAL HEAT OF FORMATION z MOPAC.

    Reakcia: CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)

    dHf z MOPAC je skutočná tvárná entalpia pri 298,15 K v tom zmysle, že
    semiempirická parametrizácia bola fitovaná tak, aby priamo reprodukovala
    tvárné entalpie. Preto sa tu nepridáva ZPE ani tepelná korekcia: išlo by
    o dvojité započítanie.

    Vracia slovník s:
      - dc_h_raw_kj    : s vlastným dHf(O2) z PM7 (nenulové)
      - dc_h_ref_kj    : s dHf(O2) núteným na 0 (prvková referencia)
      - dc_h_raw_ev    : to isté ako dc_h_raw_kj, ale v eV
      - dc_h_ref_ev    : to isté ako dc_h_ref_kj, ale v eV
    """
    na_kj = lambda e: e / (kJ / mol)

    d_ch4 = na_kj(dhf_ev["CH4"])
    d_o2  = na_kj(dhf_ev["O2"])
    d_co2 = na_kj(dhf_ev["CO2"])
    d_h2o = na_kj(dhf_ev["H2O"])

    dc_raw = (d_co2 + 2.0 * d_h2o) - (d_ch4 + 2.0 * d_o2)
    dc_ref = (d_co2 + 2.0 * d_h2o) - (d_ch4 + 2.0 * 0.0)

    return {
        "dhf_kj": {"CH4": d_ch4, "O2": d_o2, "CO2": d_co2, "H2O": d_h2o},
        "dc_h_raw_kj": dc_raw,
        "dc_h_ref_kj": dc_ref,
        "dc_h_raw_ev": dc_raw * (kJ / mol),
        "dc_h_ref_ev": dc_ref * (kJ / mol),
    }


# ---------------------------------------------------------------------------
# Hlavný program
# ---------------------------------------------------------------------------
def main(s_vibráciami: bool = False) -> None:
    # Meranie celkového času
    t_štart = time.perf_counter()

    print("=== Inicializácia MOPAC kalkulátora ===")
    print(f"Metóda             : {METÓDA} (semiempirický NDDO Hamiltonián)")
    print("Reakcia            : CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(g)")
    print("Definícia energie  : FINAL HEAT OF FORMATION dHf(298,15 K)")
    print("Poznámka           : dHf z MOPAC je už entalpia pri 298,15 K;")
    print("                     pre dcH sa nepridáva ZPE ani tepelné korekcie.")
    if s_vibráciami:
        print("Vibrácie           : ZAPNUTÉ (len informatívne, nepoužité pre dcH)")

    print("\n=== Tesná optimalizácia geometrie ===")
    dhf_ev = {}
    výsledky = {}
    for názov, (geom, je_triplet) in ŠPECIFIKÁCIE.items():
        t0 = time.perf_counter()
        atoms, dhf, kroky = relaxuj_a_získaj_dhf(názov, je_triplet=je_triplet, fmax=5e-4)
        dt = time.perf_counter() - t0
        dhf_ev[názov] = dhf
        výsledky[názov] = {"atoms": atoms, "dhf_ev": dhf}
        stav = "triplet" if je_triplet else "singlet"
        print(f"[{názov:<3} ({stav:<7})] kroky={kroky:<2} | "
              f"dHf_298K={dhf / (kJ / mol):+8.2f} kJ/mol | čas={dt:.2f} s")

    # --- Jadrový výpočet: spaľovacia entalpia čisto z dHf ---
    comb = spaľovacia_entalpia_z_dhf(dhf_ev)
    d = comb["dhf_kj"]

    print("\n=== Spaľovanie metánu v plynnej fáze: iba dHf(298,15 K) ===")
    print(f"{'Druh':<6}{'PM7 dHf (kJ/mol)':>20}{'Expt dHf (kJ/mol)':>22}")
    for sp in ("CH4", "O2", "CO2", "H2O"):
        print(f"{sp:<6}{d[sp]:>20.2f}{EXPT_DHF[sp]:>22.2f}")

    print()
    print(f"dcH_298K (PM7 dHf, surové O2)     = {comb['dc_h_raw_kj']:+8.2f} kJ/mol"
          f"  ({comb['dc_h_raw_ev']:+.4f} eV)")
    print(f"dcH_298K (PM7 dHf, dHf(O2)=0)     = {comb['dc_h_ref_kj']:+8.2f} kJ/mol"
          f"  ({comb['dc_h_ref_ev']:+.4f} eV)")
    print(f"Experimentálna referencia         = {EXPT_DC_H:+8.2f} kJ/mol")
    print(f"Chyba vs. experiment (ref)        = "
          f"{comb['dc_h_ref_kj'] - EXPT_DC_H:+8.2f} kJ/mol")

    # --- Voliteľné vibrácie (NEPOUŽÍVAJÚ SA pre dcH) ---
    if s_vibráciami:
        print("\n=== Harmonické vibrácie (len informatívne) ===")
        for názov, (geom, je_triplet) in ŠPECIFIKÁCIE.items():
            atoms = výsledky[názov]["atoms"]
            frekvencie, zpe = analyzuj_vibrácie(názov, atoms, geom, je_triplet=je_triplet)
            výsledky[názov]["freqs"] = frekvencie
            výsledky[názov]["zpe"] = zpe
            print(f"[{názov:<3}] ZPE = {zpe:.4f} eV | "
                  f"počet módov (interné) = {len(frekvencie)}")

        print("\nPOZNÁMKA: ZPE hodnoty vyššie sú uvedené len pre úplnosť.")
        print("          Nepridávajú sa k dHf pri tvorbe dcH, pretože")
        print("          dHf z MOPAC je už tvárná entalpia pri 298,15 K.")

    # --- Dĺžky väzieb po relaxácii ---
    d_ch  = výsledky["CH4"]["atoms"].get_distance(0, 1)
    d_oo  = výsledky["O2"]["atoms"].get_distance(0, 1)
    d_co  = výsledky["CO2"]["atoms"].get_distance(0, 1)
    d_oh  = výsledky["H2O"]["atoms"].get_distance(0, 1)

    print("\n=== Dĺžky väzieb po relaxácii vs. experiment ===")
    print(f"C-H v CH4          : {d_ch:.4f} A  (Expt: 1,087 A)")
    print(f"O=O v O2 (triplet) : {d_oo:.4f} A  (Expt: 1,208 A)")
    print(f"C=O v CO2          : {d_co:.4f} A  (Expt: 1,160 A)")
    print(f"O-H v H2O          : {d_oh:.4f} A  (Expt: 0,958 A)")

    # --- Vyčistenie dočasných súborov ---
    for prípona in ("*.mop", "*.out", "*.arc"):
        for f in Path(".").glob(prípona):
            f.unlink()

    # --- Celkový čas ---
    t_celkový = time.perf_counter() - t_štart
    print(f"\n=== Celkový čas výpočtu: {t_celkový:.2f} s ===")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--vib",
        action="store_true",
        help="Spustiť aj harmonické vibrácie (ZPE); nepoužité pre dcH.",
    )
    args = parser.parse_args()
    main(s_vibráciami=args.vib)
