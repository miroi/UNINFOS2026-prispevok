# Polarizovateľnosť molekuly H₂ v programe MOPAC cez ASE

Adresár obsahuje Python skript na výpočet statickej dipólovej polarizovateľnosti molekuly H₂ semiempirickými metódami programu MOPAC, ktorý sa spúšťa cez kalkulátor ASE.

## Súbory

- [polarizabilita_h2_mopac.py](polarizabilita_h2_mopac.py) – spustenie MOPAC, parsovanie výstupu, analýza tenzora a vytvorenie reportu.
- `polarizabilita_h2_mopac.py_logfileSAVED` – uložený pomocný/logovací súbor.
- `README.md` – tento opis.

## Požiadavky a spustenie

Potrebný je Python s balíkmi ASE a NumPy a funkčná inštalácia MOPAC dostupná príkazom `mopac` v premennej `PATH`.

```bash
python polarizabilita_h2_mopac.py        # predvolená metóda PM7
python polarizabilita_h2_mopac.py AM1
python polarizabilita_h2_mopac.py PM6
python polarizabilita_h2_mopac.py PM3
python polarizabilita_h2_mopac.py MNDO
```

Skript používa geometriu `ase.build.molecule("H2")` bez optimalizácie. MOPAC vykoná jednobodový výpočet s úlohou `1SCF STATIC`. Zo súboru MOPAC `.out` sa načíta zlučovacie teplo a tenzor polarizovateľnosti.

## Výstupy

Výsledky sa ukladajú do adresára `mopac_h2_polar/`. Pre zvolenú metódu vzniká výstup MOPAC `.out`, textový súhrn `.summary.txt` a JSON súbor `.polarizability.json`.

## Interpretácia

Report uvádza izotropný priemer, pozdĺžnu a kolmú zložku a anizotropiu v Å³. Súčasne oddeľuje empirickú korekciu používanú MOPAC od surovej odozvy. Pri H₂ je dôležité, že vodík má iba orbitál s; kolmá zložka môže byť preto v tomto modeli tvorená predovšetkým empirickým korekčným príspevkom. Dobrá zhoda celkovej hodnoty s experimentom sama osebe nedokazuje presnosť nekorigovanej kvantovomechanickej odozvy.

Referenčná statická stredná polarizovateľnosť v skripte je 0,787 Å³. Optické údaje pri 632,8 nm sú dynamické a so statickým výpočtom sa dajú porovnávať iba orientačne. Zdroje sú uvedené v skripte.
