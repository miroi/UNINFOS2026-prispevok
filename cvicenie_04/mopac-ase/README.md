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

## Porovnanie s experimentálnou polarizovateľnosťou

Pre uložený výpočet metódou **PM7** je vypočítaná stredná statická polarizovateľnosť molekuly H₂ **0,8957 Å³**. Referenčná experimentálna statická hodnota je **0,7870 Å³** (Olney a kol., 1997; databáza NIST CCCBDB).

| Veličina | Výpočet PM7 | Experiment | Rozdiel |
|---|---:|---:|---:|
| Dĺžka väzby H–H | 0,7372 Å | 0,7414 Å | −0,0042 Å (−0,6 %) |
| Stredná statická polarizovateľnosť | 0,8957 Å³ | 0,7870 Å³ | +0,1087 Å³ (+13,8 %) |
| Stredná polarizovateľnosť – optické meranie pri 632,8 nm* | 0,8957 Å³ | 0,8190 Å³ | +0,0766 Å³ (+9,4 %) |

Výpočet ďalej dáva rovnobežnú zložku polarizovateľnosti **1,0657 Å³**, kolmú zložku **0,8106 Å³** a anizotropiu **0,2550 Å³**. Experimentálna optická anizotropia pri 632,8 nm je približne **0,3100 Å³**; rozdiel výpočtu je −0,0550 Å³ (−17,7 %).

* Optická hodnota je dynamická (závisí od frekvencie svetla), zatiaľ čo výpočet 1SCF STATIC poskytuje statickú polarizovateľnosť. Ich porovnanie je preto iba orientačné a nie je priamym testom zhody statických veličín.

### Vplyv empirickej korekcie MOPAC

Pri interpretácii výsledku treba zohľadniť empirickú korekciu polarizovateľnosti v MOPAC. Pre PM7 tvorí konštantný korekčný príspevok **0,8106 Å³**, teda približne **90,5 %** výslednej strednej polarizovateľnosti. Po oddelení korekcie je surová rovnobežná zložka 0,5729 Å³ a surová kolmá zložka 0,0000 Å³.

Vodík má v tomto modeli iba orbitál s, takže surová kolmá zložka nevychádza z explicitnej orbitálovej odozvy; celá uvedená kolmá zložka pochádza z empirickej korekcie. Relatívne dobrá zhoda korigovanej strednej hodnoty s experimentom preto sama osebe nepreukazuje presnosť nekorigovanej kvantovomechanickej odozvy.

### Experimentálne zdroje

- NIST Computational Chemistry Comparison and Benchmark Database (CCCBDB): [H₂ – experimentálne údaje](https://cccbdb.nist.gov/exp2x.asp?casno=1333740).
- Statická stredná polarizovateľnosť: Olney a kol., *Chemical Physics* **223** (1997), 59.
- Optické údaje: Bridge a Buckingham, *Proceedings of the Royal Society A* **295** (1966), 334; Victor a Dalgarno, *Journal of Chemical Physics* **50** (1969), 2535.

Hodnoty v tabuľke zodpovedajú uloženému behu PM7 v súbore polarizabilita_h2_mopac.py_logfileSAVED. Iné metódy MOPAC (PM6, PM3, AM1, MNDO) môžu poskytnúť odlišné výsledky.
