# Cvičenie 01 – Inštalácia a kontrola výpočtového prostredia

## Cieľ cvičenia

Cieľom cvičenia je pripraviť a overiť lokálne výpočtové prostredie na počítačové molekulové modelovanie. Prostredie využíva Python, správcu balíkov Conda, knižnicu [Atomic Simulation Environment (ASE)](https://ase-lib.org/) a vybrané výpočtové nástroje:

- **Open Babel** – práca s molekulovými štruktúrami a klasickými silovými poľami,
- **MACE** – strojovo učené interatomické potenciály,
- **MOPAC** – semiempirické kvantovochemické výpočty,
- **NWChem** – kvantovochemické výpočty vrátane metód DFT.

Cvičenie obsahuje kontrolné skripty, ktoré overujú dostupnosť softvéru a vykonajú krátke výpočtové testy cez ASE.

## Obsah adresára

| Adresár | Obsah a účel |
|---|---|
| [conda/](conda/) | Diagnostika hardvéru, Conda prostredia a nainštalovaných balíkov |
| [openbabel-ase/](openbabel-ase/) | Test Open Babel a jeho prepojenia s ASE |
| [mace-ase/](mace-ase/) | Test MACE kalkulátora a optimalizácie molekuly vody |
| [mopac-ase/](mopac-ase/) | Test MOPAC/PM7 a ASE na molekule etanolu |
| [nwchem-ase/](nwchem-ase/) | Test NWChem/DFT a ASE na molekule vodíka |

## Predpoklady

- Linuxové prostredie,
- funkčná inštalácia Conda (napr. Miniforge alebo Miniconda),
- Python a balíky potrebné pre jednotlivé testy,
- spustiteľné programy MOPAC a NWChem, ak sa vykonávajú príslušné testy,
- aktívne Conda prostredie, v ktorom sú balíky nainštalované.

Tento adresár obsahuje kontrolné skripty, nie univerzálny inštalátor. Konkrétne verzie a spôsob inštalácie závisia od pripravovaného výučbového prostredia.

## Odporúčaný postup

1. Aktivujte Conda prostredie určené pre cvičenie.
2. Prejdite do adresára `conda` a spustite diagnostiku prostredia.
3. Spustite samostatné testy Open Babel, MACE, MOPAC a NWChem. Každý test spúšťajte v jeho vlastnom adresári.
4. Skontrolujte návratový stav programu, výpis na obrazovke a vytvorené výstupné súbory.
5. Zaznamenajte verzie softvéru, hardvérovú konfiguráciu a prípadné chybové hlásenia.

## Spúšťanie testov

Príklad diagnostiky Conda prostredia:

```bash
cd conda
python kontrola_conda_prostredia.py
```

Jednotlivé výpočtové testy:

```bash
cd ../openbabel-ase
python kontrola_openbabel_ase.py

cd ../mace-ase
python kontrola_mace.py

cd ../mopac-ase
python kontrola_mopac.py

cd ../nwchem-ase
python kontrola_nwchem.py
```

Podrobnosti a dostupné prepínače sú uvedené v README jednotlivých podadresárov.

## Odovzdanie výsledkov

Pre každý test si uchovajte textový výstup a vytvorené výpočtové súbory. Pri diagnostike uveďte aspoň:

- operačný systém a verziu,
- model procesora, počet jadier/vlákien a veľkosť RAM,
- informáciu o dostupnosti GPU,
- verziu Pythonu a Conda prostredia,
- verzie ASE, Open Babel, MACE, MOPAC a NWChem (podľa vykonaných testov),
- či test skončil úspešne; pri neúspechu priložte relevantnú časť chybového výpisu.

## Úlohy

1. Aktivujte pripravené Conda prostredie a overte jeho konfiguráciu.
2. Spustite diagnostický skript `conda/kontrola_conda_prostredia.py`.
3. Spustite všetkých päť kontrolných skriptov podľa dostupnosti nainštalovaného softvéru.
4. Porovnajte, ktoré programy sú dostupné a ktoré testy sa úspešne dokončili.
5. Stručne zhodnoťte, či je počítač pripravený na ďalšie cvičenia z molekulového modelovania.

**Poznámka:** Výpočtové testy môžu trvať rozdielne dlho v závislosti od procesora, počtu jadier, pamäte a dostupnosti GPU. Pri prvom spustení MACE sa môže načítavať model, čo predĺži inicializáciu.