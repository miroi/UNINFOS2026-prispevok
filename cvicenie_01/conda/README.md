# Diagnostika Conda prostredia

Skript `kontrola_conda_prostredia.py` slúži na kontrolu a dokumentáciu počítača a Conda prostredia určeného na výučbu počítačového molekulového modelovania.

## Čo skript kontroluje

- **Hardvér:** procesor, počet jadier a vlákien, frekvenciu, RAM a dostupné informácie o GPU.
- **Conda a Python:** cestu k Python interpretu, verziu Pythonu, aktívne prostredie, jeho prefix, verziu Conda a počet nainštalovaných balíkov.
- **Softvérové balíky:** ASE, Open Babel, MACE, MOPAC a NWChem. Vypíše informácie o inštalácii cez Conda/pip, dostupnosti Python modulov a spustiteľných príkazov.
- **Doplnkové kontroly:** `ase info`, `mopac --version` a závislosti dynamických knižníc pomocou `ldd`.
- **Súhrn:** tabuľku stavu kontrolovaných balíkov a informácie vhodné do dokumentácie výpočtového prostredia.

## Predpoklady

Skript je určený pre Linux a predpokladá, že príkazy `conda` a `pip` sú dostupné v premennej `PATH`. Niektoré informácie o hardvéri závisia od dostupnosti systémových nástrojov, napríklad `lscpu`, `lspci` a `nvidia-smi`.

## Spustenie

Najprv aktivujte príslušné Conda prostredie a potom v tomto adresári vykonajte:

```bash
python kontrola_conda_prostredia.py
```

Predvolene sa kontrolujú aj linknuté knižnice pomocou `ldd`. Túto časť možno vypnúť:

```bash
python kontrola_conda_prostredia.py --no-libs
```

Ak chcete uložiť výpis do súboru:

```bash
python kontrola_conda_prostredia.py > kontrola_conda_prostredia.py_logfile
```

## Vyhodnotenie

Vo výstupe skontrolujte najmä:

1. či sa používa očakávaný Python interpreter a aktívne Conda prostredie,
2. či sú ASE, Open Babel a MACE dostupné aj ako Python moduly,
3. či sú príkazy `obabel`, `mopac` a `nwchem` nájdené v `PATH`,
4. či sa pri dynamických knižniciach nevyskytujú chýbajúce závislosti,
5. či detekcia CPU, RAM a GPU zodpovedá použitému počítaču.

Skript je diagnostický nástroj. Zistenie, že balík nie je dostupný, samo osebe neznamená chybu skriptu – znamená, že daný komponent nie je v aktuálnom prostredí nainštalovaný alebo ho systém nevie nájsť.