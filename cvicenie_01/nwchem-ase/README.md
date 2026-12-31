# Test NWChem – ASE

Skript `kontrola_nwchem.py` overuje prepojenie kvantovochemického programu **NWChem** s knižnicou **ASE** na molekule vodíka H₂. Používa teóriu funkcionálu hustoty (DFT).

## Čo skript vykonáva

- vytvorí molekulu H₂ s počiatočnou dĺžkou väzby 0,80 Å,
- pripojí NWChem kalkulátor s funkcionálom B3LYP a bázovou množinou 6-31G*,
- optimalizuje geometriu algoritmom BFGS,
- pomocou ASE vypočíta harmonické vibrácie metódou konečných diferencií,
- vytvorí natívny vstupný súbor NWChem, v ktorom sa vykoná optimalizácia a výpočet frekvencie,
- načíta výslednú dĺžku väzby a frekvenciu a porovná ich s referenčnými hodnotami,
- vypíše porovnanie, diagnostické informácie a čas výpočtu.

Referenčné hodnoty použité v skripte sú dĺžka väzby H–H 0,7414 Å a harmonická frekvencia 4401,2 cm⁻¹.

## Predpoklady

- Linux,
- aktívne Python/Conda prostredie s ASE,
- NWChem (skript predpokladá verziu 7.x alebo novšiu),
- MPI implementácia a príkaz `mpirun`,
- príkazy `nwchem` a `mpirun` dostupné v premennej `PATH`.

Skript nastavuje počet MPI procesov podľa počtu dostupných CPU jadier. Na niektorých systémoch môže byť potrebné upraviť konfiguráciu MPI alebo počet procesov podľa miestnych obmedzení.

## Spustenie

Základný test:

```bash
python kontrola_nwchem.py
```

Zapnutie podrobnejších diagnostických výpisov:

```bash
python kontrola_nwchem.py --debug
```

Uloženie výpisu do súboru:

```bash
python kontrola_nwchem.py > kontrola_nwchem.py_logfile
```

## Výstupy a interpretácia

Skript vytvára ASE trajektóriu optimalizácie `h2_optimization.traj`, pracovný adresár s natívnym vstupom a výstupom NWChem a pomocné súbory vibrácií. Úspešný beh má dokončiť optimalizáciu, výpočet frekvencie a spracovanie výstupu NWChem.

## Úloha

1. Spustite skript bez argumentov.
2. Zaznamenajte optimalizovanú dĺžku väzby H–H a vypočítanú harmonickú frekvenciu.
3. Porovnajte výsledky získané cez ASE s výsledkami natívneho vstupu NWChem.
4. Pri problémoch spustite skript s prepínačom `--debug` a skontrolujte dostupnosť `mpirun` a `nwchem`.
5. Zmente DFt funkcional ako aj zvacsite bazu atomovych orbitalov - ako sa zmenia pocitane parametre.
