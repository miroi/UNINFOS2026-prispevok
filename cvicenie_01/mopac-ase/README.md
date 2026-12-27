# Test MOPAC – ASE

Skript `kontrola_mopac.py` kontroluje prepojenie semiempirického kvantovochemického programu **MOPAC** s knižnicou **ASE**. Testovacím systémom je molekula etanolu (CH₃CH₂OH).

## Čo skript vykonáva

1. Použije metódu PM7 (predvolene) a vytvorí mierne deformovanú počiatočnú geometriu etanolu.
2. Pripojí MOPAC kalkulátor k objektu ASE a optimalizuje geometriu algoritmom BFGS.
3. Vytvorí aj samostatný MOPAC vstupný súbor a spustí natívny program MOPAC priamo.
4. Načíta výslednú geometriu z výstupu MOPAC a porovná výsledky oboch postupov.
5. Vypíše dĺžky väzieb C–C, C–O a O–H, vybrané väzbové uhly, odchýlky a čas výpočtu.

## Predpoklady

- Linux,
- aktívne Python/Conda prostredie s ASE,
- nainštalovaný MOPAC (skript predpokladá verziu 23.x alebo novšiu),
- príkaz `mopac` dostupný v premennej `PATH`.

## Spustenie

Základný test s metódou PM7:

```bash
python kontrola_mopac.py
```

Dostupné argumenty:

```bash
python kontrola_mopac.py --method PM6
python kontrola_mopac.py --fmax 0.005
python kontrola_mopac.py --debug
```

Podporované hodnoty argumentu `--method` sú `PM7`, `PM6`, `AM1`, `RM1`, `MNDO`, `MNDO-d` a `PM3`. Predvolená hodnota je PM7; predvolené konvergenčné kritérium BFGS je `fmax=0.01 eV/Å`.

Uloženie výpisu:

```bash
python kontrola_mopac.py > kontrola_mopac.py_logfile
```

## Výstupy a interpretácia

Skript vytvára pracovné vstupné a výstupné súbory pre ASE aj natívny beh MOPAC (vrátane súborov `.mop` a `.arc`). Porovnanie slúži na overenie, že obe cesty výpočtu fungujú a poskytujú porovnateľnú optimalizovanú geometriu. Referenčné geometrické parametre sú uvedené v hlavičke skriptu.

## Úloha

1. Spustite test s predvolenou metódou PM7.
2. Zaznamenajte čas výpočtu a výsledné dĺžky väzieb a uhly.
3. Spustite test s inou podporovanou metódou, napríklad PM6, a porovnajte výsledky.
4. Overte, či sú výsledky optimalizácie cez ASE a priameho behu MOPAC konzistentné.

**Pozor:** Skript používa počet dostupných CPU jadier na nastavenie počtu vlákien. Čas výpočtu preto závisí od hardvéru a konfigurácie systému.