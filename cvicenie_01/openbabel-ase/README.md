# Test Open Babel – ASE

Skript `kontrola_openbabel_ase.py` overuje použitie silových polí programu **Open Babel** ako kalkulátorov v knižnici **ASE**. Testovacím systémom je molekula vody H₂O.

## Čo skript vykonáva

- vypíše verzie Pythonu, ASE a Open Babel,
- zisťuje dostupnosť silových polí UFF, MMFF94, MMFF94s, GAFF a Ghemical,
- pre každé dostupné silové pole vykoná optimalizáciu geometrie cez ASE (BFGS),
- vykoná aj optimalizáciu priamo cez Open Babel a porovná obe geometrie,
- vypíše energie, dĺžky väzieb O–H, uhol H–O–H a RMSD voči referenčnej geometrii,
- uloží logy a trajektórie do adresára `openbabel_ase_output/`.

Ak je nainštalovaný aj MACE, možno voliteľne pridať porovnanie s MACE-MP-0.

## Predpoklady

- Linux,
- Python prostredie s ASE, NumPy a Python bindings Open Babel,
- odporúčaná verzia Open Babel je 3.2.0 alebo novšia,
- príkaz `obabel` je potrebný pre doplnkovú kontrolu verzie; hlavná práca so silovými poľami využíva Python bindings.

## Spustenie

Základný test:

```bash
python kontrola_openbabel_ase.py
```

Dostupné voliteľné argumenty:

```bash
python kontrola_openbabel_ase.py --debug
python kontrola_openbabel_ase.py --output kontrola.txt
python kontrola_openbabel_ase.py --json vysledky.json
python kontrola_openbabel_ase.py --mace
python kontrola_openbabel_ase.py --check-version
```

Argumenty možno kombinovať. Napríklad:

```bash
python kontrola_openbabel_ase.py --debug --output kontrola.txt --json vysledky.json --mace --check-version
```

Uloženie štandardného výpisu:

```bash
python kontrola_openbabel_ase.py > kontrola_openbabel_ase.py_logfile
```

## Výstupy a interpretácia

V adresári `openbabel_ase_output/` sa ukladajú logy a trajektórie optimalizácie pre dostupné silové polia. Silové pole, ktoré Open Babel neposkytuje, sa označí ako nedostupné a preskočí sa. Pri zapnutí `--mace` sa porovnanie s MACE vykoná len vtedy, ak sa MACE podarí načítať.

## Úloha

1. Spustite základný test a zistite, ktoré silové polia sú dostupné.
2. Porovnajte optimalizované geometrie získané cez ASE a priamo cez Open Babel.
3. Zaznamenajte dĺžky väzieb O–H, uhol H–O–H a príslušné odchýlky.
4. Ak máte nainštalovaný MACE, zopakujte test s argumentom `--mace`.
5. Stručne zhodnoťte rozdiely medzi použitými silovými poľami.

**Poznámka:** Nie všetky silové polia musia byť dostupné v každej zostave Open Babel. Ich neprítomnosť skript oznámi a pokračuje s dostupnými možnosťami.