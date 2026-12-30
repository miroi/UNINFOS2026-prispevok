# Polarizovateľnosť H₂ pomocou MACE-MDP a ASE

Tento adresár obsahuje výpočet statickej elektrickej dipólovej polarizovateľnosti molekuly H₂ pomocou modelu MACE-MDP cez rozhranie knižnice Atomic Simulation Environment (ASE).

## Súbory

- [polarizabilita_h2_mace.py](polarizabilita_h2_mace.py) – hlavný Python skript. Vytvorí molekulu H₂ pomocou ASE, načíta kalkulátor MACE-MDP, vyžiada tenzor polarizovateľnosti a prevedie ho na Å³.
- `polarizabilita_h2_mace.py_logfileSAVED` – uložený pomocný/logovací súbor súvisiaci so skriptom.

## Spustenie

Skript sa spúšťa z tohto adresára:

```bash
python polarizabilita_h2_mace.py
```

Vyžaduje Python, NumPy, ASE a balík `mace-torch` s podporou MACE-MDP. Skript používa predvolene CPU a typ `float64`; kalkulátor sa inicializuje cez `mace_mdp`.

## Čo skript počíta

Geometria H₂ sa vytvorí volaním `ase.build.molecule("H2")`; v tomto skripte sa geometria neoptimalizuje. Z kalkulátora sa získa tenzor polarizovateľnosti, numericky sa symetrizuje a prevedie z jednotiek e·Å²/V na polarizovateľnostný objem v Å³. Vlastné čísla tenzora určujú dve kolmé a jednu rovnobežnú zložku. Skript vypíše strednú polarizovateľnosť, obe zložky a anizotropiu.

## Výstupy

Po úspešnom výpočte vznikne adresár `mace_h2_polar/` s textovým súhrnom `h2_polarizability.summary.txt` a strojovo čitateľným súborom `h2_polarizability.json`.

## Upozornenie k interpretácii

MACE-MDP je model určený predovšetkým pre organické systémy; H₂ je preto netypický systém pre tento model. Výsledok treba interpretovať s ohľadom na rozsah a tréningovú doménu modelu. Referenčné experimentálne údaje a ich zdroje sú uvedené priamo v skripte.
