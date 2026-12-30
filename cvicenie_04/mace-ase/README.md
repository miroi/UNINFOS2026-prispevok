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

## Porovnanie s experimentálnou polarizovateľnosťou

Zo záznamu výpočtu `polarizabilita_h2_mace.py_logfileSAVED` vyplýva, že MACE-MDP predpovedá pre molekulu H₂ izotropnú (strednú) **statickú polarizovateľnosť 1,0194 Å³**. Referenčná experimentálna statická hodnota podľa NIST CCCBDB (Olney a kol., *Chemical Physics* **223** (1997), 59) je **0,7870 Å³**.

| Veličina | MACE-MDP | Experiment | Rozdiel |
|---|---:|---:|---:|
| Stredná statická polarizovateľnosť ⟨α⟩ (Å³) | 1,0194 | 0,7870 | +0,2324 (+29,5 %) |

Model teda experimentálnu statickú polarizovateľnosť nadhodnocuje približne o 29,5 %. Vypočítané zložky tenzora sú α∥ = 1,2566 Å³ a α⊥ = 0,9008 Å³; z nich vychádza anizotropia Δα = 0,3557 Å³.

Pre orientáciu je v logu uvedená aj optická experimentálna hodnota pri vlnovej dĺžke 632,8 nm: ⟨α⟩ = 0,8190 Å³. Voči nej je statický výsledok modelu vyšší o 0,2004 Å³ (24,5 %). Toto porovnanie však nie je priamym testom presnosti, pretože optická hodnota je dynamická (závislá od frekvencie), zatiaľ čo MACE-MDP tu poskytuje statickú polarizovateľnosť.

**Záver:** MACE-MDP zachytáva polarizovateľnosť H₂ v správnom ráde veľkosti, ale v tomto výpočte ju systematicky nadhodnocuje. Výsledok treba interpretovať opatrne: H₂ je mimo typickej domény modelu MACE-MDP, ktorý je určený predovšetkým na organické systémy.

Zdroj statickej experimentálnej hodnoty: [NIST CCCBDB – H₂](https://cccbdb.nist.gov/exp2x.asp?casno=1333740); Olney a kol., *Chemical Physics* **223** (1997), 59. Optické údaje: Bridge a Buckingham, *Proceedings of the Royal Society A* **295** (1966), 334; Victor a Dalgarno, *Journal of Chemical Physics* **50** (1969), 2535.
