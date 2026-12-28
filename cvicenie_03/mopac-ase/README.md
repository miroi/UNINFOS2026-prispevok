# Dielsova–Alderova reakcia: semiempirický výpočet v programe MOPAC s ASE

Cvičenie počíta štandardnú reakčnú entalpiu cykloadície [4+2] v plynnej fáze semiempirickou metódou **PM7** v programe **MOPAC**, ktorý riadime z knižnice **ASE (Atomic Simulation Environment)**:

$$
\mathrm{C_4H_6\,(1{,}3\text{-butadién}) + C_2H_4\,(etén) \longrightarrow C_6H_{10}\,(cyklohexén)}
$$

## Ciele cvičenia

Po absolvovaní by ste mali vedieť:

- prepojiť ASE s externým kvantovochemickým programom,
- optimalizovať geometriu molekuly a uložiť priebeh optimalizácie,
- vypočítať reakčnú entalpiu zo zlučovacích entalpií,
- porovnať výsledky s experimentom a kriticky posúdiť chyby.

## Súbory

| Súbor alebo adresár | Obsah |
|---|---|
| `diels-alder-mopac.py` | výpočtový skript |
| `diels-alder-mopac.py_logfileSAVED` | uložený výstup na porovnanie |
| `geometries_saved/` | uložené konečné geometrie (`.xyz`) a trajektórie (`.traj`, `.xyz`) |

## Teoretický základ

MOPAC používa semiempirické hamiltoniány typu NDDO. Pracuje s minimálnou bázou valenčných orbitálov, časť integrálov zanedbáva a ďalšie nahrádza parametrami. Preto je veľmi rýchly.

Hodnota `FINAL HEAT OF FORMATION` je priamo odhad zlučovacej entalpie Δ<sub>f</sub>H pri 298,15 K. Parametre metódy sú nastavené tak, aby ju reprodukovala. Netreba teda osobitne počítať vibrácie ani pripočítavať energiu nulových kmitov.

$$
\Delta_r H = \Delta_f H(\mathrm{C_6H_{10}}) - \Delta_f H(\mathrm{C_4H_6}) - \Delta_f H(\mathrm{C_2H_4})
$$

## Inštalácia a spustenie

V Linuxe alebo vo WSL2:

```bash
conda create -n mopac-ase -c conda-forge python=3.12 ase mopac
conda activate mopac-ase
python diels-alder-mopac.py 2>&1 | tee diels-alder-mopac.log
```

Príkaz `mopac` musí byť dostupný v `PATH` (overenie: `which mopac`).

> **Pozor:** skript na konci zmaže všetky súbory `.mop`, `.out`, `.arc` a `.aux` v aktuálnom adresári. Nespúšťajte ho tam, kde máte vlastné súbory s týmito príponami.

## Čo skript robí

1. **Pripraví štruktúry.** Butadién a etén pochádzajú z databázy molekúl v ASE. Ak v nej cyklohexén nie je, použijú sa súradnice zapísané v skripte.
2. **Nastaví kalkulátor** s kľúčovými slovami `1SCF GRADIENTS PRECISE`. MOPAC vypočíta energiu a sily pre danú geometriu.
3. **Optimalizuje geometriu** algoritmom BFGS z ASE, kým najväčšia sila na atóm neklesne pod 0,001 eV/Å.
4. **Uloží výsledky** do adresára `geometries/`: trajektórie a konečné geometrie.
5. **Vypíše** dĺžky väzieb C=C, zlučovacie entalpie, reakčnú entalpiu a čas výpočtu.

## Výsledky (PM7)

### Zlučovacie entalpie (kJ/mol)

| Molekula | PM7 | Experiment | Odchýlka |
|---|---|---|---|
| 1,3-butadién | +113,67 | +110,00 | +3,67 |
| etén | +57,97 | +52,40 | +5,57 |
| cyklohexén | −14,06 | −4,30 | −9,76 |
| **Δ<sub>r</sub>H** | **−185,70** | **−166,70** | **−19,00** |

### Dĺžky väzieb C=C (Å)

| Molekula | PM7 | Experiment |
|---|---|---|
| 1,3-butadién | 1,3362 | 1,341 |
| etén | 1,3298 | 1,339 |
| cyklohexén | 1,3363 | 1,335 |

## Interpretácia

Jednotlivé zlučovacie entalpie sa od experimentu líšia o 4 až 10 kJ/mol. V reakčnej entalpii sa však chyby **nevykompenzujú, ale sčítajú**: reaktanty sú spolu o 9,24 kJ/mol príliš vysoko a produkt o 9,76 kJ/mol príliš nízko. Výsledná reakcia je preto o 19 kJ/mol exotermickejšia než v experimente.

Dobrá zhoda geometrie (odchýlky do 0,01 Å) teda ešte nezaručuje rovnako presnú energetiku.

## Porovnanie s MACE-OFF23

Rovnaká reakcia sa počíta aj v susednom adresári [`../mace-ase`](../mace-ase). Časy pochádzajú z uložených výstupov na procesore AMD Phenom II X6.

| Metóda | Δ<sub>r</sub>H (kJ/mol) | Odchýlka od experimentu | Čas |
|---|---|---|---|
| MOPAC PM7 | −185,70 | −19,00 | 6,0 s |
| MACE-OFF23 (medium) | −173,35 | −6,65 | 273,9 s |

Časy nie sú priamym porovnaním samotných metód: skript pre MACE navyše počíta vibrácie. Jedna reakcia tiež nestačí na všeobecné hodnotenie presnosti.

## Prezeranie geometrií

```bash
ase gui geometries/C6H10_opt.traj
ase gui geometries/C6H10_final.xyz
```

## Zadanie

Pomocou nástrojov AI upravte skript tak, aby použil aj ďalšie semiempirické hamiltoniány programu MOPAC (napríklad AM1, PM3, RM1 a PM6). Výsledky dajte spracovať do prehľadnej tabuľky.

- Geometriu optimalizujte osobitne pre každú metódu.
- Súbory pre jednotlivé metódy pomenujte tak, aby sa neprepísali.
- V tabuľke uveďte Δ<sub>f</sub>H všetkých molekúl, Δ<sub>r</sub>H a odchýlku od experimentu.
