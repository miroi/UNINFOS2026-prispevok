# Cvičenie 03 – Dielsova–Alderova reakcia: výpočet reakčnej entalpie

Cieľom cvičenia je vypočítať a porovnať štandardnú reakčnú entalpiu Dielsovej–Alderovej cykloadície [4+2] v plynnej fáze. Ako modelový príklad sa uvažuje reakcia 1,3-butadiénu s eténom, pri ktorej vzniká cyklohexén:

$$
\mathrm{C_4H_6\,(1{,}3\text{-butadién}) + C_2H_4\,(etén) \longrightarrow C_6H_{10}\,(cyklohexén)}
$$

Výpočty využívajú dve odlišné stratégie: strojovo učený medziatómový potenciál **MACE-OFF23** v kombinácii s knižnicou **ASE (Atomic Simulation Environment)** a semiempirickú kvantovochemickú metódu **PM7** v programe **MOPAC**, takisto riadenom prostredníctvom ASE. Výsledky sa porovnávajú s experimentálnou referenčnou hodnotou reakčnej entalpie pri 298,15 K.

## Ciele cvičenia

Po absolvovaní cvičenia by ste mali vedieť:

- pripraviť molekulové štruktúry a optimalizovať ich geometriu pomocou ASE,
- použiť ASE ako jednotné rozhranie pre rôzne výpočtové metódy,
- určiť reakčnú entalpiu z energií alebo zlučovacích entalpií reaktantov a produktu,
- rozlíšiť elektronickú energiu, energiu nulových kmitov (ZPE) a tepelné príspevky,
- porovnať vypočítané geometrické a termochemické veličiny s experimentom,
- interpretovať odchýlky a posúdiť, čo možno vyvodiť z jedného modelového príkladu.

## Chemická reakcia a experimentálna referencia

Dielsova–Alderova reakcia je pericyklická cykloadícia, pri ktorej konjugovaný dién reaguje s alkénom (dienofilom). V modelovom prípade sa vytvoria dve nové väzby C–C a šesťčlánkový kruh; v produkte zostáva jedna dvojitá väzba.

Reakčnú entalpiu možno vyjadriť pomocou štandardných zlučovacích entalpií:

$$
\begin{aligned}
\Delta_{r} H^{\circ}(298{,}15\,\mathrm{K})
&= \Delta_{f} H^{\circ}(\mathrm{C}_{6}\mathrm{H}_{10})\\
&\quad- \Delta_{f} H^{\circ}(\mathrm{C}_{4}\mathrm{H}_{6})\\
&\quad- \Delta_{f} H^{\circ}(\mathrm{C}_{2}\mathrm{H}_{4})
\end{aligned}
$$

Použitá experimentálna referencia pre plynnú fázu pri 298,15 K je **−166,70 kJ/mol**. Záporné znamienko znamená, že reakcia je exotermická – entalpia produktu je nižšia než súčet entalpií reaktantov.

## Výsledky výpočtov a porovnanie s experimentom

V repozitári sú uložené výstupy výpočtov MACE-OFF23 a MOPAC PM7. Súhrnné hodnoty sú uvedené v tabuľke.

| Metóda | Vypočítaná ΔᵣH (kJ/mol) | Experiment (kJ/mol) | Odchýlka (kJ/mol) | Absolútna chyba (%) |
|---|---:|---:|---:|---:|
| MACE-OFF23 (medium) | −173,35 | −166,70 | −6,65 | 3,99 |
| MOPAC PM7 | −185,70 | −166,70 | −19,00 | 11,40 |

Odchýlka je definovaná ako vypočítaná hodnota mínus experimentálna hodnota. Záporná odchýlka preto znamená, že výpočet predpovedá príliš exotermickú reakciu.

### MACE-OFF23

MACE-OFF23 poskytol reakčnú entalpiu **−173,35 kJ/mol**. Výsledok je o **6,65 kJ/mol** (približne **4,0 %**) exotermickejší než experimentálna referencia.

Energetický rozklad podľa uloženého výstupu:

| Príspevok | Hodnota (kJ/mol) |
|---|---:|
| Elektronická reakčná energia, ΔE_el | −192,17 |
| Zmena energie nulových kmitov, ΔZPE | +26,97 |
| Reakčná energia po započítaní ZPE, ΔE_0K | −165,20 |
| Tepelný príspevok medzi 0 a 298,15 K | −8,15 |
| **Reakčná entalpia pri 298,15 K** | **−173,35** |

Samotná elektronická energia predpovedá výrazne exotermickú reakciu. Kladná zmena ZPE reakciu čiastočne energeticky kompenzuje, zatiaľ čo tepelný príspevok výslednú entalpiu opäť posúva k zápornejším hodnotám. Preto nie je vhodné porovnávať experimentálnu entalpiu pri 298,15 K priamo iba s elektronickou energiou.

Optimalizované dĺžky väzieb C=C:

| Molekula | MACE-OFF23 (Å) | Experiment (Å) |
|---|---:|---:|
| 1,3-butadién | 1,3278 | 1,341 |
| etén | 1,3222 | 1,339 |
| cyklohexén | 1,3268 | 1,335 |

Všetky tri vypočítané hodnoty sú kratšie než uvedené experimentálne hodnoty. Rozdiely sú približne 0,008–0,017 Å. Dobrá zhoda geometrie je užitočná, sama osebe však nezaručuje rovnakú presnosť reakčnej entalpie.

### MOPAC PM7

Semiempirická metóda PM7 poskytla reakčnú entalpiu **−185,70 kJ/mol**, teda hodnotu o **19,00 kJ/mol** (približne **11,4 %**) exotermickejšiu než experiment.

| Molekula | PM7 Δ_fH (kJ/mol) | Experiment Δ_fH (kJ/mol) | Odchýlka (kJ/mol) |
|---|---:|---:|---:|
| 1,3-butadién | +113,67 | +110,00 | +3,67 |
| etén | +57,97 | +52,40 | +5,57 |
| cyklohexén | −14,06 | −4,30 | −9,76 |
| **Reakčná entalpia** | **−185,70** | **−166,70** | **−19,00** |

V PM7 sú zlučovacie entalpie oboch reaktantov nadhodnotené, zatiaľ čo zlučovacia entalpia produktu je príliš nízka (príliš záporná). Pri výpočte reakčnej entalpie sa tieto chyby v tomto prípade neskompenzujú, ale sčítajú: výsledná reakcia je preto príliš exotermická.

Optimalizované dĺžky väzieb C=C:

| Molekula | PM7 (Å) | Experiment (Å) |
|---|---:|---:|
| 1,3-butadién | 1,3362 | 1,341 |
| etén | 1,3298 | 1,339 |
| cyklohexén | 1,3363 | 1,335 |

Geometrické odchýlky sú malé – približne 0,001 až 0,009 Å. Napriek tomu je chyba reakčnej entalpie väčšia než pri MACE-OFF23. Tento príklad ukazuje, že dobrá geometria molekúl automaticky neznamená presnú termochémiu: energetické rozdiely medzi molekulami môžu byť citlivejšie na parametrizáciu použitej metódy.

## Spoločná interpretácia a porovnanie metód

Obe metódy správne predpovedajú exotermický charakter Dielsovej–Alderovej reakcie. MACE-OFF23 je v tomto konkrétnom príklade bližšie experimentu: jeho absolútna chyba je 6,65 kJ/mol, zatiaľ čo pri PM7 je 19,00 kJ/mol. Z jedinej reakcie však nemožno vyvodiť všeobecné poradie presnosti týchto metód pre iné molekuly alebo chemické reakcie.

Rozdiel je aj v spôsobe získania termochemických veličín:

- **MACE-OFF23:** skript počíta optimalizované štruktúry, harmonické vibrácie, ZPE a tepelné príspevky pomocou modelu ideálneho plynu v ASE.
- **MOPAC PM7:** používa sa hodnota FINAL HEAT OF FORMATION, ktorú MOPAC poskytuje ako odhad zlučovacieho tepla pri 298,15 K. Reakčná entalpia sa určí priamo z rozdielu zlučovacích entalpií produktu a reaktantov.

Časy uložených behov – približne **273,9 s pre MACE-OFF23** a **6,0 s pre PM7** – nie sú úplne priamym porovnaním rýchlosti samotných metód. Výpočet MACE navyše zahŕňa harmonické vibrácie a výpočet ZPE. Časy závisia aj od hardvéru a nastavenia výpočtu.

## Štruktúra adresárov

- [mace-ase/](mace-ase/) – výpočet pomocou potenciálu MACE-OFF23 a ASE; obsahuje skript, uložený výstup a samostatné vysvetlenie postupu.
- [mopac-ase/](mopac-ase/) – výpočet semiempirickou metódou PM7 v programe MOPAC cez ASE; obsahuje skript, uložený výstup, geometrie a samostatné vysvetlenie postupu.

Podrobnosti o inštalácii, spustení, optimalizácii geometrií a ukladaní trajektórií sú uvedené v README súboroch príslušných podadresárov.

## Rozširujúce zadania

1. **Porovnanie ďalších semiempirických metód:** upravte skript MOPAC tak, aby vykonal výpočty aj metódami AM1, PM3, RM1 a PM6. Pre každú metódu samostatne optimalizujte geometrie a porovnajte zlučovacie entalpie i reakčnú entalpiu s experimentom.
2. **Alternatívny výpočet:** vypočítajte reakčnú entalpiu pomocou PySCF alebo iného kvantovochemického programu. Uveďte použitú metódu, bázu a spôsob zahrnutia ZPE a tepelných korekcií.
3. **Nový dienofil:** vypočítajte Dielsovu–Alderovu reakciu 1,3-butadiénu s akrylonitrilom:

$$
\mathrm{C_4H_6\,(1{,}3\text{-butadién}) + C_3H_3N\,(akrylonitril) \longrightarrow C_7H_9N\,(4\text{-kyanocyklohexén})}
$$

Pre túto reakciu je v zadaní uvedená experimentálna referenčná reakčná entalpia **−170,1 kJ/mol** pri 298,15 K. Vypočítajte ju pomocou MACE-OFF23 a MOPAC a porovnajte s referenciou. Pri interpretácii diskutujte, ako substituent –CN môže ovplyvniť elektronickú štruktúru dienofilu a energetiku reakcie.

## Poznámky k interpretácii

Výsledky v tomto README sú prevzaté z uložených behov v repozitári. Experimentálne hodnoty slúžia ako referenčné údaje; pri reprodukovateľnom vedeckom použití treba overiť ich pôvod, skupenstvo, teplotu a konvenciu použitú v konkrétnom zdroji. Vypočítané hodnoty závisia od optimalizovanej konformácie, nastavenia modelu a aproximácií použitých pri termochemickom výpočte.
