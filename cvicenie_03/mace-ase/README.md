# Dielsova–Alderova reakcia s potenciálom MACE-OFF23 a ASE

Cvičenie počíta reakčnú entalpiu cykloadície [4+2] v plynnej fáze pomocou strojovo učeného medziatómového potenciálu **MACE-OFF23** a knižnice **ASE (Atomic Simulation Environment)**:

$$
\mathrm{C_4H_6\,(1{,}3\text{-butadién}) + C_2H_4\,(etén) \longrightarrow C_6H_{10}\,(cyklohexén)}
$$

## Súbory

| Súbor | Obsah |
|---|---|
| `diels-alder-mace.py` | výpočtový skript |
| `diels-alder-mace.py_logfileSAVED` | uložený výstup na porovnanie |

## Inštalácia a spustenie

Odporúča sa samostatné prostredie conda (v Linuxe alebo vo WSL2):

```bash
conda create -n molmod python=3.12
conda activate molmod
python -m pip install ase mace-torch
python diels-alder-mace.py
```

Výstup možno zároveň sledovať aj uložiť:

```bash
python diels-alder-mace.py 2>&1 | tee diels-alder-mace.log
```

Poznámky:

- Pri prvom spustení sa stiahne model (približne 17,5 MB), preto je potrebné pripojenie na internet.
- Model sa šíri pod licenciou **ASL (Academic Software License)**, ktorá nedovoľuje komerčné použitie.
- GPU nie je potrebné. Ak je dostupná CUDA, skript ju použije automaticky.
- Varovania `UserWarning` a `FutureWarning` v uloženom výstupe neprerušili výpočet.
- Uložený výpočet na procesore AMD Phenom II X6 trval **273,9 s (asi 4,5 minúty)**.

## Čo skript robí

1. **Načíta model** MACE-OFF23 (`medium`) v dvojitej presnosti (`float64`).
2. **Pripraví štruktúry.** Butadién a etén pochádzajú z databázy molekúl v ASE. Ak v nej cyklohexén nie je, použijú sa súradnice polostoličkovej konformácie zapísané v skripte.
3. **Optimalizuje geometriu** algoritmom BFGS, kým najväčšia sila na atóm neklesne pod 0,001 eV/Å.
4. **Vypočíta harmonické vibrácie** metódou konečných diferencií (posun 0,01 Å) a energiu nulových kmitov (ZPE).
5. **Určí entalpiu pri 298,15 K** triedou `IdealGasThermo` (ideálny plyn, tuhý rotor, harmonický oscilátor).
6. **Zostaví energetiku reakcie** ako rozdiel medzi produktom a reaktantmi a vypíše celkový čas výpočtu.

$$
\Delta_r H_{298} = H_{298}(\mathrm{C_6H_{10}}) - H_{298}(\mathrm{C_4H_6}) - H_{298}(\mathrm{C_2H_4})
$$

## Výsledky

| Veličina | Hodnota (kJ/mol) |
|---|---|
| Elektrónová energia, ΔE<sub>el</sub> | −192,17 |
| Príspevok nulových kmitov, ΔZPE | +26,97 |
| Reakčná energia pri 0 K, ΔE<sub>0K</sub> | −165,20 |
| Tepelný príspevok (0 → 298,15 K) | −8,15 |
| **Reakčná entalpia, Δ<sub>r</sub>H(298,15 K)** | **−173,35** |
| Experimentálna referencia (NIST) | −166,70 |

Vypočítaná reakcia je o **6,65 kJ/mol (0,069 eV)** exotermickejšia než experimentálna hodnota.

## Fyzikálna interpretácia

### Premena väzieb π na väzby σ

Pri reakcii zjednodušene zanikajú dve väzby π a vznikajú dve nové väzby σ C–C (zvyšná dvojitá väzba sa presunie do novej polohy). Väzby σ sú pevnejšie, preto je reakcia výrazne exotermická. Hodnota ΔE<sub>el</sub> zahŕňa aj stratu konjugácie butadiénu a vlastnosti vzniknutého šesťčlánkového kruhu.

### Energia nulových kmitov

Reaktanty majú spolu 36 vibračných módov a 12 translačných a rotačných stupňov voľnosti. Produkt má 42 vibračných módov a 6 translačných a rotačných. Šesť voľných pohybov sa teda zmení na vibrácie, čo zvyšuje ZPE o 26,97 kJ/mol.

### Tepelný príspevok

Každá nelineárna molekula ideálneho plynu nesie v translácii, rotácii a člene *pV* entalpiu 4*RT*. Z dvoch molekúl vznikne jedna, takže sa stratí 4*RT* ≈ 9,9 kJ/mol. Vibračné príspevky túto stratu čiastočne kompenzujú (približne +1,8 kJ/mol), výsledok je −8,15 kJ/mol.

### Dĺžky väzieb C=C

| Molekula | MACE-OFF23 (Å) | Experiment (Å) |
|---|---|---|
| 1,3-butadién | 1,3278 | 1,341 |
| cyklohexén | 1,3268 | 1,335 |
| etén | 1,3222 | 1,339 |

Predĺženie väzby v butadiéne oproti eténu zodpovedá konjugácii. Rozdiel medzi butadiénom a cyklohexénom (0,001 Å) je však príliš malý na závery. Poradie eténu a cyklohexénu sa navyše nezhoduje s uvedenými experimentálnymi hodnotami. Experimentálne a vypočítané rovnovážne dĺžky nie sú definované úplne rovnako.

## Prečo je MACE-OFF23 vhodný a kde má hranice

- Všetky tri molekuly sú neutrálne organické systémy s uzavretou elektrónovou vrstvou, na aké je model určený.
- Referenčné údaje modelu boli vypočítané na úrovni **ωB97M-D3(BJ)/def2-TZVPPD** (najmä súbor SPICE).
- Skript porovnáva iba minimá energie. **Nehľadá tranzitný stav**, takže nehovorí nič o aktivačnej energii ani o mechanizme reakcie.
- Zhoda pre jednu reakciu nezaručuje rovnakú presnosť pre iné systémy.
- Harmonické priblíženie je menej presné pre mäkké módy, napríklad deformácie kruhu. Skript zároveň neuvažuje ďalšie konforméry (napríklad *s-cis* butadién).

## Zadanie

Upravte skript s pomocou nástrojov AI tak, aby ukladal:

- skonvergované štruktúry všetkých troch molekúl do súborov (napríklad `.xyz`),
- trajektórie optimalizácie geometrie do súborov `.traj`.

Výsledné súbory zobrazte príkazom `ase gui` a overte, že sa energia počas optimalizácie ustálila.
