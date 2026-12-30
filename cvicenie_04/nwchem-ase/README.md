# Polarizovateľnosť H₂ pomocou NWChem

Táto časť cvičenia porovnáva výpočet statickej elektrickej dipólovej polarizovateľnosti molekuly H₂ v programe NWChem. Používajú sa dve metódy lineárnej odozvy:

- **DFT** – funkcionál B3LYP a báza aug-cc-pVTZ.
- **CCSD** – metóda coupled cluster singles and doubles v module TCE a báza aug-cc-pVTZ.

## Štruktúra adresára

- [dft](dft/README.md) – DFT lineárna odozva a jej vstupné/výstupné súbory.
- [ccsd](ccsd/README.md) – TCE CCSD lineárna odozva.
  
Oba podadresáre obsahujú Python skript, podadresár `cisto_nwchem_vypocet` s priamymi vstupmi NWChem a uloženými výstupmi a vlastný README.

## Požiadavky

Na spustenie skriptov je potrebný NWChem dostupný ako príkaz `nwchem`, MPI launcher `mpirun` a Python s NumPy. Skripty vytvárajú vstupné súbory NWChem, spúšťajú výpočet cez `mpirun`, ukladajú textový výstup a parsujú z neho tenzor polarizovateľnosti a izotropnú hodnotu.

## Porovnanie statickej polarizovateľnosti s experimentom

Oba výpočty používajú geometriu H₂ s dĺžkou väzby 0,7428 Å (atómy sú umiestnené v bodoch z = ±0,3714 Å), bázu aug-cc-pVTZ a nulovú frekvenciu, teda statický limit. Referenčná experimentálna statická izotropná polarizovateľnosť je 5,31 a.u., čo zodpovedá približne 0,7870 Å³.

### Súhrn výsledkov

| Metóda | Vypočítaná α_iso (a.u.) | Vypočítaná α_iso (Å³) | Experiment (Å³) | Rozdiel (Å³) | Odchýlka |
|---|---:|---:|---:|---:|---:|
| DFT (B3LYP/aug-cc-pVTZ) | 5,5456 | 0,8218 | 0,7870 | +0,0348 | +4,4 % |
| TCE CCSD/aug-cc-pVTZ | 5,2184 | 0,7733 | 0,7870 | −0,0137 | −1,7 % |

### DFT: anizotropia polarizovateľnosti

DFT výstup obsahuje celý tenzor polarizovateľnosti. Keďže os väzby H–H je orientovaná pozdĺž osi z, zložka α_zz predstavuje polarizovateľnosť rovnobežnú s väzbou a α_xx = α_yy zložky kolmé na väzbu.

| Zložka | Hodnota (a.u.) | Hodnota (Å³) |
|---|---:|---:|
| α_xx (kolmá) | 4,9150 | 0,7283 |
| α_yy (kolmá) | 4,9150 | 0,7283 |
| α_zz (rovnobežná) | 6,8069 | 1,0087 |
| Izotropný priemer | 5,5456 | 0,8218 |

Anizotropia definovaná ako α_zz − α_xx je 1,8919 a.u., teda približne 0,2804 Å³. Polarizovateľnosť molekuly H₂ je preto väčšia pozdĺž väzbovej osi než v kolmom smere.

### CCSD: dostupnosť tenzora

Uložený výstup TCE CCSD poskytuje izotropnú hodnotu 5,2184 a.u. (0,7733 Å³), ale použitý parser nedokázal z neho načítať celý tenzor. Preto tu uvádzame iba izotropnú polarizovateľnosť a nevyvodzujeme z tohto logu anizotropiu. CCSD výsledok je v porovnaní s referenčnou statickou hodnotou nižší o 1,7 %.

### Interpretácia

V tomto konkrétnom výpočte je CCSD izotropná polarizovateľnosť bližšie k experimentálnej statickej hodnote než DFT/B3LYP. DFT nadhodnocuje referenčnú hodnotu približne o 4,4 %, zatiaľ čo CCSD ju podhodnocuje približne o 1,7 %. Ide o porovnanie výsledkov pri zvolenej geometrii a báze aug-cc-pVTZ; rozdiely nemožno automaticky zovšeobecniť na iné bázy alebo molekuly.

Pre orientáciu možno uviesť aj experimentálnu optickú polarizovateľnosť pri vlnovej dĺžke 632,8 nm, približne 0,8190 Å³. Táto hodnota je dynamická (frekvenčne závislá), a preto sa nemá priamo zamieňať so statickými výpočtami pri nulovej frekvencii. Zhoda DFT výsledku s touto optickou hodnotou by bola náhodným porovnaním dvoch odlišných fyzikálnych veličín.

### Experimentálne zdroje

- [NIST Computational Chemistry Comparison and Benchmark Database (CCCBDB) – H₂, experimentálne vlastnosti](https://cccbdb.nist.gov/exp2x.asp?casno=1333740).
- Olney a kol., *Chemical Physics* **223** (1997), 59 – referenčná statická polarizovateľnosť.
- Bridge a Buckingham, *Proceedings of the Royal Society A* **295** (1966), 334; Victor a Dalgarno, *Journal of Chemical Physics* **50** (1969), 2535 – optické polarizovateľnosti a anizotropia.
