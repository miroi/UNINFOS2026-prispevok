# Spaľovanie metánu: Open Babel a ASE

Tento príklad demonštruje prepojenie **Open Babel** a **ASE (Atomic Simulation Environment)** pri práci s molekulovými štruktúrami a klasickými silovými poľami.

## Spustenie

V prostredí Pythonu musia byť dostupné ASE a väzby Open Babel pre Python (Pybel alebo príslušné rozhranie použité v skripte). Potrebná je aj inštalácia Open Babel.

Skript spustite z adresára `openbabel-ase`:

```bash
python metan-spalovanie-openbabel.py
```

Výstup možno presmerovať do súboru:

```bash
python metan-spalovanie-openbabel.py > metan-spalovanie-openbabel.log 2>&1
```

Skript skúša viacero silových polí dostupných v Open Babel, napríklad MMFF94, MMFF94s, GAFF, UFF a Ghemical. Dostupnosť a podpora konkrétneho poľa závisí od zostavenia Open Babel.

## Čo je cieľom príkladu?

Na molekulách \(\mathrm{CH_4}\), \(\mathrm{O_2}\), \(\mathrm{CO_2}\) a \(\mathrm{H_2O}\) sa demonštruje:

- optimalizácia geometrie molekúl,
- výpočet energií a gradientov,
- prevod jednotiek medzi Open Babel a ASE,
- odhad vibračných frekvencií z numerického Hessovho maticového výpočtu,
- export výsledkov do súboru CSV.

## Dôležité obmedzenia klasických silových polí

Klasické silové polia sú parametrizované modely molekulových energií. Nie sú všeobecne určené na výpočet reakcií, pri ktorých sa väzby štiepia a vytvárajú. Navyše energia vypočítaná jedným silovým poľom pre jednu molekulu nemusí byť priamo porovnateľná s energiou inej molekuly alebo s výsledkom iného silového poľa.

Preto ani v prípade, že optimalizácia geometrie a vibračná analýza prebehnú bez chyby, formálny súčet energií reaktantov a produktov **nie je spoľahlivou predikciou spaľovacej entalpie**. Veľké alebo dokonca kladné hodnoty reakčnej entalpie nie sú dôkazom exotermickej či endotermickej povahy skutočnej reakcie; ukazujú limity použitého modelu.

Osobitným problémom je molekula \(\mathrm{O_2}\), ktorej základný stav je otvorený tripletový stav. Bežné klasické silové pole spravidla neobsahuje explicitný opis elektronického spinu. Nastavenie spinovej degenerácie v následnom termochemickom spracovaní túto chýbajúcu fyziku nedoplní.

## Ako vyhodnotiť výsledky

1. Porovnajte optimalizované dĺžky väzieb a uhly s referenčnými hodnotami.
2. Skontrolujte, či výpočet poskytol fyzikálne vierohodné vibračné frekvencie.
3. Porovnajte výsledky jednotlivých silových polí, ale nezamieňajte ich energie medzi sebou.
4. Vysvetlite, prečo úspešná optimalizácia molekúl ešte neznamená, že možno vypočítať reakčnú entalpiu spaľovania.

Referenčná experimentálna spaľovacia entalpia metánu pri 298,15 K a vzniku vodnej pary je **−802,3 kJ·mol⁻¹**. V tomto príklade slúži ako kontext na diskusiu, nie ako hodnota, ktorú by klasické silové polia Open Babel mali spoľahlivo reprodukovať.

Na kvantitatívne termochemické porovnanie použite vhodnú kvantovochemickú metódu, napríklad DFT alebo semiempirický Hamiltonián, ktorý konzistentne opisuje všetky molekuly vrátane tripletového kyslíka.
