# Výpočet spaľovacej entalpie metánu pomocou MOPAC a ASE

Tento príklad využíva program **MOPAC** na semiempirický kvantovochemický výpočet molekúl a knižnicu **ASE (Atomic Simulation Environment)** na prípravu štruktúr a spracovanie výpočtov.

## Spúšťanie

Najprv sa uistite, že máte nainštalovaný MOPAC a že je jeho spustiteľný súbor dostupný v systémovej premennej `PATH`. Potrebujete tiež Python a knižnicu ASE (a prípadné ďalšie balíky uvedené v skripte).

Z adresára `mopac-ase` spustite:

```bash
python metan-spalovanie-mopac.py
```

Ak chcete uložiť priebeh výpočtu do súboru:

```bash
python metan-spalovanie-mopac.py > metan-spalovanie-mopac.log 2>&1
```

## Prečo je pre kyslík dôležitý tripletový stav?

Základný elektronický stav molekuly kyslíka \(\mathrm{O_2}\) je **tripletový** (multiplicita 3). Výpočet, ktorý by kyslík nesprávne vynútil do uzavretého singletového stavu, by mohol viesť k nesprávnej energii a následne aj k nesprávnej reakčnej entalpii.

Vstup pre MOPAC preto používa nastavenie `TRIPLET UHF`. UHF (Unrestricted Hartree–Fock) umožňuje odlišné priestorové orbitály pre elektróny s opačným spinom a nastavenie tripletu zodpovedá požadovanej multiplicite. Pri interpretácii výsledku vždy skontrolujte, či MOPAC daný stav skutočne vypočítal a či výpočet konvergoval.

## Čo ovplyvňuje vypočítanú entalpiu?

Skript používa semiempirický Hamiltonián PM7. Výsledok závisí od parametrizácie metódy a od toho, ako opisuje jednotlivé molekuly. Pri reakcii sa energia kyslíka objavuje s koeficientom 2, preto sa aj systematická chyba jeho energie môže výrazne prejaviť v reakčnej entalpii.

Pri porovnávaní sledujte najmä:

- optimalizované dĺžky väzieb v \(\mathrm{CH_4}\), \(\mathrm{O_2}\), \(\mathrm{CO_2}\) a \(\mathrm{H_2O}\),
- použitý spinový stav a konvergenciu výpočtu pre \(\mathrm{O_2}\),
- elektronické energie a prípadné korekcie na ZPE a teplotu,
- výslednú reakčnú entalpiu a jej odchýlku od experimentálnej hodnoty.

Poznámka: prípadná korekcia energie dvojatómovej molekuly kyslíka musí byť jasne zdokumentovaná. Nezamieňajte surový výsledok metódy s empiricky korigovaným výsledkom.

## Rozširujúca úloha

Rozšírte skript tak, aby ste porovnali viacero semiempirických Hamiltoniánov, napríklad PM6 a AM1, ak ich vaša verzia MOPAC podporuje. Pre každý Hamiltonián zaznamenajte geometriu, konvergenciu, spinové nastavenie kyslíka a vypočítanú entalpiu.

Použite rovnakú stechiometriu:

\[
\mathrm{CH_4(g) + 2O_2(g) \longrightarrow CO_2(g) + 2H_2O(g)}
\]

a referenčnú hodnotu **−802,3 kJ·mol⁻¹** pri 298,15 K, keď voda zostáva v plynnej fáze. Výsledky porovnajte a vysvetlite, prečo rôzne parametrizácie môžu poskytovať odlišné hodnoty.
