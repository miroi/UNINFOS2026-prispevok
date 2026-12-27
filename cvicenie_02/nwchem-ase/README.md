# Výpočet spaľovacej entalpie metánu pomocou NWChem a ASE

Príklad využíva **NWChem** na kvantovochemické výpočty a **ASE (Atomic Simulation Environment)** na prípravu a spracovanie molekulových štruktúr. Použitá výpočtová úroveň je DFT s funkcionálom **B3LYP** a bázovou sadou **6-311++G****.

## Spustenie

Uistite sa, že máte nainštalovaný NWChem a že ho možno spustiť z príkazového riadka. Potrebujete tiež Python, ASE a prípadné ďalšie závislosti skriptu.

V adresári `nwchem-ase` spustite:

```bash
python metan-spalovanie-nwchem.py
```

Priebeh výpočtu môžete uložiť:

```bash
python metan-spalovanie-nwchem.py > metan-spalovanie-nwchem.log 2>&1
```

## Použitá metóda a výsledok

DFT (teória funkcionálu hustoty) umožňuje opísať elektronickú štruktúru jednotlivých molekúl. V tomto príklade sa počíta metán, kyslík, oxid uhličitý a voda v plynnej fáze. Pre molekulu \(\mathrm{O_2}\) je nevyhnutné použiť jej základný **tripletový stav**; nesprávna multiplicita by viedla k nekonzistentnému porovnaniu energií.

V zaznamenanom behu s metódou B3LYP/6-311++G** bola uvedená reakčná entalpia:

**ΔᶜH°(298 K) = −750,51 kJ·mol⁻¹.**

Experimentálna hodnota pri vzniku vodnej pary je približne **−802,30 kJ·mol⁻¹**. Uvedený výpočet teda poskytol menej exotermický výsledok. Ide o konkrétny výsledok daného nastavenia, nie o všeobecnú hodnotu, ktorú musí každá implementácia B3LYP reprodukovať.

## Kontrola geometrie a fyzikálna interpretácia

V zaznamenanom výpočte boli uvedené približné rovnovážne dĺžky väzieb:

| Väzba | Vypočítaná dĺžka (Å) | Orientačná experimentálna hodnota (Å) |
|---|---:|---:|
| O=O v tripletovom O₂ | 1,2062 | 1,208 |
| C=O v CO₂ | 1,1608 | 1,160 |
| C–H v CH₄ | 1,0908 | približne 1,09 |
| O–H v H₂O | 0,9621 | približne 0,96 |

Dobrá zhoda geometrie sama osebe nezaručuje rovnako dobrú reakčnú entalpiu. Reakčná entalpia je rozdiel energií produktov a reaktantov; systematické chyby sa preto nemusia navzájom vyrušiť. Dôležitý je opis otvoreného tripletového kyslíka, elektronickej korelácie, použitá bázová sada a termochemické korekcie.

Pri interpretácii skontrolujte, či výsledok zahŕňa nulovú vibračnú energiu (ZPE), tepelné korekcie na 298,15 K a správne štandardné stavy. Porovnávajte iba hodnoty vypočítané s rovnakou konvenciou pre vodu v plynnej fáze.

## Rozširujúca úloha

Vyskúšajte iné kombinácie funkcionálov a bázových sád. Môžete porovnať napríklad viacero hybridných alebo meta-GGA funkcionálov a vhodné bázové sady; podľa možností programu pridajte aj disperznú korekciu.

Pre každú kombináciu zaznamenajte:

1. použitý funkcionál a bázu,
2. spinovú multiplicitu každej molekuly,
3. konvergenciu optimalizácie a vibračného výpočtu,
4. príspevky ZPE a tepelné korekcie,
5. výslednú reakčnú entalpiu a odchýlku od −802,3 kJ·mol⁻¹.

Pri použití AI si overte navrhnuté vstupné kľúčové slová v dokumentácii NWChem a zachovajte reprodukovateľný záznam výpočtových nastavení.
