# Cvičenie 02 – Výpočet spaľovacej entalpie metánu

Cieľom cvičenia je porovnať rôzne výpočtové prístupy na modelovanie plynnej fázy a odhad spaľovacej entalpie metánu. Jednotlivé podadresáre obsahujú príklady využívajúce knižnice a programy **MACE**, **MOPAC**, **NWChem** a **Open Babel** v kombinácii s rozhraním **ASE (Atomic Simulation Environment)**.

## Reakcia spaľovania metánu

Úplné spaľovanie metánu za vzniku vodnej pary opisuje vyčíslená rovnica:

\[
\mathrm{CH_4(g) + 2\,O_2(g) \longrightarrow CO_2(g) + 2\,H_2O(g)}
\]

Pri štandardných podmienkach (298,15 K a 1 bar) je experimentálna štandardná spaľovacia entalpia metánu, ak voda zostáva v plynnej fáze, približne:

**ΔᶜH° = −802,3 kJ·mol⁻¹ = −8,32 eV = −191,8 kcal·mol⁻¹.**

Ide o dolnú výhrevnosť (LHV). Ak by vzniknutá voda skondenzovala na kvapalinu, výsledná entalpia by bola odlišná.

## Referenčné termochemické údaje

Štandardné entalpie tvorby pri 298,15 K:

| Látka | Skupenstvo | ΔfH° (kJ·mol⁻¹) |
|---|---:|---:|
| Metán, CH₄ | plyn | −74,87 |
| Kyslík, O₂ | plyn | 0,00 |
| Oxid uhličitý, CO₂ | plyn | −393,51 |
| Voda, H₂O | plyn | −241,83 |

Spaľovacia entalpia sa vypočíta ako rozdiel súčtu entalpií tvorby produktov a reaktantov:

\[
\begin{aligned}
\Delta_\mathrm{c}H^\circ
&= [\Delta_\mathrm{f}H^\circ(\mathrm{CO_2})+
2\Delta_\mathrm{f}H^\circ(\mathrm{H_2O})] \\
&\quad-[\Delta_\mathrm{f}H^\circ(\mathrm{CH_4})+
2\Delta_\mathrm{f}H^\circ(\mathrm{O_2})] \\
&= [-393{,}51+2(-241{,}83)]-[-74{,}87+2(0)] \\
&= -802{,}30\;\mathrm{kJ\,mol^{-1}}.
\end{aligned}
\]

Záporné znamienko znamená, že pri reakcii sa teplo uvoľňuje.

## Obsah adresára

- **[mace-ase](mace-ase/README.md)** – výpočet pomocou modelu MACE a rozhrania ASE.
- **[mopac-ase](mopac-ase/README.md)** – semiempirický kvantovochemický výpočet programom MOPAC.
- **[nwchem-ase](nwchem-ase/README.md)** – výpočet metódou DFT v programe NWChem.
- **[openbabel-ase](openbabel-ase/README.md)** – optimalizácia molekulových štruktúr pomocou silových polí Open Babel a ich prepojenie s ASE.

V každom podadresári nájdete podrobnejší opis konkrétneho postupu a príslušný Python skript.

## Dôležité upozornenie pri porovnávaní

Nie všetky uvedené metódy majú rovnakú fyzikálnu interpretáciu. Klasické silové polia Open Babel sú určené najmä na opis štruktúr a energií molekúl v rámci danej parametrizácie; spravidla neposkytujú porovnateľné absolútne energie rôznych chemických látok a neopisujú tvorbu ani štiepenie väzieb. Ich formálny súčet preto nemožno považovať za predikciu spaľovacej entalpie.

Pri kvantitatívnom porovnaní s experimentom treba používať metódu, ktorá konzistentne opisuje všetky reaktanty aj produkty, správny spinový stav kyslíka a termochemické korekcie. Aj kvantovochemické metódy majú systematické chyby, ktoré závisia od použitého modelu.

## Rozširujúca úloha: spaľovanie etánu

Upravte skripty v adresároch **mace-ase**, **mopac-ase** a **nwchem-ase** tak, aby vypočítali spaľovaciu entalpiu etánu. Využite AI ako pomoc pri úprave vstupných štruktúr, stechiometrie a výpočtového nastavenia.

Vyčíslená reakcia:

\[
\mathrm{C_2H_6(g) + \tfrac{7}{2}O_2(g)
\longrightarrow 2CO_2(g) + 3H_2O(g)}
\]

Referenčná hodnota spaľovacej entalpie etánu pri 298,15 K, pri vzniku vodnej pary, je približne **−1428,7 kJ·mol⁻¹** (−14,81 eV; −341,5 kcal·mol⁻¹).

Pri vyhodnotení použite rovnakú konvenciu skupenstva vody a rovnaké štandardné podmienky ako pri metáne. Výsledok porovnajte s referenčnou hodnotou a stručne vysvetlite možné zdroje odchýlky.

## Poznámka k dolnej výhrevnosti

Dolná výhrevnosť (LHV) zodpovedá štandardnej entalpii úplného spaľovania, pri ktorej voda vznikajúca reakciou zostáva pri 298,15 K v plynnom skupenstve. Nezamieňajte ju s hornou výhrevnosťou, pri ktorej sa uvažuje kondenzácia vody.
