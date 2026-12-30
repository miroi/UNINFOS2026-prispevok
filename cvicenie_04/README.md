# Cvičenie 04 – Statická dipólová polarizovateľnosť molekuly H₂

Cvičenie porovnáva výpočet statickej elektrickej dipólovej polarizovateľnosti molekuly vodíka (H₂) pomocou viacerých výpočtových prístupov. Spoločným cieľom je získať tenzor polarizovateľnosti, jeho izotropný priemer a pozdĺžnu/kolmú zložku a porovnať ich s experimentálnymi údajmi.

## Podadresáre

- [mace-ase](mace-ase/README.md) – neurónový potenciál MACE-MDP a knižnica ASE.
- [mopac-ase](mopac-ase/README.md) – semiempirické metódy programu MOPAC spúšťané cez ASE.
- [nwchem-ase](nwchem-ase/README.md) – výpočty lineárnej odozvy v programe NWChem, metódami DFT a CCSD.

## Fyzikálne veličiny

V slabom elektrickom poli indukuje molekula dipólový moment. Polarizovateľnosť opisuje odozvu dipólového momentu na elektrické pole a vo všeobecnosti je tenzorovou veličinou. Pre lineárnu molekulu H₂ sa rozlišuje zložka rovnobežná s väzbou (α∥) a kolmá zložka (α⊥). Izotropný priemer a anizotropia sú:

$$
\langle\alpha\rangle = \frac{\alpha_\parallel+2\alpha_\perp}{3},
\qquad \Delta\alpha=\alpha_\parallel-\alpha_\perp.
$$

Pri porovnávaní treba rozlišovať statickú polarizovateľnosť (nulová frekvencia) od dynamickej/optickej polarizovateľnosti pri nenulovej frekvencii.

## Experimentálne porovnanie

Ako referenčné údaje sa v skriptoch používajú rovnovážna dĺžka väzby H–H približne 0,7414 Å a statická stredná polarizovateľnosť približne 0,787 Å³. Zdroj experimentálnych údajov: [NIST CCCBDB – H₂](https://cccbdb.nist.gov/exp2x.asp?casno=1333740).

Podrobnosti o jednotlivých metódach, spustení a interpretácii výsledkov sú uvedené v README príslušných podadresárov.
