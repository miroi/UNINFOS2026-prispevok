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

## Porovnávané veličiny

Výsledky sa uvádzajú v atómových jednotkách a po prevode aj v Å³. Izotropná polarizovateľnosť sa porovnáva s experimentálnou referenčnou hodnotou uvedenou v skriptoch (5,31 a.u.). Pre H₂ sa interpretujú aj zložky tenzora vzhľadom na os väzby. Podrobnosti o konkrétnych vstupných nastaveniach a spustení sú v README adresárov DFT a CCSD.
