# NWChem DFT – polarizovateľnosť H₂

Adresár obsahuje výpočet statickej dipólovej polarizovateľnosti molekuly H₂ pomocou DFT (Density Functional Theory) v programe NWChem. Použitý je funkcionál B3LYP a báza aug-cc-pVTZ.

## Súbory a podadresáre

- [polarizabilita_h2_dft.py](polarizabilita_h2_dft.py) – vytvorí vstup NWChem, spustí výpočet, parsuje tenzor polarizovateľnosti a izotropnú hodnotu.
- [cisto_nwchem_vypocet](cisto_nwchem_vypocet/README.md) – priame vstupné súbory NWChem a uložený výstup bez Python orchestrace.
- `polarizabilita_h2_dft.py_logfileSAVED` – uložený pomocný/logovací súbor.

## Metóda a nastavenia

Skript vytvára geometriu H₂ s väzbovou osou pozdĺž osi z a používa bázu aug-cc-pVTZ. V bloku DFT je nastavený funkcionál B3LYP a prísne konvergenčné kritériá. Statická lineárna odozva sa vyžiada v bloku `property` príkazom `response 1 0.0`; frekvencia 0,0 predstavuje statický limit. Vo vstupe pre DFT sa nepoužíva kľúčové slovo `respaxis`, ktoré patrí do TCE modulu.

## Spustenie

```bash
python polarizabilita_h2_dft.py
```

Vyžaduje NWChem, MPI launcher `mpirun` a Python s NumPy. Skript vytvorí pracovný adresár `nwchem_pol_h2/`, vstup `h2_pol.nw` a výstup `h2_pol.nwo`.

## Parsovanie a výsledok

Zo súboru NWChem `.nwo` sa načíta blok `DFT Linear Response polarizability`, 3×3 tenzor a izotropná hodnota. Výsledok sa prevedie z atómových jednotiek na Å³ a porovná s referenčnou hodnotou 5,31 a.u., ktorú uvádza skript.
