# NWChem TCE CCSD – polarizovateľnosť H₂

Adresár obsahuje výpočet statickej polarizovateľnosti molekuly H₂ metódou CCSD (Coupled Cluster Singles and Doubles) v module TCE programu NWChem.

## Súbory a podadresáre

- [polarizabilita_h2_ccsd.py](polarizabilita_h2_ccsd.py) – vytvorí vstupný súbor NWChem, spustí výpočet, parsuje lineárnu odozvu a porovná izotropnú polarizovateľnosť s experimentom.
- [cisto_nwchem_vypocet](cisto_nwchem_vypocet/README.md) – samostatný vstupný súbor NWChem a uložený výstup výpočtu bez Python orchestrace.
- `polarizabilita_h2_ccsd.py_logfileSAVED` – uložený pomocný/logovací súbor.

## Metóda a nastavenia

Skript používa TCE CCSD s bázou aug-cc-pVTZ. Lineárna odozva je zapnutá nastaveniami `tce:lineresp T`, `tce:afreq 0.0` a `tce:respaxis T T T`; nulová frekvencia zodpovedá statickej polarizovateľnosti. V geometrii sa používa `symmetry c1`, pretože TCE nepodporuje neabelovské bodové grupy, ako je D∞h.

## Spustenie

```bash
python polarizabilita_h2_ccsd.py
```

Skript automaticky vytvorí pracovný adresár `nwchem_ccsd_h2/`, zapíše vstup `h2_ccsd.nw`, spustí NWChem cez `mpirun` a uloží výstup `h2_ccsd.nwo`. Na spustenie sú potrebné NWChem, MPI a NumPy.

## Parsovanie a výsledok

Zo súboru `.nwo` sa vyhľadá blok `Linear Response polarizability / au`, z ktorého sa načíta tenzor a izotropná hodnota. Výsledok sa prevedie faktorom 0,148184 na Å³ a porovná s referenčnou hodnotou 5,31 a.u. Ak parser nájde iba izotropnú hodnotu, reportuje ju aj bez úplného tenzora.
