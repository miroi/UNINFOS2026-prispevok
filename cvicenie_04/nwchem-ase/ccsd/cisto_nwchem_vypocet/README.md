# Priamy výpočet NWChem: CCSD polarizovateľnosť H₂

Tento adresár uchováva vstup a uložený výstup samostatného výpočtu statickej polarizovateľnosti H₂ metódou TCE CCSD v NWChem. Ide o variant bez Python skriptu, vhodný na kontrolu vstupných direktív a výsledku programu.

## Súbory

- `h2_accpvtz_ccsd_polariz.nw` – vstupný súbor NWChem pre CCSD/aug-cc-pVTZ a výpočet lineárnej odozvy.
- `h2_accpvtz_ccsd_polariz.logfileSAVED` – uložený výstup/log výpočtu.

## Spustenie

Ak je NWChem dostupný v prostredí, výpočet možno spustiť z tohto adresára napríklad:

```bash
nwchem h2_accpvtz_ccsd_polariz.nw > h2_accpvtz_ccsd_polariz.nwo
```

Konkrétne paralelné spustenie závisí od inštalácie NWChem a MPI prostredia. Vstup používa CCSD a lineárnu odozvu pri nulovej frekvencii; výstup obsahuje výsledok, ktorý možno porovnať so skriptovým variantom v nadradenom adresári.
