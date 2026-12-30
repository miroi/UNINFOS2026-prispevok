# Priame vstupy NWChem: DFT polarizovateľnosť H₂

Adresár obsahuje vstupné súbory NWChem a archivovaný výstup samostatného DFT výpočtu statickej polarizovateľnosti H₂. Tieto súbory dokumentujú výpočet priamo v NWChem, bez jeho automatizácie Python skriptom.

## Súbory

- `h2_b3lyp_accpvtz_polariz.nw` – DFT výpočet polarizovateľnosti s funkcionálom B3LYP a bázou aug-cc-pVTZ.
- `h2_b3lyp_accpvtz_geopt_polariz.nw` – variant vstupu zahŕňajúci optimalizáciu geometrie a následný výpočet polarizovateľnosti.
- `h2_b3lyp_accpvtz_geopt_polariz.logfileSAVED` – uložený výstup/log variantu s optimalizáciou geometrie.

## Spustenie

Príklad spustenia jedného zo vstupov (závisí od dostupnej inštalácie NWChem):

```bash
nwchem h2_b3lyp_accpvtz_polariz.nw > h2_b3lyp_accpvtz_polariz.nwo
```

Vstupy používajú DFT B3LYP a bázu aug-cc-pVTZ; blok vlastností žiada lineárnu odozvu pri nulovej frekvencii. Súbor s geopt v názve predstavuje variant, v ktorom sa pred výpočtom vlastnosti optimalizuje geometria. Archivovaný log umožňuje porovnať priebeh a výsledok s výpočtom riadeným skriptom v nadradenom adresári.
