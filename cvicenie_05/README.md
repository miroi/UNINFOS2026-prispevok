# Cvičenie 05 – Generovanie a optimalizácia konformérov molekuly pomocou Open Babel a ASE

Cieľom cvičenia je ukázať, ako možno z jednej molekulovej konektivity vytvoriť viacero priestorových usporiadaní (konformérov), predbežne ich vyhľadať pomocou Open Babel a následne nezávisle optimalizovať ich geometriu pomocou ASE a semiempirickej kvantovochemickej metódy PM7 v programe MOPAC.

Ako modelový systém sa používa **1,3-butadién** (SMILES: **C=CC=C**). Jeho konformácia sa mení najmä rotáciou okolo centrálnej jednoduchej väzby C–C. Zaujímavé sú najmä približne rovinné s-trans a s-cis usporiadania.

## Ciele

Po dokončení cvičenia by ste mali vedieť:
1. vysvetliť rozdiel medzi konštitúciou a konformáciou molekuly;
2. vygenerovať súbor 3D konformérov pomocou Open Babel;
3. načítať viac-molekulový SDF súbor do ASE;
4. optimalizovať jednotlivé geometrie pomocou ASE a kalkulátora MOPAC/PM7;
5. zoradiť optimalizované štruktúry podľa energie a porovnať ich torzné uhly;
6. vysvetliť, prečo najnižšia energia nájdená v konečnom súbore nemusí byť zaručene globálnym minimom.

## Použité programy a knižnice

- Open Babel – generovanie 3D štruktúr a konformačné vyhľadávanie (MMFF94).
- Python a ASE – načítanie štruktúr, riadenie optimalizácie a spracovanie výsledkov.
- MOPAC/PM7 – výpočet energie a síl pri optimalizácii geometrie.
- NumPy – numerické spracovanie.

Predpokladá sa prostredie **myenv** pripravené podľa [Cvičenia 01](../cvicenie_01/conda/README.md), s nainštalovanými balíkmi ASE, Open Babel, MOPAC a NumPy.

## 1. Aktivácia prostredia a kontrola programov

~~~bash
conda activate myenv
which obabel
obabel -V
which mopac
python -c "import ase, numpy; print('ASE', ase.__version__)"
~~~

Ak sa príkaz which mopac nezhoduje s názvom spustiteľného súboru v konkrétnej inštalácii, overte dostupný príkaz MOPAC podľa inštalácie.

## 2. Generovanie konformérov pomocou Open Babel

Na generovanie konformérov je pripravený samostatný skript [generuj_konformery.py](generuj_konformery.py). Skript používa príkazový nástroj Open Babel; nepotrebuje ASE ani ďalšie Python knižnice mimo štandardnej knižnice Pythonu.

Predvolené nastavenie je 1,3-butadién (SMILES **C=CC=C**), 30 konformérov, genetické vyhľadávanie a silové pole MMFF94.

Spustenie s predvolenými parametrami:

~~~bash
python generuj_konformery.py
~~~

Skript vytvorí:
- **butadien.smi** – vstupný SMILES súbor;
- **butadien_conformers.sdf** – vygenerované 3D konforméry v jednom SDF súbore.

### Zmena počtu konformérov

~~~bash
python generuj_konformery.py --nconf 10 --output butadien_10.sdf
python generuj_konformery.py --nconf 30 --output butadien_30.sdf
python generuj_konformery.py --nconf 100 --output butadien_100.sdf
~~~

### Porovnanie algoritmov

Predvolené genetické vyhľadávanie používa skórovanie podľa energie a zápis nájdených konformérov:

~~~bash
python generuj_konformery.py --method genetic --nconf 30 --output butadien_genetic.sdf
~~~

Alternatívne možno použiť vážené rotorové vyhľadávanie:

~~~bash
python generuj_konformery.py --method weighted --nconf 30 --output butadien_weighted.sdf
~~~

### Iná molekula

Skript možno použiť aj pre inú molekulu zadanú pomocou SMILES. Napríklad etanol:

~~~bash
python generuj_konformery.py --smiles "CCO" --name ethanol --nconf 20 --output ethanol_conformers.sdf
~~~

Úplný zoznam parametrov:

~~~bash
python generuj_konformery.py --help
~~~

Skript kontroluje dostupnosť programu `obabel`, návratový kód výpočtu a počet záznamov vo výslednom SDF súbore. Po skončení vypíše skutočný počet uložených konformérov. Ten môže byť menší než požadovaný počet, napríklad pre duplicity alebo konvergenciu vyhľadávania.

**Poznámka:** Open Babel používa pri generovaní a hodnotení konformérov zvolené silové pole (predvolene MMFF94). Nájdené minimum je výsledkom zvolenej stratégie a konečného rozsahu vyhľadávania; nie je zaručené, že ide o globálne minimum.

## 3. Optimalizácia konformérov pomocou ASE a MOPAC/PM7

Skript [optimalizuj_konformery.py](optimalizuj_konformery.py) načíta všetky záznamy zo súboru SDF, každý konformér optimalizuje samostatne pomocou ASE optimalizátora BFGS a kalkulátora MOPAC s metódou PM7.

Spustenie:

~~~bash
python optimalizuj_konformery.py
~~~

Skript očakáva súbor **butadien_conformers.sdf** v aktuálnom adresári. Pri každej štruktúre vytvorí samostatný priečinok v **vysledky_pm7/**. Výstupy zahŕňajú:

- **optimalizovane_konformery.extxyz** – všetky úspešne optimalizované štruktúry;
- **energie.csv** – poradové číslo, energia v eV a torzný uhol C=C–C=C;
- **konformer_XX.traj** – trajektória optimalizácie;
- výstupné súbory MOPAC – vstup a výstup jednotlivých výpočtov.

Ak niektorý výpočet zlyhá, skript vypíše upozornenie a pokračuje ďalším konformérom. Pred interpretáciou skontrolujte, či optimalizácia dosiahla konvergenciu a či MOPAC výpočet skončil úspešne.

## 4. Vyhodnotenie výsledkov

1. Otvorte **energie.csv** a zoraďte konforméry podľa energie PM7.
2. Porovnajte najnižšie energie získané pomocou MMFF94 (ak sú dostupné vo výstupe Open Babel) s energiami po optimalizácii PM7. Nezamieňajte absolútne energie rôznych metód – porovnávajte najmä poradie konformérov v rámci rovnakej metódy.
3. Preskúmajte torzné uhly C=C–C=C. Hodnoty blízke 0° zodpovedajú s-cis a hodnoty blízke ±180° s-trans usporiadaniu; pri neplanárnych štruktúrach ide o približné označenie.
4. Zobrazte najnižšie energetické konforméry a porovnajte ich geometriu.
5. Overte, či rôzne počiatočné konforméry po optimalizácii skončili v rovnakej alebo v odlišnej lokálnej energetickej oblasti.

Torzné uhly sú periodické veličiny. Pri porovnávaní hodnôt blízkych −180° a +180° ich považujte za ekvivalentné.

## 5. Úlohy

1. Vygenerujte 10, 30 a 100 konformérov. Ako sa mení najnižšia nájdená energia a počet odlišných výsledných geometrií?
2. Porovnajte genetické vyhľadávanie (voľby --score energy a --writeconformers) s váženým rotorovým vyhľadávaním (--weighted). Aké rozdiely pozorujete?
3. Zistite, či sa medzi vygenerovanými štruktúrami nachádzajú s-cis aj s-trans konforméry.
4. Porovnajte energetické poradie konformérov podľa MMFF94 a PM7. Prečo sa nemusí zhodovať?
5. Zmeňte optimalizačné kritérium BFGS, napríklad fmax=0.05 na fmax=0.02 eV/Å. Zmení sa výsledná energia alebo geometria?
6. Opakujte vyhľadávanie s iným počtom konformérov. Diskutujte, prečo náhodný/genetický algoritmus neposkytuje matematickú záruku globálneho minima.

## 6. Rozširujúce úlohy

- Zopakujte postup pre etán alebo inú flexibilnú molekulu a porovnajte počet rotovateľných väzieb.
- Namiesto PM7 použite iný kalkulátor dostupný v ASE a porovnajte relatívne energie.
- Vytvorte graf závislosti energie od torzného uhla.
- Preskúmajte vplyv počiatočnej geometrie na výsledok optimalizácie.

## Poznámky k metodike

Open Babel a MOPAC/PM7 používajú odlišné modely energie. MMFF94 je klasické parametrizované silové pole vhodné na rýchle predbežné prehľadávanie konformačného priestoru; PM7 je semiempirická kvantovochemická metóda. Preto sa absolútne energie týchto metód priamo neporovnávajú. Optimalizácia pomocou ASE znižuje energiu podľa zvoleného kalkulátora, ale lokálny optimalizátor zvyčajne nájde najbližšie lokálne minimum, nie nevyhnutne globálne minimum.

Pri publikovaní alebo ďalšom použití výsledkov uveďte verzie Open Babel, ASE a MOPAC, použitú metódu, konvergenčné kritérium a počet počiatočných konformérov.

## Dokumentácia

- [Open Babel – generovanie konformérov](https://openbabel.org/docs/3DStructureGen/multipleconformers.html)
- [Open Babel – príkazový riadok](https://openbabel.org/docs/Command-line_tools/babel.html)
- [ASE – MOPAC kalkulátor](https://ase.gitlab.io/ase/ase/calculators/mopac.html)
- [ASE – optimalizácia štruktúr](https://ase.gitlab.io/ase/ase/optimize.html)
