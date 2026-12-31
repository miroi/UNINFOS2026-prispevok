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

Predvolené nastavenie je 1,3-butadién (SMILES **C=CC=C**), 30 konformérov, vážené rotorové vyhľadávanie a silové pole MMFF94.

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

Genetické vyhľadávanie možno zvoliť explicitne; používa skórovanie podľa energie a zápis nájdených konformérov:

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

Skript [optimalizuj_konformery.py](optimalizuj_konformery.py) optimalizuje každý vstupný konformér samostatne pomocou ASE optimalizátora BFGS a kalkulátora MOPAC s metódou PM7.

Spustenie:

~~~bash
python optimalizuj_konformery.py
~~~

Skript očakáva vstupný súbor so všetkými geometriami. V testovanom prostredí ASE načítal z viac-záznamového SDF iba prvý záznam, preto sa odporúča najprv previesť SDF na viac-rámcový XYZ (bez prepínača `-m`):

~~~bash
obabel butadien_conformers.sdf -O butadien_conformers_all.xyz
python -c "from ase.io import read; x=read('butadien_conformers_all.xyz', index=':'); print('Počet:', len(x))"
~~~

Potom spustite optimalizáciu s explicitným vstupom a výstupným adresárom:

~~~bash
python optimalizuj_konformery.py --input butadien_conformers_all.xyz --output vysledky_pm7_weighted
~~~

Pri každej štruktúre vytvorí samostatný priečinok v zadanom výstupnom adresári. Výstupy zahŕňajú:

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


## 5. Praktické vyhodnotenie – systematické konformačné vyhľadávanie

Nasledujúce výsledky pochádzajú z konkrétneho behu cvičenia s 1,3-butadiénom (SMILES **C=CC=C**), Open Babel/MMFF94 a následnou optimalizáciou ASE/MOPAC/PM7. Pri inom počte konformérov, verziách programov alebo nastavení sa výsledky môžu líšiť.

### 5.1 Generovanie a analýza počiatočných konformérov

Pri váženom vyhľadávaní (weighted) bolo získaných 31 SDF záznamov (počiatočná geometria a 30 požadovaných konformérov). Po konverzii do samostatných XYZ súborov a analýze torzného uhla bolo zistené: 0 s-cis, 29 s-trans a 2 medzipolohy. Vážené vyhľadávanie uprednostnilo nízkoenergetické geometrie, preto v tomto konkrétnom behu nezachytilo s-cis štruktúru. To neznamená, že s-cis konformácia neexistuje.

Pri systematickom vyhľadávaní bolo vytvorených 10 štruktúr. Ich počiatočné rozdelenie bolo 1 s-cis, 3 s-trans a 6 medzipolohy. Počty výstupných štruktúr nezaručujú rovnaký počet unikátnych konformérov; rôzne záznamy môžu mať veľmi podobnú alebo duplicitnú geometriu.

### 5.2 Konverzia viac-záznamového SDF na XYZ

V testovanom prostredí ASE načítal z viac-záznamového SDF iba prvú štruktúru, hoci súbor obsahoval viac záznamov. Na obídenie tohto problému sa SDF prevedie na viac-rámcový XYZ súbor. Nepoužívajte pri tejto konverzii prepínač -m, pretože ten vytvorí samostatné súbory.

~~~bash
obabel butadien_systematic.sdf -O butadien_systematic_all.xyz
python -c "from ase.io import read; x=read('butadien_systematic_all.xyz', index=':'); print('Počet:', len(x))"
~~~

Očakávaný počet v tomto príklade je 10. Následne sa spustí optimalizácia:

~~~bash
python optimalizuj_konformery.py \
    --input butadien_systematic_all.xyz \
    --output vysledky_pm7_systematic
~~~

Optimalizovaný súbor **vysledky_pm7_systematic/optimalizovane_konformery.extxyz** obsahuje všetkých desať optimalizovaných štruktúr.

### 5.3 Rozdelenie optimalizovaných štruktúr a analýza torzných uhlov

Na rozdelenie optimalizovaných štruktúr a výpočet torzných uhlov je pripravený samostatný skript [analyzuj_optimalizovane.py](analyzuj_optimalizovane.py). Skript používa ASE, takže nie je potrebná konverzia pomocou Open Babel ani ručné vytváranie XYZ súborov.

Spustenie s predvolenými parametrami:

~~~bash
python analyzuj_optimalizovane.py
~~~

Predvolený vstup je **vysledky_pm7_systematic/optimalizovane_konformery.extxyz**. Skript vykoná tieto kroky:

1. načíta všetky geometrie z viac-rámcového EXTXYZ súboru;
2. vypočíta torzný uhol C1–C2–C3–C4 pre každú geometriu;
3. klasifikuje geometriu ako s-cis, s-trans alebo medzipolohu;
4. uloží každú štruktúru do samostatného XYZ súboru;
5. zapíše súhrn do CSV a vypíše počty jednotlivých konformácií.

Výstupy sa predvolene uložia do **vysledky_pm7_systematic/xyz/** a **vysledky_pm7_systematic/torzne_uhly.csv**. Výsledky zobrazíte napríklad takto:

~~~bash
column -s, -t < vysledky_pm7_systematic/torzne_uhly.csv
~~~

Skript umožňuje zmeniť vstupný súbor, výstupný adresár, názov CSV a toleranciu klasifikácie:

~~~bash
python analyzuj_optimalizovane.py --help
python analyzuj_optimalizovane.py \
    --input vysledky_pm7_systematic/optimalizovane_konformery.extxyz \
    --output-dir vysledky_pm7_systematic/xyz \
    --output vysledky_pm7_systematic/torzne_uhly.csv \
    --tolerance 30
~~~

Torzny uhol je definovaný v poradí atómov **C1–C2–C3–C4**. Skript predpokladá, že štyri atómy uhlíka sú v poradí podľa SMILES **C=CC=C**. Používa toleranciu ±30° od 0° (s-cis) a 180° (s-trans); ostatné hodnoty označí ako medzipolohu. Uhol blízky 360° je ekvivalentný uhlu 0°.

### 5.4 Výsledky PM7 optimalizácie

Všetkých desať optimalizácií v tomto behu dosiahlo konvergenciu BFGS. Počet optimalizačných krokov bol 7 až 15. Energie sú zoradené od najnižšej po najvyššiu. Relatívna energia sa počíta voči najnižšej energii v súbore:

ΔE = E − E(min)

Na prevod z eV na kJ/mol sa použije faktor 96,485 kJ mol⁻¹ eV⁻¹.

| Konformér | Torzný uhol (°) | Klasifikácia | Energia (eV) | Relatívna energia (kJ/mol) | BFGS kroky |
|---:|---:|---|---:|---:|---:|
| 2 | 180,253 | s-trans | 1,178150 | 0,000 | 8 |
| 5 | 166,327 | s-trans | 1,180612 | 0,237 | 10 |
| 6 | 194,097 | s-trans | 1,180701 | 0,246 | 10 |
| 10 | 231,813 | medzipoloha | 1,198187 | 1,933 | 14 |
| 9 | 127,778 | medzipoloha | 1,198398 | 1,954 | 14 |
| 7 | 55,767 | medzipoloha | 1,205369 | 2,626 | 11 |
| 8 | 305,184 | medzipoloha | 1,205999 | 2,687 | 7 |
| 3 | 32,791 | medzipoloha | 1,207495 | 2,831 | 12 |
| 4 | 326,802 | medzipoloha | 1,207984 | 2,879 | 11 |
| 1 | 359,983 | s-cis | 1,219851 | 4,024 | 15 |

Rozdelenie optimalizovaných štruktúr:

| Klasifikácia | Počet | Podiel |
|---|---:|---:|
| s-cis | 1 | 10 % |
| s-trans | 3 | 30 % |
| medzipoloha | 6 | 60 % |

Najnižšiu energiu dosiahol konformér č. 2, ktorý má torzný uhol 180,253° a zodpovedá s-trans usporiadaniu. Konforméry č. 5 a 6 majú veľmi podobné energie, približne o 0,24 kJ/mol vyššie než minimum.

s-cis konformér č. 1 má energiu 1,219851 eV, teda približne o 4,024 kJ/mol vyššiu než najstabilnejší nájdený s-trans konformér. V tomto súbore je teda s-trans usporiadanie energeticky výhodnejšie.

Šesť štruktúr je klasifikovaných ako medzipoloha. Ich relatívne energie sú približne 1,93 až 2,88 kJ/mol. Klasifikácia závisí od zvolenej tolerancie ±30°; napríklad konformér s uhlom 32,791° leží blízko hranice s-cis, ale podľa nastavenej tolerancie patrí do medzipolohy.

### 5.5 Porovnanie pred a po optimalizácii

Pri systematickej sade bolo pred optimalizáciou klasifikované 1 s-cis, 3 s-trans a 6 medzipolohových štruktúr. Po optimalizácii zostali počty v týchto troch kategóriách rovnaké. Torzné uhly sa však mierne zmenili.

Zhodné počty kategórií samy osebe nedokazujú, že každá štruktúra sa zmenila iba nepatrne alebo že všetky predstavujú odlišné lokálne minimá. Na sledovanie jednotlivých štruktúr je vhodné porovnať ich počiatočné a konečné torzné uhly podľa identifikátora konforméra.

### 5.6 Chemická interpretácia a obmedzenia

Výsledky ukazujú, že v skúmanom súbore je s-trans konformácia 1,3-butadiénu energeticky najvýhodnejšia. s-cis konformér má vyššiu energiu a medzi týmito oblasťami sa nachádzajú aj geometrie s medzipolohovými torznými uhlami.

Ide o elektronické energie optimalizovaných geometrií vypočítané metódou PM7. Nie sú to voľné energie, a preto z nich nemožno bez ďalšieho výpočtu priamo odvodiť rovnovážne populačné zastúpenie konformérov pri určitej teplote. Desať bodov z konformačného vyhľadávania tiež netvorí úplnú potenciálovú energetickú krivku rotácie okolo centrálnej väzby. Z týchto výsledkov preto nemožno spoľahlivo určiť presnú rotačnú bariéru.

Najnižšia energia v konečnom súbore je najnižšou nájdenou energiou, nie matematickým dôkazom globálneho minima. Výsledok závisí od počiatočných geometrií, algoritmu vyhľadávania, silového poľa pri generovaní a použitej optimalizačnej metódy.

### 5.7 Záver praktického príkladu

Systematické konformačné vyhľadávanie pomocou Open Babel poskytlo desať počiatočných geometrií, ktoré boli následne optimalizované metódou PM7 v ASE/MOPAC. Všetkých desať optimalizácií konvergovalo. Analýza torzných uhlov identifikovala jednu s-cis, tri s-trans a šesť medzipolohových geometrií. Najnižšiu vypočítanú energiu mal s-trans konformér s uhlom približne 180°. Rozdiel medzi najnižšou energiou s-trans a nájdenou s-cis geometriou bol približne 4,02 kJ/mol.


### 5.8 Kompletný postup pre weighted vyhľadávanie a PM7 optimalizáciu

Nasledujúci postup zodpovedá reálne vykonanému behu, ktorého výsledky sú uvedené v tejto kapitole. Predpokladá sa, že príkazy spúšťate v adresári `cvicenie_05`.

**Krok 1 – generovanie 30 weighted konformérov:**

~~~bash
python generuj_konformery.py
~~~

Predvolené nastavenie používa SMILES `C=CC=C`, silové pole MMFF94 a weighted vyhľadávanie. V zaznamenanom behu vzniklo 31 SDF záznamov: počiatočná geometria a 30 požadovaných konformérov. Počet záznamov overíte:

~~~bash
grep -c '\$\$\$\

1. Vygenerujte 10, 30 a 100 konformérov. Ako sa mení najnižšia nájdená energia a počet odlišných výsledných geometrií?
2. Porovnajte genetické vyhľadávanie (voľby --score energy a --writeconformers) s váženým rotorovým vyhľadávaním (--weighted). Aké rozdiely pozorujete?
3. Zistite, či sa medzi vygenerovanými štruktúrami nachádzajú s-cis aj s-trans konforméry.
4. Porovnajte energetické poradie konformérov podľa MMFF94 a PM7. Prečo sa nemusí zhodovať?
5. Zmeňte optimalizačné kritérium BFGS, napríklad fmax=0.05 na fmax=0.02 eV/Å. Zmení sa výsledná energia alebo geometria?
6. Opakujte vyhľadávanie s iným počtom konformérov. Diskutujte, prečo náhodný/genetický algoritmus neposkytuje matematickú záruku globálneho minima.

## 7. Rozširujúce úlohy

- Zopakujte postup pre etán alebo inú flexibilnú molekulu a porovnajte počet rotovateľných väzieb.
- Namiesto PM7 použite iný kalkulátor dostupný v ASE a porovnajte relatívne energie.
- Vytvorte graf závislosti energie od torzného uhla.
- Preskúmajte vplyv počiatočnej geometrie na výsledok optimalizácie.

## 8. Poznámky k metodike

Open Babel a MOPAC/PM7 používajú odlišné modely energie. MMFF94 je klasické parametrizované silové pole vhodné na rýchle predbežné prehľadávanie konformačného priestoru; PM7 je semiempirická kvantovochemická metóda. Preto sa absolútne energie týchto metód priamo neporovnávajú. Optimalizácia pomocou ASE znižuje energiu podľa zvoleného kalkulátora, ale lokálny optimalizátor zvyčajne nájde najbližšie lokálne minimum, nie nevyhnutne globálne minimum.

Pri publikovaní alebo ďalšom použití výsledkov uveďte verzie Open Babel, ASE a MOPAC, použitú metódu, konvergenčné kritérium a počet počiatočných konformérov.

## 9. Dokumentácia

- [Open Babel – generovanie konformérov](https://openbabel.org/docs/3DStructureGen/multipleconformers.html)
- [Open Babel – príkazový riadok](https://openbabel.org/docs/Command-line_tools/babel.html)
- [ASE – MOPAC kalkulátor](https://ase.gitlab.io/ase/ase/calculators/mopac.html)
- [ASE – optimalizácia štruktúr](https://ase.gitlab.io/ase/ase/optimize.html)
 butadien_conformers.sdf
~~~

**Krok 2 – konverzia SDF na viac-rámcový XYZ:**

~~~bash
obabel butadien_conformers.sdf -O butadien_conformers_all.xyz
python -c "from ase.io import read; x=read('butadien_conformers_all.xyz', index=':'); print('Počet:', len(x))"
~~~

Očakávaný počet v zaznamenanom behu je 31. Nepoužívajte prepínač `-m`: ten by vytvoril samostatné XYZ súbory namiesto jedného viac-rámcového súboru.

**Krok 3 – PM7 optimalizácia všetkých geometrií:**

~~~bash
python optimalizuj_konformery.py \
    --input butadien_conformers_all.xyz \
    --output vysledky_pm7_weighted
~~~

**Krok 4 – analýza optimalizovaných torzných uhlov:**

~~~bash
python analyzuj_optimalizovane.py \
    --input vysledky_pm7_weighted/optimalizovane_konformery.extxyz \
    --output-dir vysledky_pm7_weighted/xyz \
    --output vysledky_pm7_weighted/torzne_uhly.csv
~~~

Výpis CSV:

~~~bash
column -s, -t < vysledky_pm7_weighted/torzne_uhly.csv
~~~

Skript vytvorí samostatné XYZ súbory a súhrnnú tabuľku. Energia a torzný uhol sú zároveň uvedené v `energie.csv`; klasifikáciu konformácií poskytuje `torzne_uhly.csv`. Pri spájaní tabuliek používajte identifikátor konforméra a overte, že zodpovedá rovnakému poradiu vstupných štruktúr.

### 5.9 Výsledky weighted vyhľadávania a PM7 optimalizácie

V opakovanom weighted behu bolo načítaných a analyzovaných všetkých 31 štruktúr. Všetkých 31 optimalizácií dosiahlo konvergenciu BFGS a všetky MOPAC výpočty sa skončili normálne.

Rozdelenie podľa torzného uhla C1–C2–C3–C4 po optimalizácii:

| Klasifikácia | Počet | Podiel |
|---|---:|---:|
| s-cis | 0 | 0 % |
| s-trans | 29 | 93,5 % |
| medzipoloha | 2 | 6,5 % |
| **Spolu** | **31** | **100 %** |

Najnižšiu energiu dosiahol konformér č. 13 (1,1781450287 eV; 180,756°). Najvyššiu energiu mal konformér č. 2 (1,1933740684 eV; 222,585°). Rozdiel energií je:

$$
\Delta E = 1{,}1933740684 - 1{,}1781450287 = 0{,}0152290397\,\mathrm{eV} \approx 1{,}469\,\mathrm{kJ\,mol^{-1}}.
$$

Vybrané výsledky zoradené podľa energie:

| Konformér | Torzný uhol (°) | Klasifikácia | Energia (eV) | Relatívna energia (kJ/mol) | BFGS kroky |
|---:|---:|---|---:|---:|---:|
| 13 | 180,756 | s-trans | 1,178145 | 0,000 | 9 |
| 14 | 180,413 | s-trans | 1,178150 | 0,001 | 8 |
| 17 | 180,087 | s-trans | 1,178151 | 0,001 | 8 |
| 16 | 180,101 | s-trans | 1,178152 | 0,001 | 8 |
| 18 | 180,075 | s-trans | 1,178152 | 0,001 | 8 |
| 15 | 180,331 | s-trans | 1,178157 | 0,001 | 8 |
| 7 | 187,770 | s-trans | 1,178846 | 0,068 | 8 |
| 6 | 189,685 | s-trans | 1,179449 | 0,126 | 9 |
| 5 | 196,522 | s-trans | 1,180904 | 0,266 | 8 |
| 4 | 201,262 | s-trans | 1,183517 | 0,518 | 8 |
| 3 | 216,850 | medzipoloha | 1,189511 | 1,097 | 10 |
| 2 | 222,585 | medzipoloha | 1,193374 | 1,469 | 10 |

Relatívna energia sa počíta voči najnižšej hodnote v tomto weighted súbore, podľa vzťahu \(\Delta E = E - E_{\min}\), pričom prevodný faktor je 96,485 kJ mol⁻¹ eV⁻¹. Tabuľka uvádza reprezentatívne energetické oblasti; úplné údaje všetkých 31 štruktúr sú v súbore `vysledky_pm7_weighted/energie.csv`.

Väčšina štruktúr má torzný uhol veľmi blízky 180° a energie v úzkom intervale približne 1,178145–1,178157 eV. Viaceré záznamy majú rovnakú energiu a takmer rovnaký torzný uhol. To ukazuje, že 31 záznamov nemožno považovať za 31 unikátnych konformérov: rôzne počiatočné geometrie sa po optimalizácii dostali do rovnakého alebo veľmi podobného minima. Dve geometrie klasifikované ako medzipoloha sú konforméry č. 2 a 3 s uhlami 222,585° a 216,850°.

Weighted vyhľadávanie cieli na energeticky priaznivé geometrie, čo vysvetľuje prevahu s-trans štruktúr a neprítomnosť s-cis v tejto konkrétnej vzorke. Neprítomnosť s-cis v súbore nie je dôkazom, že táto konformácia neexistuje.

### 5.10 Súhrnné porovnanie weighted a systematic vyhľadávania

V tabuľke je uvedený opakovaný weighted beh a systematický beh opísaný v predchádzajúcich častiach:

| Parameter | Weighted | Systematic |
|---|---:|---:|
| Počet optimalizovaných záznamov | 31 | 10 |
| s-cis | 0 | 1 |
| s-trans | 29 | 3 |
| medzipoloha | 2 | 6 |
| Najnižšia energia PM7 (eV) | 1,178145 | 1,178150 |
| Najvyššia energia PM7 (eV) | 1,193374 | 1,219851 |

Obe metódy našli veľmi podobnú najnižšiu energiu PM7; rozdiel medzi minimami je približne 0,00046 kJ/mol. Weighted metóda vytvorila viac záznamov, ktoré sa však sústreďujú najmä v okolí s-trans geometrie. Systematic vyhľadávanie v tomto behu pokrylo širší rozsah torzných uhlov a zachytilo aj s-cis geometriu.

Tieto počty sú počty uložených záznamov, nie počty unikátnych konformérov. Navyše veľkosti súborov a stratégie vyhľadávania sú odlišné, preto podiely s-cis/s-trans/medzipoloha nemožno priamo interpretovať ako pravdepodobnosti ani ako rovnovážne populačné zastúpenie. Porovnávajú sa iba PM7 energie vypočítané rovnakou metódou; absolútne energie MMFF94 a PM7 nie sú priamo porovnateľné.

### 5.11 Opakovateľnosť weighted výpočtu

V predchádzajúcom weighted behu sa tiež optimalizovalo 31 štruktúr a analýza poskytla rovnaké rozdelenie: 0 s-cis, 29 s-trans a 2 medzipolohy. Najnižšia energia bola 1,1781337541 eV a najvyššia 1,1936745816 eV. V aktuálnom opakovanom behu sú príslušné hodnoty 1,1781450287 eV a 1,1933740684 eV.

Oba behy teda poskytli rovnaký počet klasifikovaných konformácií a veľmi podobné energetické rozpätie. Jednotlivé energie a torzné uhly sa mierne líšia, preto pri reprodukcii treba uvádzať konkrétny beh a jeho výstupné CSV súbory.
## 6. Úlohy

1. Vygenerujte 10, 30 a 100 konformérov. Ako sa mení najnižšia nájdená energia a počet odlišných výsledných geometrií?
2. Porovnajte genetické vyhľadávanie (voľby --score energy a --writeconformers) s váženým rotorovým vyhľadávaním (--weighted). Aké rozdiely pozorujete?
3. Zistite, či sa medzi vygenerovanými štruktúrami nachádzajú s-cis aj s-trans konforméry.
4. Porovnajte energetické poradie konformérov podľa MMFF94 a PM7. Prečo sa nemusí zhodovať?
5. Zmeňte optimalizačné kritérium BFGS, napríklad fmax=0.05 na fmax=0.02 eV/Å. Zmení sa výsledná energia alebo geometria?
6. Opakujte vyhľadávanie s iným počtom konformérov. Diskutujte, prečo náhodný/genetický algoritmus neposkytuje matematickú záruku globálneho minima.

## 7. Rozširujúce úlohy

- Zopakujte postup pre etán alebo inú flexibilnú molekulu a porovnajte počet rotovateľných väzieb.
- Namiesto PM7 použite iný kalkulátor dostupný v ASE a porovnajte relatívne energie.
- Vytvorte graf závislosti energie od torzného uhla.
- Preskúmajte vplyv počiatočnej geometrie na výsledok optimalizácie.

## 8. Poznámky k metodike

Open Babel a MOPAC/PM7 používajú odlišné modely energie. MMFF94 je klasické parametrizované silové pole vhodné na rýchle predbežné prehľadávanie konformačného priestoru; PM7 je semiempirická kvantovochemická metóda. Preto sa absolútne energie týchto metód priamo neporovnávajú. Optimalizácia pomocou ASE znižuje energiu podľa zvoleného kalkulátora, ale lokálny optimalizátor zvyčajne nájde najbližšie lokálne minimum, nie nevyhnutne globálne minimum.

Pri publikovaní alebo ďalšom použití výsledkov uveďte verzie Open Babel, ASE a MOPAC, použitú metódu, konvergenčné kritérium a počet počiatočných konformérov.

## 9. Dokumentácia

- [Open Babel – generovanie konformérov](https://openbabel.org/docs/3DStructureGen/multipleconformers.html)
- [Open Babel – príkazový riadok](https://openbabel.org/docs/Command-line_tools/babel.html)
- [ASE – MOPAC kalkulátor](https://ase.gitlab.io/ase/ase/calculators/mopac.html)
- [ASE – optimalizácia štruktúr](https://ase.gitlab.io/ase/ase/optimize.html)
