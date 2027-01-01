# Sprievodné materiály k príspevku na konferenciu UNINFOS2026

Príklady molekulového modelovania s ukážkami tvorby, úpravy a ladenia Python skriptov v prostredí **ASE (Atomic Simulation Environment)** s využitím nástrojov umelej inteligencie (napr. Copilot, DeepSeek, Gemini a ďalších).

Cvičenia sú zostavené tak, aby účastníkov postupne previedli prípravou výpočtového prostredia, použitím rôznych modelovacích metód a vyhodnotením ich výsledkov. Pri práci možno využiť AI asistenta na vysvetlenie existujúceho kódu, návrh jeho úprav, diagnostiku chýb a interpretáciu výpočtových výstupov. Výsledky generované alebo navrhnuté pomocou AI je potrebné vždy overiť spustením skriptov a kontrolou fyzikálnej a chemickej správnosti.

## Prehľad cvičení

### [Cvičenie 01 – Inštalácia a kontrola výpočtového prostredia](cvicenie_01/README.md)

Prvé cvičenie je zamerané na prípravu pracovného prostredia pre počítačové molekulové modelovanie. Účastníci sa oboznámia s prostredím Python a Conda, knižnicou ASE a s výpočtovými nástrojmi Open Babel, MACE, MOPAC a NWChem. Pomocou diagnostických a testovacích skriptov overia dostupnosť jednotlivých programov, ich prepojenie s ASE a schopnosť vykonať jednoduché modelové výpočty. Dôraz sa kladie na zaznamenanie konfigurácie počítača, verzií softvéru a prípadných problémov pri spúšťaní.

### [Cvičenie 02 – Výpočet spaľovacej entalpie metánu](cvicenie_02/README.md)

V druhom cvičení sa rôznymi výpočtovými prístupmi skúma úplné spaľovanie metánu za vzniku oxidu uhličitého a vodnej pary. Účastníci použijú MACE, semiempirickú metódu PM7 v programe MOPAC a metódu DFT v programe NWChem; osobitne sa oboznámia aj s optimalizáciou molekulových štruktúr pomocou silových polí Open Babel. Vypočítané energetické veličiny a reakčná entalpia sa porovnajú s experimentálnou referenciou. Cvičenie zároveň ukazuje, prečo nemožno výsledky klasických silových polí bez ďalšieho považovať za kvantitatívny opis chemickej reakcie. Rozširujúcou úlohou je výpočet spaľovacej entalpie etánu.

### [Cvičenie 03 – Dielsova–Alderova reakcia: výpočet reakčnej entalpie](cvicenie_03/README.md)

Tretie cvičenie sa venuje modelovaniu Dielsovej–Alderovej cykloadície 1,3-butadiénu s eténom, pri ktorej vzniká cyklohexén. Reakčná entalpia sa vypočíta dvoma prístupmi: pomocou strojovo učeného potenciálu MACE-OFF23 a semiempirickej kvantovochemickej metódy PM7 v programe MOPAC. Účastníci pripravia a optimalizujú molekulové geometrie, vyhodnotia energetické a termochemické príspevky a porovnajú výsledky s experimentálnou hodnotou. Súčasťou je aj diskusia o tom, prečo dobrá zhoda optimalizovaných dĺžok väzieb nemusí automaticky znamenať rovnako dobrú predikciu reakčnej entalpie.

### [Cvičenie 04 – Statická dipólová polarizovateľnosť molekuly H₂](cvicenie_04/README.md)

Štvrté cvičenie je zamerané na elektrickú odozvu molekuly vodíka v statickom elektrickom poli. Cieľom je vypočítať tenzor dipólovej polarizovateľnosti, jeho izotropný priemer a anizotropiu a porovnať ich s experimentálnymi údajmi. Porovnávajú sa rôzne modelovacie prístupy: potenciál MACE-MDP, semiempirické metódy MOPAC a kvantovochemické výpočty DFT a CCSD v programe NWChem. Cvičenie umožňuje diskutovať vplyv použitej metódy na predpovedanú polarizovateľnosť a rozdiel medzi statickou a optickou (dynamickou) odozvou.

### [Cvičenie 05 – Generovanie a optimalizácia konformérov molekuly pomocou Open Babel a ASE](cvicenie_05/README.md)

Piate cvičenie sa venuje konformačnému priestoru molekúl. Účastníci pomocou Open Babel vygenerujú viacero priestorových usporiadaní 1,3-butadiénu, následne ich načítajú do ASE a optimalizujú geometriu semiempirickou metódou PM7 v programe MOPAC. Výsledné energie a torzné uhly sa použijú na porovnanie konformérov a diskusiu o lokálnych a globálnych energetických minimách.

## Odporúčaný spôsob práce

1. Pred začiatkom výpočtov si prečítajte README príslušného cvičenia a jeho podadresárov.
2. Najskôr spustite dodané skripty bez úprav a oboznámte sa s ich vstupmi a výstupmi.
3. Následne skúste s pomocou AI asistenta vysvetliť jednotlivé časti kódu alebo navrhnúť konkrétnu zmenu.
4. Každú úpravu samostatne otestujte a porovnajte výsledky s pôvodným behom alebo s dostupnými referenčnými údajmi.
5. Pri vyhodnotení uveďte použitú metódu, výpočtové nastavenia, verzie softvéru a možné zdroje neistoty.

Cvičenia spolu s pridelenými úlohami poskytujú východisko na samostatné experimentovanie s molekulovými štruktúrami, výpočtovými metódami a tvorbou Python skriptov. AI nástroje slúžia ako pomoc pri práci, nie ako náhrada kontroly správnosti výpočtu a jeho interpretácie.

## Sprievodné video k cvičeniam

https://rutube.ru/video/private/10753e0552e841eefb7ccd33632e6287/?p=nscL8k1h0EDZwDwb3_a6yw

