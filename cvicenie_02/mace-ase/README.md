# Spaľovanie metánu pomocou MACE a ASE

Tento príklad ukazuje použitie modelu **MACE-MP-0** na výpočet energií a štruktúr molekúl zapojených do plynného spaľovania metánu. Model sa používa cez knižnicu **ASE (Atomic Simulation Environment)**.

## Čo skript počíta

Skript `metan-spalovanie-mace.py` pracuje so štyrmi molekulami:

- metán – \(\mathrm{CH_4}\),
- kyslík – \(\mathrm{O_2}\),
- oxid uhličitý – \(\mathrm{CO_2}\),
- voda v plynnej fáze – \(\mathrm{H_2O}\).

Optimalizuje ich geometriu, vypočíta vibračné vlastnosti a termochemické príspevky a následne zostaví reakčnú entalpiu pre rovnicu:

\[
\mathrm{CH_4(g) + 2O_2(g) \longrightarrow CO_2(g) + 2H_2O(g)}
\]

## Inštalácia a spustenie

Odporúča sa použiť samostatné virtuálne prostredie Pythonu. Potrebné balíky nainštalujte podľa požiadaviek skriptu a dokumentácie MACE/ASE. Základná inštalácia môže vyzerať takto:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install ase mace-torch torch-dftd
```

Na Windows aktivujte prostredie príkazom `.venv\\Scripts\\activate`. Inštalácia PyTorch a MACE sa môže líšiť podľa operačného systému, verzie Pythonu a dostupnosti GPU; v prípade problémov postupujte podľa aktuálnej dokumentácie projektu MACE.

Skript spustite z tohto adresára:

```bash
python metan-spalovanie-mace.py
```

Výstup môžete uložiť do súboru:

```bash
python metan-spalovanie-mace.py > metan-spalovanie-mace.log 2>&1
```

## Prečo MACE-MP-0 a nie MACE-OFF?

V tomto príklade je dôležitý kyslík v základnom **tripletovom stave**. Model MACE-OFF23 je určený predovšetkým pre uzavreté organické molekuly a nie je vhodnou voľbou na opis otvoreného tripletového stavu molekuly \(\mathrm{O_2}\). Použitý model MACE-MP-0 vychádza z výpočtov DFT, ktoré zahŕňajú spinovo polarizované konfigurácie; preto je pre tento demonstračný príklad vhodnejším východiskom.

Pozor: nastavenie spinovej degenerácie v termochemickom výpočte samo osebe nezaručuje, že použitý model správne opisuje elektronický spin. Treba skontrolovať aj spôsob, akým bol model použitý na výpočet energie kyslíka.

## Interpretácia výsledkov

V zaznamenanom výpočte MACE-MP-0 (medium) s disperznou korekciou D3 bola uvedená hodnota:

**ΔᶜH°(298 K) = −743,24 kJ·mol⁻¹.**

Experimentálna referenčná hodnota pre vznik vodnej pary je približne **−802,30 kJ·mol⁻¹**. Rozdiel je približne 59 kJ·mol⁻¹ (7,4 % vzhľadom na absolútnu referenčnú hodnotu).

Výsledok je potrebné interpretovať ako odhad na úrovni použitého modelu, nie ako univerzálnu presnosť MACE. Významnú časť odchýlky môže spôsobovať opis väzby v molekule \(\mathrm{O_2}\) na úrovni PBE, z ktorej model MACE-MP-0 vychádza. Chyba energie kyslíka sa v reakcii násobí jeho stechiometrickým koeficientom 2.

Vibračné frekvencie a nulové vibračné energie (ZPE) sú ďalším zdrojom korekcií. Pri porovnávaní treba používať rovnaký postup pre všetky štyri molekuly a jasne rozlišovať elektronickú energiu, ZPE a tepelné korekcie.

## Čo si všimnúť pri cvičení

1. Overte, či sa všetky štyri molekuly úspešne optimalizovali.
2. Skontrolujte geometriu a vibračné frekvencie, najmä degenerované módy \(\mathrm{CO_2}\) a \(\mathrm{CH_4}\).
3. Zistite, ktoré korekcie sú zahrnuté vo výslednej entalpii.
4. Porovnajte výsledok s referenčnou hodnotou a diskutujte vplyv modelu na energiu tripletového kyslíka.

## Rozširujúca úloha

Upravte skript na výpočet spaľovania etánu. Použite vyčíslenú reakciu:

\[
\mathrm{C_2H_6(g) + \tfrac{7}{2}O_2(g)
\longrightarrow 2CO_2(g) + 3H_2O(g)}
\]

Výsledok porovnajte s referenčnou hodnotou približne −1428,7 kJ·mol⁻¹ pri vzniku vodnej pary. Uveďte použité nastavenia modelu a vysvetlite hlavné zdroje odchýlky.
