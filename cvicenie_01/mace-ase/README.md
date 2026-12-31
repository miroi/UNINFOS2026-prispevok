# Test MACE – ASE

Skript `kontrola_mace.py` overuje použitie strojovo učeného interatomického potenciálu **MACE-MP-0** cez rozhranie knižnice ASE.

## Čo skript vykonáva

- vypíše verzie ASE, MACE a PyTorch,
- zistí umiestnenie cache a dostupných súborov modelu MACE,
- zistí, či je dostupné CUDA/GPU; aktuálny testovací kalkulátor sa však vytvára s nastavením `device="cpu"`,
- načíta model MACE-MP-0 vo variante `small`,
- vytvorí molekulu vody H₂O s mierne pozmenenou počiatočnou geometriou,
- vykoná optimalizáciu geometrie algoritmom BFGS,
- porovná výslednú geometriu s referenčnou experimentálnou geometriou a vypíše energetické a geometrické výsledky,
- uvedie čas inicializácie a výpočtu.

## Predpoklady

- aktívne Conda prostredie s Python, ASE, MACE a PyTorch,
- funkčná inštalácia balíka `mace-torch`,
- prístup k internetu pri prvom načítaní modelu, ak model ešte nie je uložený v lokálnej cache.

## Spustenie

V tomto adresári vykonajte:

```bash
python kontrola_mace.py
```

Uloženie výpisu do súboru:

```bash
python kontrola_mace.py > kontrola_mace.py_logfile
```

## Očakávaný výsledok

Skript by mal úspešne načítať kalkulátor MACE a dokončiť optimalizáciu molekuly vody. Vo výstupe sa zobrazí energia, optimalizovaná geometria a odvodené geometrické parametre. Presné číselné hodnoty a čas behu závisia od verzie softvéru a hardvéru.

## Úlohy

1. Spustite skript a zaznamenajte verzie ASE, MACE a PyTorch.
2. Overte, či sa model načítal a či sa optimalizácia dokončila.
3. Zaznamenajte výslednú energiu a geometriu molekuly vody.
4. Všimnite si, či je výpočet vykonávaný na CPU alebo či systém hlási dostupnosť GPU.
5. Modifikujte skript s pomocou nastrojov AI tak, aby vypisal subor vyslednej geometrie ako aj subor relaxacnej trajektorie(*.traj).

Ak sa skript nepodarí spustiť, skontrolujte, či je aktívne správne Conda prostredie a či sú dostupné moduly `ase`, `mace` a `torch`.
