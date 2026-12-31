# Príprava Conda prostredia a inštalácia softvéru

Táto časť opisuje prípravu samostatného výpočtového prostredia pre cvičenia z počítačového molekulového modelovania. Najskôr sa nainštaluje správca prostredí **Conda** (odporúčame distribúciu Miniconda) a vytvorí sa nové prostredie. Až následne sa doň nainštalujú potrebné programové balíky.

Nasledujúci postup je určený predovšetkým pre Linux (64-bit). Pri Windows alebo macOS vyberte na stránkach jednotlivých projektov inštalačný balík zodpovedajúci vášmu operačnému systému.

## 1. Inštalácia Minicondy

Miniconda je odľahčená distribúcia obsahujúca správcu balíkov a prostredí Conda a základné nástroje Pythonu. Umožňuje vytvárať oddelené prostredia, v ktorých môžu byť nainštalované rôzne verzie Pythonu a softvérových knižníc bez vzájomného ovplyvňovania.

1. Otvorte stránku [Miniconda – inštalácia](https://www.anaconda.com/docs/getting-started/miniconda/install) a stiahnite inštalátor pre svoj operačný systém a architektúru. Pre bežný 64-bitový Linux vyberte inštalátor Linux x86_64.
2. V termináli prejdite do adresára, do ktorého sa inštalátor stiahol, a spustite ho (názov súboru sa môže podľa verzie líšiť):

```bash
bash Miniconda3-latest-Linux-x86_64.sh
```

3. Prečítajte si licenčné podmienky a postupujte podľa pokynov inštalátora. Ak nemáte osobitný dôvod na zmenu, môžete ponechať predvolený inštalačný adresár v domovskom priečinku.
4. Ak sa inštalátor opýta, či má inicializovať Conda pre používaný shell, povoľte inicializáciu. Potom zatvorte a znovu otvorte terminál. Ak sa príkaz `conda` stále nenachádza, inicializáciu možno vykonať príkazom:

```bash
conda init
```

Po opätovnom otvorení terminálu overte inštaláciu:

```bash
conda --version
conda info
```

Aktualizujte základnú inštaláciu Conda:

```bash
conda update -n base conda
```

## 2. Vytvorenie výpočtového prostredia

Pre cvičenia vytvorte samostatné prostredie s názvom `myenv`. Použijeme Python 3.12. V aktualizovanom výpočtovom prostredí je použitá verzia Pythonu 3.12.15. Z kanála `conda-forge` nainštalujeme ASE, MOPAC a NWChem; balíky MACE a Open Babel následne doplníme cez `pip`, tak ako v zaznamenanej konfigurácii.

```bash
conda create -n myenv -c conda-forge python=3.12 pip ase mopac nwchem
```

Po dokončení inštalácie prostredie aktivujte:

```bash
conda activate myenv
```

Overte, že používate správne prostredie a verziu Pythonu:

```bash
conda info --envs
python --version
which python
```

Pri ďalšej práci vždy najskôr aktivujte toto prostredie príkazom `conda activate myenv`. Po skončení práce ho môžete deaktivovať:

```bash
conda deactivate
```

## 3. Inštalácia softvérových balíkov

### ASE – Atomic Simulation Environment

ASE je Python knižnica na vytváranie, manipuláciu a optimalizáciu atómových štruktúr a na prípravu a spracovanie výpočtov. V tomto návode sa používa ako spoločné rozhranie pre výpočtové programy.

Balík ASE sa nainštaloval už pri vytvorení prostredia. Ak ho potrebujete doinštalovať samostatne:

```bash
conda install -n myenv -c conda-forge ase
```

Overenie:

```bash
python -c "import ase; print('ASE:', ase.__version__)"
ase info
```

V zaznamenanom prostredí je ASE 3.30.0.

Dokumentácia: [ASE](https://wiki.fysik.dtu.dk/ase/).

### Open Babel

Open Babel je nástroj na konverziu a spracovanie chemických štruktúr a molekulových súborov. Poskytuje príkazový riadok `obabel` a Python rozhranie.

V použitej konfigurácii je Python balík Open Babel nainštalovaný z PyPI pomocou `pip` (vo výpise `conda list` má kanál `pypi`). Po aktivovaní prostredia `myenv` ho nainštalujte príkazom:

```bash
python -m pip install openbabel
```

Overenie príkazového nástroja:

```bash
which obabel
obabel -V
```

Príkaz `which obabel` má vypísať cestu k spustiteľnému súboru v aktívnom prostredí (napríklad `$CONDA_PREFIX/bin/obabel`). Príkaz `obabel -V` vypíše verziu Open Babel. Pri použití `obabel --version` môže program okrem informácie o verzii vypísať aj upozornenie na chýbajúci vstupný súbor a všeobecnú syntax príkazu; samotné zobrazenie verzie potvrdzuje, že sa program spustil.

Python rozhranie overte samostatne:

```bash
python -c "from openbabel import openbabel; print('Open Babel Python rozhranie je dostupné')"
```

Vo výpise prostredia je uvedený balík `openbabel` 3.2.1 z PyPI. V kontrolovanom prostredí je potvrdená aj dostupnosť príkazu `obabel` a jeho verzia 3.2.1.

Dokumentácia: [Open Babel](https://openbabel.org/docs/).

### MACE

MACE je balík na výpočty energií, síl a ďalších vlastností atómových systémov pomocou strojovo učených medziatómových potenciálov. Inštaluje sa z Python Package Index (PyPI) pomocou nástroja `pip`. Inštaláciu vykonávajte až po aktivovaní prostredia `myenv`.

```bash
python -m pip install --upgrade pip
python -m pip install mace-torch openbabel
```

MACE využíva PyTorch. Inštalačný príkaz nainštaluje potrebné závislosti; pri výpočtoch na GPU si však treba zvoliť zostavu PyTorch zodpovedajúcu použitej verzii CUDA a hardvéru podľa [oficiálnych pokynov PyTorch](https://pytorch.org/get-started/locally/).

Overenie:

```bash
python -c "import mace; print('MACE modul je dostupný')"
mace_run_train --help
```

V zaznamenanom prostredí je nainštalovaný `mace-torch` 0.3.17. Verzia sa môže pri novej inštalácii zmeniť.

Dokumentácia: [MACE](https://mace-docs.readthedocs.io/en/latest/guide/installation.html).

### MOPAC

MOPAC je program na semiempirické kvantovochemické výpočty. Aktuálna open-source verzia je dostupná aj v kanáli `conda-forge`; do prostredia `myenv` sa nainštaluje balíkom `mopac`.

```bash
conda install -n myenv -c conda-forge mopac
```

Overte, či je spustiteľný program dostupný:

```bash
which mopac
mopac
```

Spustenie bez vstupného súboru môže vypísať informácie o programe alebo upozornenie na chýbajúci vstup; na riadny test výpočtu použite vstupný súbor z príslušného cvičenia.

V zaznamenanom prostredí je MOPAC 23.2.6.

Dokumentácia a zdrojové súbory: [MOPAC](https://github.com/openmopac/mopac).

### NWChem

NWChem je program na kvantovochemické výpočty vrátane metód Hartreeho–Focka, DFT a post-Hartreeho–Fockových metód. Je dostupný ako balík `nwchem` v kanáli `conda-forge`.

```bash
conda install -n myenv -c conda-forge nwchem
```

Overte dostupnosť spustiteľného programu:

```bash
which nwchem
```

NWChem sa štandardne spúšťa nad vstupným súborom, napríklad:

```bash
nwchem vstup.nw
```

V zaznamenanom prostredí je NWChem 7.3.1.

Dokumentácia: [NWChem](https://nwchemgit.github.io/).

## 4. Aktualizácia a kontrola prostredia

Po inštalácii všetkých balíkov môžete zobraziť zoznam nainštalovaného softvéru. V referenčnom výpise prostredia boli zaznamenané tieto hlavné verzie: Python 3.12.15, ASE 3.30.0, MACE (`mace-torch`) 0.3.17, MOPAC 23.2.6, NWChem 7.3.1 a Open Babel 3.2.1. Ide o verzie z konkrétnej inštalácie; pri opakovaní príkazov sa môžu nainštalovať novšie vydania.



```bash
conda list
```

Ak chcete aktualizovať balíky spravované Condou, použite:

```bash
conda update --all
```

Aktualizácie vykonávajte uvážene. Pri výučbe a reprodukovateľných výpočtoch je vhodné zachovať funkčnú konfiguráciu prostredia a pred väčšou aktualizáciou si ju zaznamenať alebo exportovať:

```bash
conda env export --from-history > myenv_environment.yml
```

Po inštalácii spustite diagnostický skript uvedený nižšie. Ten preverí, či sú Python moduly a spustiteľné programy dostupné v práve aktivovanom prostredí.

---

# Diagnostika Conda prostredia

Skript `kontrola_conda_prostredia.py` slúži na kontrolu a dokumentáciu počítača a Conda prostredia určeného na výučbu počítačového molekulového modelovania.

## Čo skript kontroluje

- **Hardvér:** procesor, počet jadier a vlákien, frekvenciu, RAM a dostupné informácie o GPU.
- **Conda a Python:** cestu k Python interpretu, verziu Pythonu, aktívne prostredie, jeho prefix, verziu Conda a počet nainštalovaných balíkov.
- **Softvérové balíky:** ASE, Open Babel, MACE, MOPAC a NWChem. Vypíše informácie o inštalácii cez Conda/pip, dostupnosti Python modulov a spustiteľných príkazov.
- **Doplnkové kontroly:** `ase info`, `mopac --version` a závislosti dynamických knižníc pomocou `ldd`.
- **Súhrn:** tabuľku stavu kontrolovaných balíkov a informácie vhodné do dokumentácie výpočtového prostredia.

## Predpoklady

Skript je určený pre Linux a predpokladá, že príkazy `conda` a `pip` sú dostupné v premennej `PATH`. Niektoré informácie o hardvéri závisia od dostupnosti systémových nástrojov, napríklad `lscpu`, `lspci` a `nvidia-smi`.

## Spustenie

Najprv aktivujte príslušné Conda prostredie a potom v tomto adresári vykonajte:

```bash
python kontrola_conda_prostredia.py
```

Predvolene sa kontrolujú aj linknuté knižnice pomocou `ldd`. Túto časť možno vypnúť:

```bash
python kontrola_conda_prostredia.py --no-libs
```

Ak chcete uložiť výpis do súboru:

```bash
python kontrola_conda_prostredia.py > kontrola_conda_prostredia.py_logfile
```

## Vyhodnotenie

Vo výstupe skontrolujte najmä:

1. či sa používa očakávaný Python interpreter a aktívne Conda prostredie,
2. či sú ASE, Open Babel a MACE dostupné aj ako Python moduly,
3. či sú príkazy `obabel`, `mopac` a `nwchem` nájdené v `PATH`,
4. či sa pri dynamických knižniciach nevyskytujú chýbajúce závislosti,
5. či detekcia CPU, RAM a GPU zodpovedá použitému počítaču.

Skript je diagnostický nástroj. Zistenie, že balík nie je dostupný, samo osebe neznamená chybu skriptu – znamená, že daný komponent nie je v aktuálnom prostredí nainštalovaný alebo ho systém nevie nájsť.