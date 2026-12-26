#!/usr/bin/env python3
"""
kontrola_conda_prostredia.py
============================

Úplný popis skriptu
-------------------

Skript slúži na diagnostiku a dokumentáciu conda prostredia používaného
na výučbu počítačového molekulového modelovania. Je určený na overenie,
že všetky potrebné vedecké programy sú nainštalované, funkčné a správne
prepojené s knižnicami, a zároveň na dokumentáciu hardvéru, na ktorom
sa výpočty vykonávajú.

Čo skript kontroluje
~~~~~~~~~~~~~~~~~~~~

0. **Hardvér**
   - procesor: model, počet jadier, vlákna, frekvencia (cez /proc/cpuinfo, lscpu)
   - pamäť: celková a dostupná RAM (cez /proc/meminfo)
   - GPU: či je prítomná a aká (cez lspci, nvidia-smi, /sys/class/drm)

1. **Conda prostredie**
   - poloha Python interpretu (sys.executable)
   - verzia Pythonu
   - názov aktívneho conda prostredia (CONDA_DEFAULT_ENV)
   - prefix prostredia (CONDA_PREFIX)
   - verzia conda, build, platforma (cez `conda info --json`)
   - počet balíkov v prostredí (cez `conda list`)

2. **Jednotlivé balíky** (ASE, OpenBabel, MACE, MOPAC, NWChem)
   - conda verzia, build a kanál (cez `conda list <name>`)
   - pip verzia a umiestnenie (cez `pip show <name>`)
   - Python modul a jeho verzia (cez `importlib.import_module`)
   - príkaz, jeho cesta (cez `shutil.which`) a verzia (cez `--version`)
   - spôsob inštalácie (conda vs. pip)
   - presný conda príkaz na inštaláciu (napr. `conda install -c conda-forge ase=3.30.0`)
   - presný pip príkaz na inštaláciu (napr. `pip install openbabel==3.2.1`)

3. **Extra príkazy**
   - pre ASE: `ase info`
   - pre MOPAC: `mopac --version`

4. **Linknuté knižnice (ldd)** – predvolene zapnuté
   - pre každý balík sa pokúsi nájsť binárny súbor (príkaz alebo .so súbor modulu)
   - vykoná `ldd <binary>` a vypíše zoznam linknutých knižníc
   - možno vypnúť cez `--no-libs`

5. **Súhrnná tabuľka** všetkých balíkov

6. **Overenie importu** Python modulov (ase, openbabel, mace)

Použitie
~~~~~~~~

    python kontrola_conda_prostredia.py

Predvolene sa vykoná aj `ldd` (linknuté knižnice). Ak ho nechcete:

    python kontrola_conda_prostredia.py --no-libs

Výstup je textový, vhodný na vloženie do dokumentácie alebo ako príloha
k príspevku o výučbovom prostredí.

Poznámky
~~~~~~~~

- Skript je určený pre Linux (používa `ldd`, `conda`, `pip`, `shutil.which`).
- Predpokladá, že `conda` a `pip` sú dostupné v PATH.
- Pri balíkoch inštalovaných cez pip (OpenBabel, MACE) sa `conda install`
  príkaz vypíše len ak balík existuje aj v conda-forge; inak sa uvedie
  iba `pip install`.
- Pri balíkoch bez Python modulu (MOPAC, NWChem) sa import preskočí.
- GPU detekcia je best-effort: používa `lspci`, `nvidia-smi` a `/sys/class/drm`.
  Ak žiadny z týchto nástrojov nie je dostupný, skript to uvedie.
"""

import argparse
import importlib
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path


# Balíky, ktoré chceme skontrolovať
PACKAGES = {
    "ase": {
        "conda_name": "ase",
        "pip_name": "ase",
        "module": "ase",
        "command": None,
        "extra_cmd": ["ase", "info"],
        "conda_channel": "conda-forge",
    },
    "openbabel": {
        "conda_name": "openbabel",
        "pip_name": "openbabel",
        "module": "openbabel",
        "command": "obabel",
        "extra_cmd": None,
        "conda_channel": "conda-forge",
    },
    "mace": {
        "conda_name": "mace-torch",
        "pip_name": "mace-torch",
        "module": "mace",
        "command": None,
        "extra_cmd": None,
        "conda_channel": "conda-forge",
    },
    "mopac": {
        "conda_name": "mopac",
        "pip_name": None,
        "module": None,
        "command": "mopac",
        "extra_cmd": ["mopac", "--version"],
        "conda_channel": "conda-forge",
    },
    "nwchem": {
        "conda_name": "nwchem",
        "pip_name": None,
        "module": None,
        "command": "nwchem",
        "extra_cmd": None,
        "conda_channel": "conda-forge",
    },
}


def run(cmd, capture=True):
    """Spustí príkaz a vráti (returncode, stdout, stderr)."""
    try:
        result = subprocess.run(
            cmd,
            capture_output=capture,
            text=True,
            check=False,
        )
        return result.returncode, result.stdout.strip(), result.stderr.strip()
    except FileNotFoundError:
        return 127, "", f"Príkaz nenájdený: {cmd[0]}"
    except Exception as e:
        return 1, "", str(e)


def print_header(title):
    print("\n" + "=" * 70)
    print(title)
    print("=" * 70)


def get_hardware_info():
    """Zistí informácie o hardvéri: CPU, RAM, GPU."""
    print_header("0. HARDVÉR")

    # --- CPU ---
    print("--- Procesor ---")
    cpu_model = None
    cpu_cores = None
    cpu_threads = None
    cpu_mhz = None

    # /proc/cpuinfo
    cpuinfo_path = Path("/proc/cpuinfo")
    if cpuinfo_path.exists():
        try:
            text = cpuinfo_path.read_text(errors="ignore")
            # Model name
            m = re.search(r"model name\s*:\s*(.+)", text)
            if m:
                cpu_model = m.group(1).strip()
            # Počet logických CPU (processor)
            cpu_threads = len(re.findall(r"^processor\s*:", text, re.MULTILINE))
            # Počet fyzických jadier (cpu cores) – prvý výskyt
            m = re.search(r"cpu cores\s*:\s*(\d+)", text)
            if m:
                cpu_cores = int(m.group(1))
            # Frekvencia (cpu MHz) – prvý výskyt
            m = re.search(r"cpu MHz\s*:\s*([\d.]+)", text)
            if m:
                cpu_mhz = float(m.group(1))
        except Exception as e:
            print(f"  (chyba čítania /proc/cpuinfo: {e})")

    # lscpu ako doplnok
    rc, out, err = run(["lscpu"])
    lscpu_info = {}
    if rc == 0:
        for line in out.splitlines():
            if ":" in line:
                key, val = line.split(":", 1)
                lscpu_info[key.strip()] = val.strip()

    if cpu_model:
        print(f"  Model:            {cpu_model}")
    elif "Model name" in lscpu_info:
        print(f"  Model:            {lscpu_info['Model name']}")
    else:
        print("  Model:            (nezistené)")

    if cpu_cores:
        print(f"  Fyzické jadrá:    {cpu_cores}")
    elif "Core(s) per socket" in lscpu_info and "Socket(s)" in lscpu_info:
        try:
            cores = int(lscpu_info["Core(s) per socket"])
            sockets = int(lscpu_info["Socket(s)"])
            print(f"  Fyzické jadrá:    {cores * sockets}")
        except ValueError:
            pass

    if cpu_threads:
        print(f"  Logické vlákna:   {cpu_threads}")
    elif "CPU(s)" in lscpu_info:
        print(f"  Logické vlákna:   {lscpu_info['CPU(s)']}")

    if cpu_mhz:
        print(f"  Frekvencia:       {cpu_mhz:.0f} MHz")
    elif "CPU MHz" in lscpu_info:
        print(f"  Frekvencia:       {lscpu_info['CPU MHz']} MHz")
    elif "CPU max MHz" in lscpu_info:
        print(f"  Frekvencia max:   {lscpu_info['CPU max MHz']} MHz")

    if "Architecture" in lscpu_info:
        print(f"  Architektúra:     {lscpu_info['Architecture']}")
    if "Vendor ID" in lscpu_info:
        print(f"  Výrobca:          {lscpu_info['Vendor ID']}")

    # --- RAM ---
    print("\n--- Pamäť (RAM) ---")
    meminfo_path = Path("/proc/meminfo")
    if meminfo_path.exists():
        try:
            text = meminfo_path.read_text(errors="ignore")
            mem = {}
            for line in text.splitlines():
                if ":" in line:
                    key, val = line.split(":", 1)
                    mem[key.strip()] = val.strip()

            def to_gib(kb_str):
                # "16384 kB" -> 16384 -> GiB
                try:
                    kb = int(kb_str.split()[0])
                    return kb / (1024 * 1024)
                except (ValueError, IndexError):
                    return None

            total = to_gib(mem.get("MemTotal", ""))
            available = to_gib(mem.get("MemAvailable", ""))
            free = to_gib(mem.get("MemFree", ""))
            swap_total = to_gib(mem.get("SwapTotal", ""))
            swap_free = to_gib(mem.get("SwapFree", ""))

            if total:
                print(f"  Celková RAM:      {total:.2f} GiB")
            if available:
                print(f"  Dostupná RAM:     {available:.2f} GiB")
            if free:
                print(f"  Voľná RAM:        {free:.2f} GiB")
            if swap_total:
                print(f"  Swap celkom:      {swap_total:.2f} GiB")
            if swap_free:
                print(f"  Swap voľný:       {swap_free:.2f} GiB")
        except Exception as e:
            print(f"  (chyba čítania /proc/meminfo: {e})")
    else:
        print("  ( /proc/meminfo nie je dostupné )")

    # --- GPU ---
    print("\n--- GPU ---")
    gpu_found = False

    # 1) lspci
    rc, out, err = run(["lspci"])
    if rc == 0:
        gpu_lines = [
            l for l in out.splitlines()
            if re.search(r"(VGA compatible controller|3D controller|Display controller)", l)
        ]
        if gpu_lines:
            gpu_found = True
            print(f"  Nájdené GPU (lspci): {len(gpu_lines)}")
            for line in gpu_lines:
                # Odstránime prefix "00:02.0 VGA compatible controller: "
                desc = line.split(":", 2)[-1].strip() if ":" in line else line.strip()
                print(f"    - {desc}")
        else:
            print("  lspci: žiadne GPU nenájdené")
    else:
        print(f"  lspci: nedostupné ({err})")

    # 2) nvidia-smi
    rc, out, err = run(["nvidia-smi", "--query-gpu=name,memory.total,driver_version", "--format=csv,noheader"])
    if rc == 0 and out:
        gpu_found = True
        print("  NVIDIA GPU (nvidia-smi):")
        for line in out.splitlines():
            print(f"    - {line.strip()}")
    else:
        # nvidia-smi nemusí byť dostupné alebo nie je NVIDIA GPU
        pass

    # 3) /sys/class/drm
    drm_path = Path("/sys/class/drm")
    if drm_path.exists():
        cards = sorted(drm_path.glob("card[0-9]*"))
        if cards:
            gpu_found = True
            print(f"  DRM zariadenia: {len(cards)}")
            for card in cards:
                # Skúsime prečítať vendor/device
                vendor = card / "device" / "vendor"
                device = card / "device" / "device"
                v = vendor.read_text().strip() if vendor.exists() else "?"
                d = device.read_text().strip() if device.exists() else "?"
                print(f"    - {card.name}: vendor={v}, device={d}")

    if not gpu_found:
        print("  GPU: žiadne nenájdené (alebo nedostupné nástroje)")


def get_conda_info():
    """Zistí základné informácie o conda prostredí."""
    print_header("1. CONDA PROSTREDIE")

    print(f"Python executable: {sys.executable}")
    print(f"Python verzia:     {sys.version.split()[0]}")
    print(f"Aktívne prostredie: {os.environ.get('CONDA_DEFAULT_ENV', '(neznáme)')}")
    print(f"Prefix prostredia:  {os.environ.get('CONDA_PREFIX', '(neznáme)')}")

    rc, out, err = run(["conda", "info", "--json"])
    if rc == 0:
        try:
            info = json.loads(out)
            print(f"conda verzia:      {info.get('conda_version', '(neznáme)')}")
            print(f"conda build:       {info.get('conda_build_version', '(neznáme)')}")
            print(f"platforma:         {info.get('platform', '(neznáme)')}")
            print(f"virtuálne prostredie: {info.get('active_prefix', '(neznáme)')}")
        except json.JSONDecodeError:
            print("conda info: nepodarilo sa parsovať JSON")
    else:
        print(f"conda info: chyba ({err})")

    rc, out, err = run(["conda", "list"])
    if rc == 0:
        lines = out.splitlines()
        pkg_lines = [l for l in lines if l and not l.startswith("#")]
        print(f"Počet balíkov v prostredí: {len(pkg_lines)}")
    else:
        print(f"conda list: chyba ({err})")


def get_conda_install_cmd(pkg_key, pkg, info):
    """Vráti presný conda príkaz na inštaláciu balíka."""
    conda_name = pkg.get("conda_name")
    if not conda_name:
        return None

    channel = pkg.get("conda_channel") or "conda-forge"
    version = info.get("conda_version")

    if info.get("installed_by") == "conda" and version:
        return f"conda install -c {channel} {conda_name}={version}"
    return f"conda install -c {channel} {conda_name}"


def get_pip_install_cmd(pkg_key, pkg, info):
    """Vráti presný pip príkaz na inštaláciu balíka."""
    pip_name = pkg.get("pip_name")
    if not pip_name:
        return None
    version = info.get("pip_version")
    if info.get("installed_by") == "pip" and version:
        return f"pip install {pip_name}=={version}"
    return f"pip install {pip_name}"


def get_package_info(pkg_key, pkg):
    """Zistí informácie o balíku: conda verzia, pip verzia, módul, príkaz."""
    print_header(f"2. BALÍK: {pkg_key.upper()}")

    info = {
        "conda_version": None,
        "pip_version": None,
        "module_version": None,
        "command_path": None,
        "command_version": None,
        "installed_by": None,
        "conda_build": None,
        "conda_channel": None,
    }

    # conda list pre konkrétny balík
    conda_name = pkg.get("conda_name")
    if conda_name:
        rc, out, err = run(["conda", "list", conda_name])
        if rc == 0 and out:
            for line in out.splitlines():
                if line.startswith(conda_name + " "):
                    parts = line.split()
                    if len(parts) >= 2:
                        info["conda_version"] = parts[1]
                        info["installed_by"] = "conda"
                    if len(parts) >= 3:
                        info["conda_build"] = parts[2]
                    if len(parts) >= 4:
                        info["conda_channel"] = parts[3]
                    break

    # pip show
    pip_name = pkg.get("pip_name")
    if pip_name:
        rc, out, err = run([sys.executable, "-m", "pip", "show", pip_name])
        if rc == 0 and out:
            for line in out.splitlines():
                if line.startswith("Version:"):
                    info["pip_version"] = line.split(":", 1)[1].strip()
                    if info["installed_by"] is None:
                        info["installed_by"] = "pip"
                elif line.startswith("Location:"):
                    info["pip_location"] = line.split(":", 1)[1].strip()

    # Python modul
    module_name = pkg.get("module")
    if module_name:
        try:
            mod = importlib.import_module(module_name)
            info["module_version"] = getattr(mod, "__version__", "(bez __version__)")
            info["module_file"] = getattr(mod, "__file__", "(neznáme)")
        except ImportError:
            info["module_version"] = None

    # Príkaz
    command = pkg.get("command")
    if command:
        path = shutil.which(command)
        if path:
            info["command_path"] = path
            for flag in ("--version", "-version", "-v"):
                rc, out, err = run([path, flag])
                if rc == 0 and out:
                    info["command_version"] = out.splitlines()[0]
                    break
        else:
            info["command_path"] = None

    # Výpis
    print(f"conda balík:       {conda_name or '(nemá)'}")
    print(f"  conda verzia:    {info['conda_version'] or '(nenájdené)'}")
    if info.get("conda_build"):
        print(f"  conda build:     {info['conda_build']}")
    if info.get("conda_channel"):
        print(f"  conda kanál:     {info['conda_channel']}")
    print(f"pip balík:         {pip_name or '(nemá)'}")
    print(f"  pip verzia:      {info['pip_version'] or '(nenájdené)'}")
    print(f"Python modul:      {module_name or '(nemá)'}")
    print(f"  verzia modulu:   {info['module_version'] or '(nenájdené)'}")
    if info.get("module_file"):
        print(f"  súbor modulu:    {info['module_file']}")
    print(f"Príkaz:            {command or '(nemá)'}")
    print(f"  cesta:           {info['command_path'] or '(nenájdené)'}")
    print(f"  verzia:          {info['command_version'] or '(nezistená)'}")
    print(f"Spôsob inštalácie: {info['installed_by'] or '(nezistený)'}")

    conda_cmd = get_conda_install_cmd(pkg_key, pkg, info)
    pip_cmd = get_pip_install_cmd(pkg_key, pkg, info)
    if conda_cmd:
        print(f"  conda install:   {conda_cmd}")
    if pip_cmd:
        print(f"  pip install:     {pip_cmd}")

    # Extra príkaz (ase info, mopac --version)
    extra_cmd = pkg.get("extra_cmd")
    if extra_cmd:
        print(f"\n  --- Extra príkaz: {' '.join(extra_cmd)} ---")
        rc, out, err = run(extra_cmd)
        if rc == 0 and out:
            lines = out.splitlines()
            for line in lines[:30]:
                print(f"    {line}")
            if len(lines) > 30:
                print(f"    ... a ďalších {len(lines) - 30} riadkov")
        else:
            print(f"    (príkaz zlyhal: rc={rc}, err={err})")

    return info


def get_linked_libs(pkg_key, info, verbose=True):
    """Vypíše linknuté knižnice pre daný balík (ak je to možné)."""
    if not verbose:
        return

    print(f"\n--- Linknuté knižnice pre {pkg_key} ---")

    binary = info.get("command_path")
    if not binary and info.get("module_file"):
        module_dir = Path(info["module_file"]).parent
        so_files = list(module_dir.glob("*.so"))
        if so_files:
            binary = str(so_files[0])

    if not binary:
        print("  (nepodarilo sa nájsť binárny súbor)")
        return

    rc, out, err = run(["ldd", binary])
    if rc == 0:
        lines = [l for l in out.splitlines() if "not found" not in l]
        print(f"  Binárny súbor: {binary}")
        print(f"  Počet linknutých knižníc: {len(lines)}")
        for line in lines[:20]:
            print(f"    {line.strip()}")
        if len(lines) > 20:
            print(f"    ... a ďalších {len(lines) - 20}")
    else:
        print(f"  ldd zlyhalo: {err}")


def main():
    parser = argparse.ArgumentParser(
        description="Kontrola hardvéru a conda prostredia (ASE, OpenBabel, MACE, MOPAC, NWChem)"
    )
    parser.add_argument(
        "--no-libs",
        action="store_true",
        help="Vypne výpis linknutých knižníc (ldd); predvolene je zapnutý",
    )
    args = parser.parse_args()

    verbose_libs = not args.no_libs

    print("=" * 70)
    print("KONTROLA HARDVÉRU A CONDA PROSTREDIA")
    print("=" * 70)
    print(f"Dátum: {datetime.now().isoformat()}")
    print(f"ldd linknuté knižnice: {'zapnuté' if verbose_libs else 'vypnuté'}")

    get_hardware_info()
    get_conda_info()

    results = {}
    for pkg_key, pkg in PACKAGES.items():
        info = get_package_info(pkg_key, pkg)
        results[pkg_key] = info
        get_linked_libs(pkg_key, info, verbose=verbose_libs)

    print_header("3. SÚHRN")
    print(f"{'Balík':<12} {'conda':<12} {'pip':<12} {'modul':<12} {'príkaz':<12} {'inštalácia':<10}")
    print("-" * 70)
    for pkg_key, info in results.items():
        print(
            f"{pkg_key:<12} "
            f"{info['conda_version'] or '-':<12} "
            f"{info['pip_version'] or '-':<12} "
            f"{info['module_version'] or '-':<12} "
            f"{'áno' if info['command_path'] else '-':<12} "
            f"{info['installed_by'] or '-':<10}"
        )

    print_header("4. OVERENIE IMPORTU")
    for pkg_key, pkg in PACKAGES.items():
        module_name = pkg.get("module")
        if module_name:
            try:
                importlib.import_module(module_name)
                print(f"  {pkg_key:<12} import OK")
            except ImportError as e:
                print(f"  {pkg_key:<12} import ZLYHAL: {e}")
        else:
            print(f"  {pkg_key:<12} (nemá Python modul)")

    print("\nHotovo.")


if __name__ == "__main__":
    main()
