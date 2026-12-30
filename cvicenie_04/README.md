# Cvičenie 04 – Statická dipólová polarizovateľnosť molekuly H₂

Cvičenie porovnáva výpočet statickej elektrickej dipólovej polarizovateľnosti molekuly vodíka (H₂) pomocou viacerých výpočtových prístupov. Spoločným cieľom je získať tenzor polarizovateľnosti, jeho izotropný priemer a pozdĺžnu/kolmú zložku a porovnať ich s experimentálnymi údajmi.

## Podadresáre

- [mace-ase](mace-ase/README.md) – neurónový potenciál MACE-MDP a knižnica ASE.
- [mopac-ase](mopac-ase/README.md) – semiempirické metódy programu MOPAC spúšťané cez ASE.
- [nwchem-ase](nwchem-ase/README.md) – výpočty lineárnej odozvy v programe NWChem, metódami DFT a CCSD.

## Fyzikálne veličiny

V slabom elektrickom poli indukuje molekula dipólový moment. Polarizovateľnosť opisuje odozvu dipólového momentu na elektrické pole a vo všeobecnosti je tenzorovou veličinou. Pre lineárnu molekulu H₂ sa rozlišuje zložka rovnobežná s väzbou (α∥) a kolmá zložka (α⊥). Izotropný priemer a anizotropia sú:

$$
\langle\alpha\rangle = \frac{\alpha_\parallel+2\alpha_\perp}{3},
\qquad \Delta\alpha=\alpha_\parallel-\alpha_\perp.
$$

Pri porovnávaní treba rozlišovať statickú polarizovateľnosť (nulová frekvencia) od dynamickej/optickej polarizovateľnosti pri nenulovej frekvencii.

### Získanie rovnobežnej a kolmej zložky

Programy vracajú tenzor polarizovateľnosti $3\times3$ s prvkami

$$
\alpha_{ij} = \left.\frac{\partial \mu_i}{\partial F_j}\right|_{F=0},
\qquad i,j \in \{x,y,z\}.
$$

Ak väzba H–H leží v osi $z$, tenzor je diagonálny a platí

$$
\alpha_\parallel = \alpha_{zz},
\qquad \alpha_\perp = \alpha_{xx} = \alpha_{yy}.
$$

Program však môže molekulu preorientovať (vo výstupe MOPAC leží väzba v osi $x$). Preto je bezpečnejšie použiť **vlastné hodnoty** tenzora, ktoré od orientácie molekuly nezávisia. Pre H₂ sú dve rovnaké (α⊥) a tretia, väčšia, je α∥:

```python
import numpy as np

eig = np.linalg.eigvalsh(tensor)  # vlastné hodnoty vzostupne
alpha_perp = eig[:2].mean()
alpha_par = eig[2]
```

Toto priradenie predpokladá lineárnu molekulu s α∥ > α⊥. Vo všeobecnom prípade treba α∥ určiť ako priemet na jednotkový vektor $\mathbf{n}$ v smere väzby, $\alpha_\parallel = \mathbf{n}^{T}\boldsymbol{\alpha}\,\mathbf{n}$, pričom tenzor aj $\mathbf{n}$ musia byť v tej istej súradnicovej sústave.

NWChem vypisuje vlastné hodnoty priamo v bloku `Linear Response polarizability` (riadok `Eigenvalues =` pri DFT, `Eigs =` pri CCSD). Obe verzie spracuje:

```python
import re

number = r"\s+([-\d.]+)"
m = re.search(
    r"Linear Response polarizability.*?Eig(?:s|envalues)\s*=" + 3 * number,
    text, re.DOTALL)  # text = obsah výstupného súboru NWChem
perp1, perp2, alpha_par = sorted(float(x) for x in m.groups())  # a.u.
alpha_perp = (perp1 + perp2) / 2
```

Prevod jednotiek: 1 a.u. = 0,148185 Å³.

Ak sú známe iba izotropný priemer a anizotropia, zložky sa dopočítajú zo vzťahov

$$
\alpha_\parallel = \langle\alpha\rangle + \tfrac{2}{3}\Delta\alpha,
\qquad \alpha_\perp = \langle\alpha\rangle - \tfrac{1}{3}\Delta\alpha.
$$

### Porovnanie zložiek (Å³)

| Metóda | α∥ | α⊥ | ⟨α⟩ | Δα |
|---|---:|---:|---:|---:|
| NWChem CCSD/aug-cc-pVTZ | 0,9521 | 0,6839 | 0,7733 | 0,2683 |
| NWChem B3LYP/aug-cc-pVTZ | 1,0089 | 0,7284 | 0,8219 | 0,2804 |
| MOPAC PM7 | 1,0657 | 0,8106 | 0,8957 | 0,2550 |
| MACE-MDP | 1,2566 | 0,9008 | 1,0194 | 0,3557 |
| Experiment, 632,8 nm* | 1,026 | 0,716 | 0,819 | 0,310 |

\* Dynamické hodnoty dopočítané z ⟨α⟩ a Δα; so statickými výpočtami ich možno porovnávať iba orientačne.

## Experimentálne porovnanie

Ako referenčné údaje sa v skriptoch používajú rovnovážna dĺžka väzby H–H približne 0,7414 Å a statická stredná polarizovateľnosť približne 0,787 Å³. Zdroj experimentálnych údajov: [NIST CCCBDB – H₂](https://cccbdb.nist.gov/exp2x.asp?casno=1333740).

Podrobnosti o jednotlivých metódach, spustení a interpretácii výsledkov sú uvedené v README príslušných podadresárov.
