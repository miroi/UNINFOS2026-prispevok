# Polarizovateľnosť molekuly H₂ v programe MOPAC

Cvičenie počíta statickú dipólovú polarizovateľnosť H₂ semiempirickými metódami programu **MOPAC**, riadeného z knižnice **ASE**. Výsledky porovnáva s experimentom a ukazuje, akú časť z nich tvorí empirická korekcia.

## Teoretický základ

V slabom elektrickom poli **F** vzniká indukovaný dipólový moment. Energia molekuly sa dá rozvinúť ako

$$
E(\mathbf F) = E_0 - \boldsymbol\mu_0\cdot\mathbf F - \tfrac12\,\mathbf F^{\mathsf T}\boldsymbol\alpha\,\mathbf F - \dots
$$

kde **α** je tenzor polarizovateľnosti. Kľúčové slovo `STATIC` ho v MOPAC počíta metódou konečného poľa. Pre lineárnu molekulu má dve nezávislé zložky, α∥ (pozdĺž väzby) a α⊥ (kolmo na väzbu):

$$
\langle\alpha\rangle = \frac{\alpha_\parallel + 2\alpha_\perp}{3}, \qquad \Delta\alpha = \alpha_\parallel - \alpha_\perp
$$

## Spustenie

```bash
python polarizabilita_h2_mopac.py        # PM7
python polarizabilita_h2_mopac.py AM1    # alebo PM6, PM3, MNDO
```

Potrebné sú Python s balíkmi ASE a NumPy a príkaz `mopac` v `PATH`. Výsledky sa ukladajú do adresára `mopac_h2_polar/`, napríklad `h2_static_PM7.out`, `.summary.txt` a `.polarizability.json`.

Geometria pochádza z `ase.build.molecule("H2")` (r = 0,7372 Å) a neoptimalizuje sa v použitej metóde.

## Výsledky

Všetky polarizovateľnosti sú v Å³. Vypočítané boli v MOPAC 23.1.2.

| Metóda | ⟨α⟩ | Odchýlka od experimentu | Konštantná korekcia | Jej podiel |
|---|---|---|---|---|
| MNDO | 0,789 | +0,2 % | 0,653 | 82,8 % |
| AM1 | 0,801 | +1,8 % | 0,666 | 83,1 % |
| PM7 | 0,896 | +13,8 % | 0,811 | 90,5 % |
| PM6 | 1,049 | +33,2 % | 0,898 | 85,6 % |
| PM3 | 0,412 | −47,6 % | 0,357 | 86,6 % |

Experimentálna statická hodnota je **0,787 Å³**.

Pre PM7 navyše: α∥ = 1,066, α⊥ = 0,811 a Δα = 0,255 Å³.

## Prečo pozor na interpretáciu

Vodík má v týchto metódach iba orbitál *s*. Elektrónová hustota v H₂ sa preto môže presúvať len pozdĺž väzby a „surová“ kolmá zložka je nulová.

MOPAC diagonálne zložky tenzora dodatočne koriguje (funkcia `pol_vol` v zdrojovom kóde):

$$
\alpha_\text{kor} = C_1\,\alpha_\text{surová} + C_2 + \sum_\text{atómy} c_i
$$

Pre PM7 je C₁ = 0,445109, C₂ = 0,351109 Å³ a c<sub>H</sub> = 0,229769 Å³. Celá kolmá zložka 0,811 Å³ je teda empirická konštanta.

**Dobrá zhoda s experimentom (MNDO, AM1) neznamená, že kvantovomechanická časť dobre opisuje polarizáciu.** Na to treba bázu s polarizačnými a difúznymi funkciami, napríklad v programe NWChem.

## Experimentálne údaje

| Veličina | Hodnota | Zdroj |
|---|---|---|
| r(H–H) | 0,7414 Å | NIST CCCBDB |
| ⟨α⟩ statická | 0,787 Å³ | Olney a kol. (1997), cez CCCBDB |
| ⟨α⟩ pri 632,8 nm | 0,819 Å³ | Bridge a Buckingham (1966) |
| Δα pri 632,8 nm | 0,310 Å³ | Victor a Dalgarno (1969), model prispôsobený meraniu |

Optické hodnoty sú dynamické, preto ich so statickým výpočtom porovnávajte len orientačne.

- NIST CCCBDB: <https://cccbdb.nist.gov/exp2x.asp?casno=1333740>
- Olney a kol., *Chem. Phys.* **223** (1997) 59
- Bridge a Buckingham, *Proc. R. Soc. A* **295** (1966) 334
- Victor a Dalgarno, *J. Chem. Phys.* **50** (1969) 2535

## Zadanie

Spustite skript pre všetkých päť metód a zostavte tabuľku ⟨α⟩.

