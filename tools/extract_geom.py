#!/usr/bin/env python3
"""Wycina realne geometrii nukleotydow z struktur krystalograficznych -> static/data/geom.json.

Zrodla: 1BNA (B-DNA dodekamer) i 1EHZ (tRNA drozdzowa, 1.93 A).
Kazdy szablon = pelna reszta (fosforan + cukier + zasada), wspolrzedne w A,
znormalizowane: glikosydowy N (N9/N1) w originie, plaszczyzna pierscienia zasady
w plaszczyznie xy (normalna +z), srodek pierscienia w kierunku +x.
Wodory doklejane sa potem idealnie w builderze (struktury X-ray nie maja H).
"""
import json
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "static" / "data" / "geom.json"

# wymagane atomow reszty: cukier+fosforan (RNA z O2') i zasada per typ
SUGAR = ["P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"]
RNA_EXTRA = ["O2'"]
BASE_ATOMS = {
    "A": ["N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4"],
    "G": ["N9", "C8", "N7", "C5", "C6", "O6", "N1", "C2", "N2", "N3", "C4"],
    "C": ["N1", "C2", "O2", "N3", "C4", "N4", "C5", "C6"],
    "T": ["N1", "C2", "O2", "N3", "C4", "O4", "C5", "C7", "C6"],
    "U": ["N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6"],
}
# atomy pierscienia (do wyznaczenia plaszczyzny i srodka) + atom glikosydowy
RING = {
    "A": ["N9", "C8", "N7", "C5", "C4", "C6", "N1", "C2", "N3"],
    "G": ["N9", "C8", "N7", "C5", "C4", "C6", "N1", "C2", "N3"],
    "C": ["N1", "C2", "N3", "C4", "C5", "C6"],
    "T": ["N1", "C2", "N3", "C4", "C5", "C6"],
    "U": ["N1", "C2", "N3", "C4", "C5", "C6"],
}
GLYC = {"A": "N9", "G": "N9", "C": "N1", "T": "N1", "U": "N1"}
# 6-czlony pierścien (N1..C6) - obecny w kazdej zasadzie; jego kolejnosc atomow
# (N1->C2->N3->C4->C5->C6) daje deterministyczna normalna (Newell), uzgodniona
# z normalna SVD. Dzieki temu szablon puryn i pirimidyn maja uklad wewnetrzny
# wzgledem siebie zgodny z krystalografia (cukier po przeciwnej stronie plaszczyzny
# pierscienia dla puryn, po drugiej dla pirimidyn - realna chemia N9 vs N1).
RING6 = ["N1", "C2", "N3", "C4", "C5", "C6"]

def newell(pts):
    """Normalna plaszczyzny wielokata zaleznego od kolejnosci wierzchołkow (pts)."""
    n = np.zeros(3)
    m = len(pts)
    for i in range(m):
        p0, p1 = pts[i], pts[(i + 1) % m]
        n[0] += (p0[1] - p1[1]) * (p0[2] + p1[2])
        n[1] += (p0[2] - p1[2]) * (p0[0] + p1[0])
        n[2] += (p0[0] - p1[0]) * (p0[1] + p1[1])
    return n / np.linalg.norm(n)
# polaczenia reszty po nazwach atomow (mostek + cukier + pierscien + podstawniki)
BB = [("P", "OP1"), ("P", "OP2"), ("P", "O5'"), ("O5'", "C5'"), ("C5'", "C4'"),
      ("C4'", "O4'"), ("O4'", "C1'"), ("C1'", "C2'"), ("C2'", "C3'"), ("C3'", "C4'"),
      ("C3'", "O3'")]
BB_RNA = BB + [("C2'", "O2'")]
PUR_B = [("N1", "C2"), ("C2", "N3"), ("N3", "C4"), ("C4", "C5"), ("C5", "C6"), ("C6", "N1"),
         ("C4", "N9"), ("N9", "C8"), ("C8", "N7"), ("N7", "C5")]
PYR_B = [("N1", "C2"), ("C2", "N3"), ("N3", "C4"), ("C4", "C5"), ("C5", "C6"), ("C6", "N1")]
RING_B = {"A": PUR_B, "G": PUR_B, "C": PYR_B, "T": PYR_B, "U": PYR_B}
SUB_B = {"A": [("C6", "N6")], "G": [("C6", "O6"), ("C2", "N2")],
         "C": [("C2", "O2"), ("C4", "N4")], "T": [("C2", "O2"), ("C4", "O4"), ("C5", "C7")],
         "U": [("C2", "O2"), ("C4", "O4")]}

# wodory: atom -> typy (ch1/ch2/ch3/nh2/oh1). N-glikosydowy H tylko w wolnej zasadzie.
HS = {
    "A": {"C2": ["ch1"], "C8": ["ch1"], "N6": ["nh2"]},
    "G": {"C8": ["ch1"], "N2": ["nh2"]},
    "C": {"C5": ["ch1"], "C6": ["ch1"], "N4": ["nh2"]},
    "T": {"C6": ["ch1"], "C7": ["ch3"]},
    "U": {"C5": ["ch1"], "C6": ["ch1"]},
}
SUGAR_HS = {"C1'": ["ch1"], "C2'": ["ch2"], "C3'": ["ch1"], "C4'": ["ch1"], "C5'": ["ch2"]}
SUGAR_HS_RNA = {"C1'": ["ch1"], "C2'": ["ch1"], "C3'": ["ch1"], "C4'": ["ch1"],
                "C5'": ["ch2"], "O2'": ["oh1"]}

def perp_basis(a):
    """Dwa unitory prostopadle do osi a (b1 x b2 = a) - bazaz do azymutu."""
    tmp = np.array([1.0, 0.0, 0.0]) if abs(a[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    b1 = np.cross(a, tmp)
    b1 /= np.linalg.norm(b1)
    return b1, np.cross(a, b1)

def res_glyns(struct):
    """(chain.id, resnr) -> (pozycja glikosydowego N, litera) dla reszt DNA."""
    out = {}
    for model in struct:
        for chain in model:
            for res in chain:
                nm = res.resname.strip()
                if res.id[0] != " " or nm[0] != "D" or nm[1] not in GLYC:
                    continue
                gly = GLYC[nm[1]]
                if gly in res:
                    out[(chain.id, res.id[1])] = (res[gly].coord, nm[1])
    return out

def helix_axis(struct):
    """Osc helisy z SVD przez centers par zasad Watsona-Cicka (A(k)-B(25-k)).
    Najwieksza singularna = kierunek osi; znak: a_z > 0."""
    gly = res_glyns(struct)
    cen = np.array([(g + gly[("B", 25 - n)][0]) / 2
                    for (ch, n), (g, _) in gly.items() if ch == "A" and ("B", 25 - n) in gly])
    c = cen.mean(axis=0)
    _, _, vt = np.linalg.svd(cen - c)
    a = vt[0]
    if a[2] < 0:
        a = -a
    return c, a

def helix_params(struct, axis_c, axis_a):
    """Parametry scruby z 1BNA: twist [deg/bp], rise [A/bp], groove [deg], rA/rB [A].
    Znaki wg osi krystalu (a ~ +z); nitka A = chain A (1-12), B = chain B (13-24)."""
    b1, b2 = perp_basis(axis_a)
    gly = res_glyns(struct)
    def cyl(p):
        rad = p - axis_c - axis_a * np.dot(p - axis_c, axis_a)
        return np.arctan2(rad @ b2, rad @ b1), np.linalg.norm(rad), np.dot(p - axis_c, axis_a)
    unwrap = lambda d: (d + np.pi) % (2 * np.pi) - np.pi
    A = {n: cyl(gly[("A", n)][0]) for (ch, n) in gly if ch == "A"}
    B = {n: cyl(gly[("B", n)][0]) for (ch, n) in gly if ch == "B"}
    kA = sorted(A)
    twist = [unwrap(A[j][0] - A[i][0]) for i, j in zip(kA, kA[1:])]
    rise = [A[j][2] - A[i][2] for i, j in zip(kA, kA[1:])]
    groove = [unwrap(B[25 - k][0] - A[k][0]) for k in kA if 25 - k in B]
    deg = 180 / np.pi
    return {
        "twist": round(float(np.mean(twist)) * deg, 2),
        "rise": round(float(np.mean(rise)), 3),
        "groove": round(float(np.mean(groove)) * deg, 2),
        "rA": round(float(np.mean([A[k][1] for k in kA])), 3),
        "rB": round(float(np.mean([B[k][1] for k in B])), 3),
    }

def helical_frame(gly, axis_c, axis_a):
    """Ramka helisy reszty: origin glyN, x^ = inward radial (ku osi), y^ = a x x^, z^ = a.
    Zwraca macierz R (wiersze = nowe osy w ukladzie krystalu)."""
    foot = axis_c + axis_a * np.dot(gly - axis_c, axis_a)   # stopa prostopadlej z gly na os
    x = foot - gly                                          # ku osi = wnetrze (ku partnerowi)
    x = x / np.linalg.norm(x)
    y = np.cross(axis_a, x)
    return np.array([x, y, axis_a])

def normalize(coords, letter, helix=None):
    """coords: dict name->np.array. helix=(axis_c, axis_a) -> helical-frame
    (origin glyN, x^ inward radial, y^ = a x x^, z^ = osc). Bez helix: ring-frame
    (normalna pierscienia Newella jako +z) - tylko RNA (tRNA nie jest prostym bulajiem)."""
    gly = coords[GLYC[letter]]
    pts = {k: v - gly for k, v in coords.items()}
    if helix is not None:
        R = helical_frame(gly, helix[0], helix[1])
        return {k: R @ v for k, v in pts.items()}, R
    ring = np.array([pts[n] for n in RING[letter]])
    cen = ring.mean(axis=0)
    # normalna plaszczyzny pierscienia (SVD: najmniejsza singularna)
    _, _, vt = np.linalg.svd(ring - cen)
    nrm = vt[2]
    # deterministyczny znak: uzgodnij z normalna Newella 6-pierscienia (N1..C6),
    # inaczej znak zalezy od orientacji reszty w krystalu i szablon wychodzi odwrócony
    r6 = np.array([pts[n] for n in RING6])
    if np.dot(nrm, newell(r6 - r6.mean(axis=0))) < 0:
        nrm = -nrm
    # kierunek +x: srodek pierwscienia rzutowany na plaszczyzne
    xdir = cen - nrm * np.dot(cen, nrm)
    xdir /= np.linalg.norm(xdir)
    ydir = np.cross(nrm, xdir)          # prawostronny: xdir x ydir = nrm
    R = np.array([xdir, ydir, nrm])     # wiersze = nowe osy w starym ukladzie
    return {k: R @ v for k, v in pts.items()}, R

def find_residue(parser, path, resname, required):
    """Pierwsza reszta o podanej nazwie majaca wszystkie wymagane atomy."""
    for model in parser.get_structure("x", path):
        for chain in model:
            for res in chain:
                if res.resname.strip() != resname:
                    continue
                names = {a.name for a in res}
                if all(r in names for r in required):
                    return res
    return None


def build_template(res, letter, is_rna, helix=None):
    extra = RNA_EXTRA if is_rna else []
    required = SUGAR + extra + BASE_ATOMS[letter]
    coords = {a.name: a.coord for a in res if a.name in required}
    missing = [r for r in required if r not in coords]
    if missing:
        raise SystemExit(f"brakuje atomow {missing} w {letter}")
    coords, _ = normalize(coords, letter, helix)
    order = [n for n in SUGAR + extra if n in coords]
    order += [n for n in BASE_ATOMS[letter] if n in coords]
    atoms = [{"name": n, "el": n[0], "xyz": [round(float(c), 4) for c in coords[n]]} for n in order]
    idx = {n: i for i, n in enumerate(order)}
    bond_names = (BB_RNA if is_rna else BB) + RING_B[letter] + SUB_B[letter]
    bond_names = bond_names + [("C1'", GLYC[letter])]
    bonds = [[idx[a], idx[b]] for a, b in bond_names if a in idx and b in idx]
    hs = {}
    for n, types in (SUGAR_HS_RNA if is_rna else SUGAR_HS).items():
        if n in idx:
            hs[str(idx[n])] = types
    for n, types in HS[letter].items():
        if n in idx:
            hs[str(idx[n])] = types
    return {"atoms": atoms, "bonds": bonds, "hs": hs, "nBackbone": len(SUGAR) + len(extra)}

def main():
    parser = PDBParser(QUIET=True)
    dna_path = str(HERE / "1BNA.pdb")
    rna_path = str(HERE / "1EHZ.pdb")
    out = {"dna": {}, "rna": {}}
    # DNA: helical-frame szablony (wzgledem osi helisy) + parametry scruby
    dna_struct = parser.get_structure("x", dna_path)
    axis_c, axis_a = helix_axis(dna_struct)
    hel = helix_params(dna_struct, axis_c, axis_a)
    for letter in ["A", "T", "C", "G"]:
        res = find_residue(parser, dna_path, "D" + letter, SUGAR + BASE_ATOMS[letter])
        assert res, f"brak reszty D{letter} w 1BNA"
        out["dna"][letter] = build_template(res, letter, False, helix=(axis_c, axis_a))
    # RNA: ring-frame (tRNA nie jest prostym bulajem; builder jednorzynowy wzdlt pts)
    for letter in ["A", "U", "C", "G"]:
        res = find_residue(parser, rna_path, letter, SUGAR + RNA_EXTRA + BASE_ATOMS[letter])
        assert res, f"brak reszty {letter} w 1EHZ"
        out["rna"][letter] = build_template(res, letter, True)
    out["helix"] = hel
    OUT.write_text(json.dumps(out, indent=1))
    print("zapisano", OUT)
    print("helix:", hel, " axis:", np.round(axis_a, 3))
    for grp in ("dna", "rna"):
        for letter, t in out[grp].items():
            nh = sum(len(v) for v in t["hs"].values())
            print(f"{grp} {letter}: atoms={len(t['atoms'])} bonds={len(t['bonds'])} H-spec={nh}")


if __name__ == "__main__":
    main()
