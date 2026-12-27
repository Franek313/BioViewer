// ---------- atomowy widok DNA/RNA: realne geometrii nukleotydow z PDB ----------
// Szablony z tools/extract_geom.py (1BNA B-DNA, 1EHZ tRNA): pelna reszta
// (fosforan + cukier + zasada) w A, znormalizowana: N-glikosydowy w originie,
// plaszczyzna pierscienia zasady = xy (normalna +z), srodek pierscienia w +x.
// Kazdy nukleotyd ukldany sztywno w helisie; wodory doklejane idealnie.
import * as THREE from 'three';
const V = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
const COMP = { A: 'T', T: 'A', C: 'G', G: 'C' };

export const ATOM = {
  C: { r: 0.77, col: 0x8b97a3 },
  N: { r: 0.75, col: 0x4f7fe8 },
  O: { r: 0.73, col: 0xe8544f },
  P: { r: 1.10, col: 0xf0a03c },
  H: { r: 0.37, col: 0xeef2f5 },
};

// --- doklejanie wodorow (struktury X-ray nie maja H) ---
const HLEN = { C: 1.09, N: 1.01, O: 0.97 };   // dlugosci X-H [A]
const TET = Math.acos(-1 / 3);                // kat tetraedryczny ~109.47 st
const nrm = (v) => { const l = v.length() || 1; return v.clone().multiplyScalar(1 / l); };
// obrot wektora v okolo osi n (Rodrigues)
function rotAxis(v, th, n) {
  const c = Math.cos(th), s = Math.sin(th);
  return v.clone().multiplyScalar(c)
    .add(n.clone().cross(v).multiplyScalar(s))
    .add(n.clone().multiplyScalar(n.dot(v) * (1 - c)));
}

// addHs: dokleja wodory zgodnie ze specyjami szablonu (hs: idx template -> typy).
// atoms: globalna lista; gIdx: idx template -> idx globalnego atomu; tpl: szablon (bonds).
// hideH ukrywa C-H (ch1/ch2/ch3); N-H/O-H (nh2/oh1) zostaja. ringN: normalna plaszczyzny
// pierscienia w scenie (dla rozkladu nh2 w plaszczyznie). pozycje atomow sa w jednostkach
// sceny, dlugosci X-H w A - mnozymy przez bs (template scale).
function addHs(atoms, bonds, gIdx, tpl, hideH, ringN, bs) {
  const heavy = (ti) => {                       // pozycje sciane sasiadow ciezkich ti
    const out = [];
    for (const [a, b] of tpl.bonds) {
      if (a === ti) out.push(atoms[gIdx[b]].p);
      else if (b === ti) out.push(atoms[gIdx[a]].p);
    }
    return out;
  };
  const bisect = (pp, ns) => {                  // kierunek od origina odchodacy od sasiadow
    const s = new THREE.Vector3();
    for (const q of ns) s.add(nrm(q.clone().sub(pp)));
    return s.lengthSq() > 1e-6 ? nrm(s.multiplyScalar(-1)) : V(0, 1, 0);
  };
  for (const key of Object.keys(tpl.hs)) {
    const ti = +key, pp = atoms[gIdx[ti]].p;
    const ns = heavy(ti);
    const el = atoms[gIdx[ti]].el;
    for (const type of tpl.hs[key]) {
      const chType = type === 'ch1' || type === 'ch2' || type === 'ch3';
      if (hideH && chType) continue;
      const len = HLEN[el] || 1.0;
      const dirs = [];
      if (type === 'ch1' || type === 'oh1' || type === 'nh1') {
        dirs.push(bisect(pp, ns));
      } else if (type === 'ch3') {              // metyl: 3 H tetraedrycznie wokolo wiazania C-X
        const ax = nrm(ns[0].clone().sub(pp));
        let p1 = new THREE.Vector3().crossVectors(ax, V(0, 0, 1));
        if (p1.lengthSq() < 1e-6) p1 = new THREE.Vector3().crossVectors(ax, V(1, 0, 0));
        p1.normalize();
        const p2 = new THREE.Vector3().crossVectors(ax, p1);
        for (let k = 0; k < 3; k++) {
          const ph = (k * 2 * Math.PI) / 3;
          dirs.push(nrm(ax.clone().multiplyScalar(-1 / 3)
            .add(p1.clone().multiplyScalar(Math.cos(ph) * 0.9428))
            .add(p2.clone().multiplyScalar(Math.sin(ph) * 0.9428))));
        }
      } else if (type === 'ch2') {              // CH2: 2 H symetrycznie (/kat H-C-H = TET)
        const n1 = nrm(ns[0].clone().sub(pp)), n2 = nrm(ns[1].clone().sub(pp));
        const a = nrm(new THREE.Vector3().crossVectors(n1, n2));
        const s = nrm(n1.clone().add(n2));
        const ca = Math.cos(TET / 2), sa = Math.sin(TET / 2);
        dirs.push(nrm(s.clone().multiplyScalar(-ca).add(a.clone().multiplyScalar(sa))));
        dirs.push(nrm(s.clone().multiplyScalar(-ca).add(a.clone().multiplyScalar(-sa))));
      } else if (type === 'nh2') {              // amin: 2 H w plaszczyznie pierscienia, +/-120 st
        const v = nrm(ns[0].clone().sub(pp));   // N->C (w głąb pierscienia)
        dirs.push(rotAxis(v, (2 * Math.PI) / 3, ringN));
        dirs.push(rotAxis(v, (-2 * Math.PI) / 3, ringN));
      }
      for (const d of dirs) {
        const h = pp.clone().addScaledVector(d, len * bs);
        bonds.push([pp, h]);
        atoms.push({ el: 'H', p: h });
      }
    }
  }
}

// double bonds [atomA, atomB] po nazwach — standardowe struktury Kekulégo (PDB nie
// przechowuje rzędów wiązań, więc specyfikujemy je ręcznie). Tautomery biologiczne:
// N-glikosydowy (A/G: N9, C/T: N1) zawsze na wiązaniu pojedynczym; zestawy spójne
// z mapami NH (donory) i HB_PAIR (pary Watsona-Cicka). Zweryfikowane walencyjnie.
const DBN = {
  A: [['C2', 'N3'], ['C4', 'C5'], ['C6', 'N1'], ['N7', 'C8']],
  T: [['C5', 'C6'], ['C2', 'O2'], ['C4', 'O4']],
  U: [['C5', 'C6'], ['C2', 'O2'], ['C4', 'O4']],
  G: [['C2', 'N3'], ['C4', 'C5'], ['C6', 'O6'], ['N7', 'C8']],
  C: [['C2', 'O2'], ['C4', 'N3'], ['C5', 'C6']],
};

// donory N-H par Watsona-Cicka: szablony X-ray nie mają H, więc specyfikujemy je tu
// (nh1 = 1 H na pierścieniowym N, nh2 = amin — 2 H symetrycznie); zostają przy Hide H
const NH = {
  A: { N6: 'nh2' }, T: { N3: 'nh1' }, U: { N3: 'nh1' },
  G: { N1: 'nh1', N2: 'nh2' }, C: { N4: 'nh2' },
};

// odizolowana zasada (etap TEST): szkielet z szablonu PDB + wodory, wyśrodkowana
export function buildBase(letter, opt = {}) {
  const hideH = opt.hideH ?? false;
  const bs = opt.bs ?? 0.30;
  const tpl = opt.geom.dna[letter] || opt.geom.rna[letter];
  const nb = tpl.nBackbone;
  const atoms = [], gIdx = {}, posBonds = [], conn = [], hs = {};
  let cx = 0, cy = 0, cz = 0, n = 0;
  for (let i = nb; i < tpl.atoms.length; i++) {
    const a = tpl.atoms[i];
    gIdx[i] = atoms.length;
    atoms.push({ el: a.el, p: V(a.xyz[0], a.xyz[1], a.xyz[2]) });
    cx += a.xyz[0]; cy += a.xyz[1]; cz += a.xyz[2]; n++;
  }
  cx /= n; cy /= n; cz /= n;
  for (const a of atoms) a.p.sub(V(cx, cy, cz)).multiplyScalar(bs);
  const dbl = new Set();
  for (const [x, y] of DBN[letter] || []) { dbl.add(x + '|' + y); dbl.add(y + '|' + x); }
  for (const [a, b] of tpl.bonds) {
    if (a >= nb && b >= nb) {
      conn.push([a, b]);
      if (!dbl.has(tpl.atoms[a].name + '|' + tpl.atoms[b].name))   // podwójne: dwie linie niżej, wycentrowane na osi
        posBonds.push([atoms[gIdx[a]].p, atoms[gIdx[b]].p]);
    }
  }
  for (const key of Object.keys(tpl.hs)) {
    const ti = +key;
    if (ti >= nb) hs[ti] = [...tpl.hs[key]];             // kopia tablic (nie referencje do szablonu!)
  }
  hs[nb] = [...(hs[nb] || []), 'nh1'];            // N-glikosydowy H (wolna zasada; w DNA zajmuje go cukier)
  for (const [name, type] of Object.entries(NH[letter] || {})) {
    const ti = tpl.atoms.findIndex((a) => a.name === name);
    if (ti < nb) continue;
    const arr = hs[ti] || (hs[ti] = []);                   // bez duplikatow (szablon moe miec juz ten typ)
    if (!arr.includes(type)) arr.push(type);
  }
  addHs(atoms, posBonds, gIdx, { bonds: conn, hs }, hideH, V(0, 0, 1), bs);   // bs: atomy już przeskalowane; X-H w Å -> scena
  const byName = {};
  tpl.atoms.forEach((a, i) => { if (i >= nb) byName[a.name] = gIdx[i]; });
  for (const [na, nb2] of DBN[letter] || []) {
    if (byName[na] === undefined || byName[nb2] === undefined) continue;
    const p1 = atoms[byName[na]].p, p2 = atoms[byName[nb2]].p;
    const d = p2.clone().sub(p1).normalize();
    const off = new THREE.Vector3(-d.y, d.x, 0).multiplyScalar(0.055);   // para ±0.055 = wycentrowana na osi wiązania
    posBonds.push([p1.clone().add(off), p2.clone().add(off)]);
    posBonds.push([p1.clone().sub(off), p2.clone().sub(off)]);
  }
  return makeMeshes(atoms, posBonds, []);
}

// ---------- para A-T (etap TEST): realna geometria krystalowa ----------
// Para Watsona-Cicka A-T z 1BNA (DA5 + DTB20); plaszczyzna pary = xy (kamera patrzy
// prosto), adenina po lewej (-x), tymina po prawej (+x). H-bondy krystalowe:
// N1...N3 = 2.70 A, N6...O4 = 2.91 A. Coords [x,y,z] w A; conectivity + spec. H z
// szablonow geom.json (dopasowane po nazwach atomow). Pozycje glikosydowe (N9/N1) =
// pominiety cukier, bez wodoru (jak w DNA). Wyrodkowywane na centroid w ponizszej fn.
const AT_PAIR = {
  A: { N9: [-4.356, -0.313, 0.110], C8: [-4.711, -1.609, -0.156], N7: [-3.655, -2.435, -0.247], C5: [-2.599, -1.621, -0.046], C6: [-1.197, -1.876, -0.009], N6: [-0.675, -3.122, -0.187], N1: [-0.391, -0.837, 0.211], C2: [-0.911, 0.378, 0.397], N3: [-2.188, 0.750, 0.393], C4: [-2.986, -0.322, 0.159] },
  T: { N1: [4.356, 0.313, -0.110], C2: [2.996, 0.376, -0.091], O2: [2.409, 1.451, -0.246], N3: [2.300, -0.787, 0.064], C4: [2.909, -2.002, 0.187], O4: [2.191, -2.996, 0.314], C5: [4.303, -2.049, 0.160], C7: [5.044, -3.346, 0.275], C6: [5.020, -0.868, 0.008] },
};

// buduje pare A-T jako izolowana strukture (etap TEST). Zwraca grupe meshow;
// userData.anchors = { A, T, hb[] } (centroidy zasad + srodki H-bondow) do etykiet.
export function buildATPair(geom, opt = {}) {
  const hideH = opt.hideH ?? false;
  const bs = opt.bs ?? 0.30;
  const atoms = [], posBonds = [], hbs = [];
  const gi = { A: {}, T: {} };                 // indeks szablonu -> indeks globalny atomu
  const nm = { A: {}, T: {} };                 // nazwa atomu -> indeks globalny
  const conn = { A: [], T: [] };               // conectityn pierscienia (bez mostka)
  const raw = [];
  for (const L of ['A', 'T']) {
    const tpl = geom.dna[L], nb = tpl.nBackbone;
    for (let ti = nb; ti < tpl.atoms.length; ti++) {
      const name = tpl.atoms[ti].name;
      const c = AT_PAIR[L][name];
      if (!c) continue;
      raw.push({ L, ti, name, el: tpl.atoms[ti].el, p: V(c[0], c[1], c[2]) });
    }
    for (const [a, b] of tpl.bonds) if (a >= nb && b >= nb) conn[L].push([a, b]);
  }
  let cx = 0, cy = 0, cz = 0;
  for (const r of raw) { cx += r.p.x; cy += r.p.y; cz += r.p.z; }
  cx /= raw.length; cy /= raw.length; cz /= raw.length;
  for (const r of raw) {
    r.gi = atoms.length;
    atoms.push({ el: r.el, p: r.p.clone().sub(V(cx, cy, cz)).multiplyScalar(bs) });
    gi[r.L][r.ti] = r.gi;
    nm[r.L][r.name] = r.gi;
  }
  // wiazania pojedyncze (conectityn szablonu); podwójne rysowane liniami nizej
  const dbl = { A: new Set(), T: new Set() };
  for (const L of ['A', 'T'])
    for (const [x, y] of DBN[L] || []) { dbl[L].add(x + '|' + y); dbl[L].add(y + '|' + x); }
  for (const L of ['A', 'T']) {
    const tpl = geom.dna[L];
    for (const [a, b] of conn[L]) {
      if (dbl[L].has(tpl.atoms[a].name + '|' + tpl.atoms[b].name)) continue;
      posBonds.push([atoms[gi[L][a]].p, atoms[gi[L][b]].p]);
    }
  }
  // wiazania podwójne: dwie rownolegle linie +/-0.055 w plaszczyzne pierscienia (xy)
  for (const L of ['A', 'T'])
    for (const [x, y] of DBN[L] || []) {
      const ia = nm[L][x], ib = nm[L][y];
      if (ia === undefined || ib === undefined) continue;
      const p1 = atoms[ia].p, p2 = atoms[ib].p;
      const d = p2.clone().sub(p1).normalize();
      const off = new THREE.Vector3(-d.y, d.x, 0).multiplyScalar(0.055);
      posBonds.push([p1.clone().add(off), p2.clone().add(off)]);
      posBonds.push([p1.clone().sub(off), p2.clone().sub(off)]);
    }
  // wodory: specyfikacja szablonu (C-H; A N6 ma juz nh2) + donory NH bez duplikatow;
  // pozycje glikosydowe (N9/N1) bez H - w DNA zajmuje je cukier
  const ringN = V(0, 0, 1);
  for (const L of ['A', 'T']) {
    const tpl = geom.dna[L], nb = tpl.nBackbone;
    const hs = {};
    for (const key of Object.keys(tpl.hs)) {
      const ti = +key;
      if (ti >= nb) hs[ti] = [...tpl.hs[key]];
    }
    for (const [name, type] of Object.entries(NH[L] || {})) {
      const ti = tpl.atoms.findIndex((a) => a.name === name);
      if (ti < nb) continue;
      const arr = hs[ti] || (hs[ti] = []);
      if (!arr.includes(type)) arr.push(type);
    }
    addHs(atoms, posBonds, gi[L], { bonds: conn[L], hs }, hideH, ringN, bs);
  }
  // H-bondy Watsona-Cicka jako N-H...acceptor (mostek N-H-N / N-H-O): wodor donora
  // ustawiamy dokladnie na linii N(donor)...acceptor; cylinder H-bonda idzie od H do
  // acceptora (wiazanie N-H rysuje juz addHs). Donor = strona pary z donorem N-H wg NH.
  for (const [na, nb2] of HB_PAIR.AT) {
    const aA = atoms[nm.A[na]], aT = atoms[nm.T[nb2]];   // atomy (nie same pozycje - trzeba el)
    const dA = !!NH.A[na], dB = !!NH.T[nb2];
    const dd = dA ? aA : dB ? aT : aA;
    const pd = dd.p, pacc = (dA ? aT : aA).p;
    const ph = pd.clone().addScaledVector(pacc.clone().sub(pd).normalize(), HLEN[dd.el] * bs);
    let best = null, bd = Infinity;
    for (const at of atoms)
      if (at.el === 'H' && at.p.distanceToSquared(pd) < (HLEN.N * bs * 1.6) ** 2) {
        const d2 = at.p.distanceToSquared(ph);
        if (d2 < bd) { bd = d2; best = at; }
      }
    if (best) best.p.copy(ph);       // wiazanie [pp, h] dzieli referencje wektora - aktualizuje sie samo
    hbs.push([best ? best.p : pd, pacc]);
  }
  const g = makeMeshes(atoms, posBonds, hbs);
  const cen = (L) => {
    const v = new THREE.Vector3();
    let n = 0;
    for (const name of Object.keys(nm[L])) { v.add(atoms[nm[L][name]].p); n++; }
    return v.multiplyScalar(1 / n);
  };
  g.userData.anchors = {
    A: cen('A'), T: cen('T'),
    hb: hbs.map(([p1, p2]) => p1.clone().add(p2).multiplyScalar(0.5)),
  };
  return g;
}
// ---------- builderzy: szablon PDB -> helisa ----------
// Szablon (geom.json): pelna reszta w A, N-glikosydowy w originie, +x ku osi (partner),
// 5'->3' w -z. W scenie: +x -> u (ku osi), +y -> v (styczny), +/-z -> +/-y.
// Nitki antyrównoległe: nitka 0 (5' na dole, rosnie w +y) dostaje szablon obrócony
// o 180 st okolo u (v->-v, +z->-y); nitka 1 (5' na gorze, malaje w y) bez obrotu.
// Weryfikacja na 1BNA: mostki 1.4-2.8 A, pary WC 2.9-3.5 A, glyN..glyN 8.8 A.
// Mostek: P(i) - O3'(i-1) (nitka 0, 5'->3' w +y); nitka 1: P(i) - O3'(i+1).
const HB_PAIR = {
  AT: [['N1', 'N3'], ['N6', 'O4']],
  GC: [['N1', 'N3'], ['N2', 'O2'], ['O6', 'N4']],   // dontory: G(N1-H), G(N2-H2), C(N4-H2->G O6); zmerzone na 1BNA
};
const PUR = (l) => l === 'A' || l === 'G';

// umieszcza szablony reszt w ramkach frame(i,s); zwraca dane do mostka/H-bondow
function placeResidues(seq, letters, geom, grp, frame, n, opt) {
  const hideH = opt.hideH ?? false;
  const bs = opt.bs ?? 0.30;
  const atoms = [], bonds = [];
  const addA = (el, p) => (atoms.push({ el, p }), atoms.length - 1);
  const link = (a, b) => bonds.push([atoms[a].p, atoms[b].p]);
  const res = [];
  for (let i = 0; i < n; i++) {
    res.push([]);
    const strands = grp === 'dna' ? [0, 1] : [0];
    for (const s of strands) {
      const f = frame(i, s);
      const letter = letters ? letters[i] : (s === 0 ? seq[i] : COMP[seq[i]]);
      const tpl = geom[grp][letter];
      const gIdx = {}, nameIdx = {};
      tpl.atoms.forEach((a, ti) => {
        nameIdx[a.name] = ti;
        const [x, y2, z] = a.xyz;
        const p = f.anchor.clone()
          .addScaledVector(f.u, x * bs)
          .addScaledVector(f.v, y2 * bs)
          .addScaledVector(f.w, z * bs);
        gIdx[ti] = addA(a.el, p);
      });
      const dbl = new Set((DBN[letter] || []).flatMap(([x, y]) => [x + '|' + y, y + '|' + x]));
      for (const [a, b] of tpl.bonds) {
        if (dbl.has(tpl.atoms[a].name + '|' + tpl.atoms[b].name)) continue;  // podwójne: dwie linie niżej
        link(gIdx[a], gIdx[b]);
      }
      for (const [x, y] of DBN[letter] || []) {                               // podwójne: linie równoległe ±0.055 w płaszczyźnie pierścienia (normalna f.w)
        const ia = nameIdx[x], ib = nameIdx[y];
        if (ia === undefined || ib === undefined) continue;
        const p1 = atoms[gIdx[ia]].p, p2 = atoms[gIdx[ib]].p;
        const off = new THREE.Vector3().crossVectors(f.w, p2.clone().sub(p1).normalize()).multiplyScalar(0.055);
        bonds.push([p1.clone().add(off), p2.clone().add(off)]);
        bonds.push([p1.clone().sub(off), p2.clone().sub(off)]);
      }
      const hs = {};                                      // kopia tablic (nie referencje do szablonu!)
      for (const key of Object.keys(tpl.hs)) hs[key] = [...tpl.hs[key]];
      for (const [name, type] of Object.entries(NH[letter] || {}))
        if (nameIdx[name] !== undefined) {                 // szablon moe miec juz ten typ (A N6, C N4, G N2)
          const arr = hs[nameIdx[name]] || (hs[nameIdx[name]] = []);
          if (!arr.includes(type)) arr.push(type);
        }
      addHs(atoms, bonds, gIdx, { ...tpl, hs }, hideH, f.w, bs);
      res[i].push({
        gIdx, nameIdx, letter,
        P: gIdx[nameIdx.P], O3: gIdx[nameIdx["O3'"]], C3: gIdx[nameIdx["C3'"]],
      });
    }
  }
  return { atoms, bonds, res, addA, link };
}

// koncowka 3': OH na O3' (essential - przy Hide H zostaje); bs = skala szablonu
function add3Oh(atoms, bonds, r, bs) {
  const o3 = atoms[r.O3].p, c3 = atoms[r.C3].p;
  const h = o3.clone().addScaledVector(o3.clone().sub(c3).normalize(), 0.97 * bs);
  bonds.push([o3, h]);
  atoms.push({ el: 'H', p: h });
}

export function buildAtomicDNA(seq, geom, opt = {}) {
  // parametry scruby z krystalu (geom.json > helix); znaki wg osi 1BNA, bs-scaling;
  // suwaki RISE/TWIST/GROOVE jako modulatory powyżej geometrycznych baz
  const H = geom.helix || { twist: -35.5, rise: -3.35, groove: -155, rA: 4.6, rB: 4.2 };
  const bs = opt.bs ?? 0.30;
  // długości (rise, promienie) w Å -> scena (×bs); kąty (twist, groove) bez skalowania.
  // Handedness: B-DNA prawoskrętna; w układzie sceny (oś +Y) obrót prawoskrętny = azymut MALEJNE
  // przy rosnącym y, więc azymut nitki 0 = -i*TWIST (TWIST = |twist| w rad).
  const TWIST = (opt.TWIST ?? Math.abs(H.twist)) * Math.PI / 180;
  const GROOVE = (opt.GROOVE ?? H.groove) * Math.PI / 180;   // znak krystalu (offset nitki 1)
  const RISE = (opt.RISE ?? Math.abs(H.rise)) * bs;
  const rA = (opt.rA ?? H.rA) * bs;
  const rB = (opt.rB ?? H.rB) * bs;
  const n = seq.length;
  // obie nitki par na tej samej wysokości y=i*RISE (antyrównoległość w etykietach 5'/3'
  // i kierunku mostków, nie w y); nitka 1 przysunięta azymutem o GROOVE; promienie rA/rB.
  const frame = (i, s) => {
    const y = i * RISE - ((n - 1) * RISE) / 2;
    const th = -i * TWIST + (s ? GROOVE : 0);
    const r = s ? rB : rA;
    const rad = V(Math.cos(th) * r, 0, Math.sin(th) * r);    // pozycja glyN na scrubie
    const u = rad.clone().multiplyScalar(-1).normalize();   // inward radial (ku osi) = x^ szablonu
    // szablon ma 5'->3' w -z; nitka 0 rosnie w +y => obrót szablonu o 180 st okolo u
    // (v->-v, +z->-y), nitka 1 malaje w y => bez obrotu (+z->+y). To naprawia mostki
    // (11 A -> ~2 A) i ustawia pierscienie par rownolegle (koniec "X" timiny).
    const sg = s ? 1 : -1;
    const v = V(0, 1, 0).cross(u).multiplyScalar(sg);       // styczny = y^ szablonu
    const anchor = V(rad.x, y, rad.z);
    return { anchor, u, v, w: V(0, sg, 0), y, th, r };
  };
  const { atoms, bonds, res, link } = placeResidues(seq, null, geom, 'dna', frame, n, opt);

  // mostek fosfodiestrowy: nitka 0 (5' na dole): P(i)-O3'(i-1);
  // nitka 1 antyrównolegla (5' na gorze): P(i)-O3'(i+1)
  for (let i = 1; i < n; i++) link(res[i][0].P, res[i - 1][0].O3);
  for (let i = 0; i < n - 1; i++) link(res[i][1].P, res[i + 1][1].O3);
  // koncy 3': nitka 0 na gorze (i=n-1), nitka 1 na dole (i=0)
  add3Oh(atoms, bonds, res[n - 1][0], bs);
  add3Oh(atoms, bonds, res[0][1], bs);

  // H-bondy par Watsona-Cicka jako mostki N-H...acceptor (jak buildATPair w etapie
  // TEST): wodor donora ustawiony dokladnie na linii N(donor)...acceptor, cylinder
  // H-bonda idzie od H do acceptora (wiazanie N-H rysuje juz addHs). Donor = strona
  // pary z donorem N-H wg NH; atomy (nie pozycje) - potrzebny el do HLEN.
  const hbs = [];
  for (let i = 0; i < n; i++) {
    const a = res[i][0], b = res[i][1];
    const key = (a.letter === 'A' && b.letter === 'T') || (a.letter === 'T' && b.letter === 'A') ? 'AT'
      : (a.letter === 'G' && b.letter === 'C') || (a.letter === 'C' && b.letter === 'G') ? 'GC' : null;
    if (!key) continue;
    const pur = PUR(a.letter) ? a : b, pyr = PUR(a.letter) ? b : a;
    for (const [na, nb] of HB_PAIR[key]) {
      const atP = atoms[pur.gIdx[pur.nameIdx[na]]], atY = atoms[pyr.gIdx[pyr.nameIdx[nb]]];
      const dP = !!NH[pur.letter][na], dY = !!NH[pyr.letter][nb];
      const dd = dP ? atP : dY ? atY : atP;
      const pd = dd.p, pacc = (dP ? atY : atP).p;
      const ph = pd.clone().addScaledVector(pacc.clone().sub(pd).normalize(), HLEN[dd.el] * bs);
      let best = null, bd = Infinity;
      for (const at of atoms)
        if (at.el === 'H' && at.p.distanceToSquared(pd) < (HLEN.N * bs * 1.6) ** 2) {
          const d2 = at.p.distanceToSquared(ph);
          if (d2 < bd) { bd = d2; best = at; }
        }
      if (best) best.p.copy(ph);       // wiazanie N-H dzieli referencje wektora - aktualizuje sie samo
      hbs.push([best ? best.p : pd, pacc]);
    }
  }

  const g = makeMeshes(atoms, bonds, hbs);
  // etykiety 5'/3' (nic antyrównolegla)
  for (let s = 0; s < 2; s++) {
    for (const [i, tag] of [[0, s === 0 ? "5'" : "3'"], [n - 1, s === 0 ? "3'" : "5'"]]) {
      const { y, th, r } = frame(i, s);
      const sp = textSprite(tag, s === 0 ? '#8fd3ff' : '#ffcf8f');
      sp.position.set(Math.cos(th) * (r + 2.5), y + (i === 0 ? -RISE : RISE), Math.sin(th) * (r + 2.5));
      g.add(sp);
    }
  }
  return g;
}

// jednorzynowe RNA (mRNA): szablony 1EHZ wzdlt sciezki pts (5' na poczatku),
// mostek P(i)-O3'(i-1), koncy 3' OH; bases na zewnatrz (u radialnie).
export function buildAtomicRNA(pts, letters, geom, opt = {}) {
  const n = pts.length;
  const bs = opt.bs ?? 0.30;
  const baseOff = opt.baseOff ?? 1.0;
  const frame = (i) => {
    const p = pts[i];
    const tan = (i < n - 1 ? pts[i + 1].clone().sub(pts[i]) : p.clone().sub(pts[i - 1])).normalize();
    const rad = V(p.x, 0, p.z);
    const u = rad.lengthSq() > 0.01 ? rad.normalize() : V(1, 0, 0);
    const v = tan, w = new THREE.Vector3().crossVectors(u, v).normalize();
    return { anchor: p.clone().addScaledVector(u, baseOff), u, v, w };
  };
  const { atoms, bonds, res, link } = placeResidues(null, letters, geom, 'rna', frame, n, opt);
  for (let i = 1; i < n; i++) link(res[i][0].P, res[i - 1][0].O3);
  add3Oh(atoms, bonds, res[n - 1][0], bs);
  return makeMeshes(atoms, bonds, []);
}

// napis sprite'owany (zawsze do kamery), z obrysem dla czytelności
function textSprite(text, color) {
  const cv = document.createElement('canvas');
  cv.width = 128; cv.height = 64;
  const ctx = cv.getContext('2d');
  ctx.font = '800 42px "Segoe UI", sans-serif';
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
  ctx.lineWidth = 7; ctx.strokeStyle = 'rgba(4,10,16,0.9)';
  ctx.strokeText(text, 64, 32);
  ctx.fillStyle = color;
  ctx.fillText(text, 64, 32);
  const sp = new THREE.Sprite(new THREE.SpriteMaterial({
    map: new THREE.CanvasTexture(cv), transparent: true, depthTest: false,
  }));
  sp.scale.set(1.5, 0.75, 1);
  sp.renderOrder = 10;
  return sp;
}
// ---------- render: instancje (sfery atomów, cylinder wiązań, linie H-bondów) ----------
// atlasy liter pierwiastkow (5 komórek po 128 px: C, N, O, P, H) — mapowane na sfery
// dekalowo w shaderze: litera siedzi na powierzchni zwrotnej do kamery (billboard),
// bez zniekształceń UV; pełna widoczność kontrolowana uniformem uLetterAmt.
const EL_CELL = { C: 0, N: 1, O: 2, P: 3, H: 4 };
function letterAtlas() {
  const cv = document.createElement('canvas');
  cv.width = 640; cv.height = 128;
  const ctx = cv.getContext('2d');
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
  // mniejsze, wypełnione litery — bez obrysu
  ['C', 'N', 'O', 'P', 'H'].forEach((el, i) => {
    ctx.font = '800 60px "Segoe UI", sans-serif';
    ctx.fillStyle = '#0b0b0b';                 // wypełnione, czarne
    ctx.fillText(el, i * 128 + 64, 66);
  });
  const tex = new THREE.CanvasTexture(cv);
  tex.wrapS = tex.wrapT = THREE.ClampToEdgeWrapping;
  tex.colorSpace = THREE.SRGBColorSpace;
  return tex;
}

function makeMeshes(atoms, bonds, hbs) {
  const g = new THREE.Group();
  // atomy: jedna sfera jednostkowa, skalacja + kolor per instance + dekal litery
  const sphere = new THREE.SphereGeometry(1, 18, 14);
  const mat = new THREE.MeshStandardMaterial({ roughness: 0.35, metalness: 0.05 });
  const letterAmt = { value: 0 };                  // 0–1: wystawiany z app.js (zoom kamery)
  mat.onBeforeCompile = (shader) => {
    shader.uniforms.uAtlas = { value: letterAtlas() };
    shader.uniforms.uLetterAmt = letterAmt;
    shader.vertexShader = `
      attribute float aCell;
      varying float vCell;
      varying vec3 vCtr;
      varying vec3 vNrmW;
    ` + shader.vertexShader.replace('#include <begin_vertex>', `
      #include <begin_vertex>
      vCell = aCell;
      vCtr = (modelMatrix * instanceMatrix * vec4(0.0, 0.0, 0.0, 1.0)).xyz;
      vNrmW = normalize(mat3(modelMatrix) * mat3(instanceMatrix) * normal);
    `);
    shader.fragmentShader = `
      uniform sampler2D uAtlas;
      uniform float uLetterAmt;
      varying float vCell;
      varying vec3 vCtr;
      varying vec3 vNrmW;
    ` + shader.fragmentShader.replace('#include <map_fragment>', `
      #include <map_fragment>
      if (uLetterAmt > 0.001) {
        vec3 toCam = normalize(cameraPosition - vCtr);
        vec3 up = abs(toCam.y) < 0.99 ? vec3(0.0, 1.0, 0.0) : vec3(1.0, 0.0, 0.0);
        vec3 T = normalize(cross(up, toCam));
        vec3 B = cross(toCam, T);
        vec2 off = vec2(dot(vNrmW, T), dot(vNrmW, B));
        vec2 luv = vec2((vCell + 0.5 + off.x * 0.30) * 0.2, 0.5 + off.y * 0.30);
        vec4 letter = texture2D(uAtlas, luv);
        float facing = smoothstep(0.15, 0.55, dot(vNrmW, toCam));
        if (vCell >= 0.0) {
          // twarde krawędzie glifu = wypełniona litera, bez poświaty/obrysu
          float la = smoothstep(0.45, 0.60, letter.a) * uLetterAmt * facing;
          diffuseColor.rgb = mix(diffuseColor.rgb, letter.rgb, la);
        }
      }
    `);
  };
  const im = new THREE.InstancedMesh(sphere, mat, atoms.length);
  const cells = new Float32Array(atoms.length);
  const m = new THREE.Matrix4(), q = new THREE.Quaternion(), sc = new THREE.Vector3(), col = new THREE.Color();
  atoms.forEach((a, i) => {
    const r = ATOM[a.el].r * 0.20;                 // Å -> jednostki sceny; mniejsze sfery = większe odstępy
    m.compose(a.p, q, sc.setScalar(r));
    im.setMatrixAt(i, m);
    im.setColorAt(i, col.setHex(ATOM[a.el].col));
    cells[i] = EL_CELL[a.el];
  });
  sphere.setAttribute('aCell', new THREE.InstancedBufferAttribute(cells, 1));
  im.instanceMatrix.needsUpdate = true;
  if (im.instanceColor) im.instanceColor.needsUpdate = true;
  g.userData.letterAmt = letterAmt;                // podpinane pod zoom w app.js
  g.add(im);

  // wiązania: cylinder jednostkowy (Y), per-instance pozycja/orientacja/długość
  const cyl = new THREE.CylinderGeometry(1, 1, 1, 8);
  const bmat = new THREE.MeshStandardMaterial({ color: 0xb9c4cd, roughness: 0.5 });
  const bm = new THREE.InstancedMesh(cyl, bmat, Math.max(1, bonds.length));
  const Y = V(0, 1, 0), d = new THREE.Vector3(), mid = new THREE.Vector3();
  bonds.forEach(([p1, p2], i) => {
    d.subVectors(p2, p1);
    const len = d.length();
    mid.addVectors(p1, p2).multiplyScalar(0.5);
    q.setFromUnitVectors(Y, d.normalize());
    m.compose(mid, q, sc.set(0.045, len, 0.045));
    bm.setMatrixAt(i, m);
  });
  bm.instanceMatrix.needsUpdate = true;
  g.add(bm);

  // H-bondy: cienkie półprzezroczyste cylinderki; tylko gdy par jest — inaczej
  // InstancedMesh z count=1 zostawiłby jednorzędowy cylinder w originie
  if (hbs.length) {
    const hmat = new THREE.MeshStandardMaterial({ color: 0xbfe4ff, transparent: true, opacity: 0.95 });
    const hm = new THREE.InstancedMesh(cyl, hmat, hbs.length);
    hbs.forEach(([p1, p2], i) => {
      d.subVectors(p2, p1);
      const len = d.length();
      mid.addVectors(p1, p2).multiplyScalar(0.5);
      q.setFromUnitVectors(Y, d.normalize());
      m.compose(mid, q, sc.set(0.04, len, 0.04));
      hm.setMatrixAt(i, m);
    });
    hm.instanceMatrix.needsUpdate = true;
    g.add(hm);
  }
  return g;
}