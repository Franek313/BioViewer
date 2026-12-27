import * as THREE from 'three';
import { buildCodonWheel } from './codonWheel.js';
import { buildAtomicDNA, buildAtomicRNA, buildATPair } from './atoms.js';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';

// ---------- stałe ----------
const DEFAULT_SEQ = 'ATGGCTTTCGGTCAATGTAGGACTGGACTTGTGACCTAA';
const STOP_CODONS = new Set(['TAA', 'TAG', 'UGA']);
const BASE_COLOR = { A: 0x66bb6a, T: 0xff7043, C: 0x42a5f5, G: 0xef5350, U: 0xba68c8 };
const AA_COLOR = { H: 0xffb74d, P: 0x4fc3f7, C: 0xf06292 };
const COMPLEMENT = { A: 'T', T: 'A', C: 'G', G: 'C' };
const COMP_RNA = { A: 'U', T: 'A', C: 'G', G: 'C', U: 'A' };   // antykodon w RNA


const $ = (s) => document.querySelector(s);
const V = (x = 0, y = 0, z = 0) => new THREE.Vector3(x, y, z);
const Y_AXIS = V(0, 1, 0);
const ease = (p) => p * p * (3 - 2 * p);

const state = { seq: DEFAULT_SEQ, cursor: DEFAULT_SEQ.length, selected: -1, data: null, stage: 'dna', simplified: false, hideH: false, geom: null };
let active = null;
let debounceT = null;
let autoSpin = true;                 // preferencja auto-obrotu (przełącznik Play/Stop)

// ---------- scena ----------
const canvas = $('#c');
const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
const scene = new THREE.Scene();
scene.background = new THREE.Color(0x0a0e14);
const camera = new THREE.PerspectiveCamera(45, 1, 0.1, 600);
const controls = new OrbitControls(camera, canvas);
controls.enableDamping = true;

scene.add(new THREE.AmbientLight(0x99aacc, 0.8));
const key = new THREE.DirectionalLight(0xffffff, 1.8);
key.position.set(12, 24, 16);
scene.add(key);
const rim = new THREE.DirectionalLight(0x2dd4bf, 0.6);
rim.position.set(-16, -6, -12);
scene.add(rim);
const grid = new THREE.GridHelper(240, 48, 0x16202e, 0x101a26);
grid.position.y = -18;
scene.add(grid);

function resize() {
  const vp = $('#viewport');
  renderer.setSize(vp.clientWidth, vp.clientHeight, false);
  camera.aspect = vp.clientWidth / vp.clientHeight;
  camera.updateProjectionMatrix();
}
addEventListener('resize', resize);

// ---------- helpery 3D ----------
function segment(p1, p2, r, mat) {
  const d = V().subVectors(p2, p1);
  const len = d.length();
  const m = new THREE.Mesh(new THREE.CylinderGeometry(r, r, len, 6), mat);
  m.position.copy(p1).addScaledVector(d, 0.5);
  m.quaternion.setFromUnitVectors(Y_AXIS, d.normalize());
  return m;
}

// Zasada jako cylinder z literą (tekstura) na zewnętrznej czapce
const capTexCache = {};
function baseMats(b) {
  if (!capTexCache[b]) {
    const cv = document.createElement('canvas');
    cv.width = cv.height = 128;
    const x = cv.getContext('2d');
    x.fillStyle = '#' + BASE_COLOR[b].toString(16).padStart(6, '0');
    x.fillRect(0, 0, 128, 128);
    x.fillStyle = 'rgba(8,19,26,0.92)';
    x.font = '700 88px "Segoe UI", sans-serif';
    x.textAlign = 'center';
    x.textBaseline = 'middle';
    x.fillText(b, 64, 68);
    capTexCache[b] = new THREE.CanvasTexture(cv);
  }
  const side = new THREE.MeshStandardMaterial({ color: BASE_COLOR[b], roughness: 0.45 });
  const cap = new THREE.MeshStandardMaterial({ map: capTexCache[b], roughness: 0.45 });
  return [side, cap, cap]; // [bok, czapkaInner, czapkaOuter]
}

function baseCyl(p1, p2, mats) {
  const d = V().subVectors(p2, p1);
  const len = d.length();
  const m = new THREE.Mesh(new THREE.CylinderGeometry(0.38, 0.38, len, 14), mats);
  m.position.copy(p1).addScaledVector(d, 0.5);
  m.quaternion.setFromUnitVectors(Y_AXIS, d.normalize());
  return m;
}

function makeLabel(text) {
  const fs = 40, pad = 14;
  const cv = document.createElement('canvas');
  let ctx = cv.getContext('2d');
  ctx.font = `600 ${fs}px "Segoe UI", sans-serif`;
  cv.width = Math.ceil(ctx.measureText(text).width) + pad * 2;
  cv.height = fs + pad * 2;
  ctx = cv.getContext('2d');
  ctx.fillStyle = 'rgba(10,14,20,0.85)';
  ctx.fillRect(0, 0, cv.width, cv.height);
  ctx.strokeStyle = 'rgba(45,212,191,0.45)';
  ctx.strokeRect(1, 1, cv.width - 2, cv.height - 2);
  ctx.font = `600 ${fs}px "Segoe UI", sans-serif`;
  ctx.fillStyle = '#dfe7f1';
  ctx.textBaseline = 'middle';
  ctx.fillText(text, pad, cv.height / 2 + 2);
  const spr = new THREE.Sprite(new THREE.SpriteMaterial({
    map: new THREE.CanvasTexture(cv), transparent: true, depthTest: false,
  }));
  spr.scale.set(cv.width * 0.032, cv.height * 0.032, 1);
  return spr;
}

function disposeGroup(g) {
  g.traverse((o) => {
    if (o.geometry) o.geometry.dispose();
    if (o.material) (Array.isArray(o.material) ? o.material : [o.material])
      .forEach((m) => { m.map?.dispose(); m.dispose(); });
  });
  g.removeFromParent();
}
// ---------- budowa DNA (podwójna helisa) ----------
function buildDNA(seq) {
  const g = new THREE.Group();
  const R = 3.0, RISE = 1.0, TWIST = (Math.PI * 2) / 10.5;
  // Nitki nie leżą diametralnie naprzeciw (jak w szkicu 180°): przesunięcie ~143°
  // tworzy wąski rowek minor i szeroki rowek major, jak w realnym B-DNA.
  const GROOVE = 2.5;
  const n = seq.length;
  const ptsA = [], ptsB = [];
  for (let i = 0; i < n; i++) {
    // B-DNA prawoskrętna: oś +Y => azymut malejny przy rosnącym y (jak builder atomowy)
    const a = -i * TWIST, y = i * RISE - (n * RISE) / 2;
    ptsA.push(V(R * Math.cos(a), y, R * Math.sin(a)));
    ptsB.push(V(R * Math.cos(a + GROOVE), y, R * Math.sin(a + GROOVE)));
  }
  const bbMat = new THREE.MeshStandardMaterial({ color: 0x9fc3e0, roughness: 0.35, metalness: 0.15 });
  for (const pts of [ptsA, ptsB])
    g.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), n * 6, 0.3, 8), bbMat));
  const baseM = {};
  for (const b of 'ATCG') baseM[b] = baseMats(b);
  const hbMat = new THREE.MeshStandardMaterial({ color: 0x9ad0ff, transparent: true, opacity: 0.7 });
  for (let i = 0; i < n; i++) {
    const tipA = V(ptsA[i].x * 0.16, ptsA[i].y, ptsA[i].z * 0.16);
    const tipB = V(ptsB[i].x * 0.16, ptsB[i].y, ptsB[i].z * 0.16);
    const outA = V(ptsA[i].x * 1.15, ptsA[i].y, ptsA[i].z * 1.15);
    const outB = V(ptsB[i].x * 1.15, ptsB[i].y, ptsB[i].z * 1.15);
    g.add(baseCyl(outA, tipA, baseM[seq[i]]));
    g.add(baseCyl(outB, tipB, baseM[COMPLEMENT[seq[i]]]));
    g.add(segment(V(tipA.x, tipA.y - 0.14, tipA.z), V(tipB.x, tipB.y - 0.14, tipB.z), 0.05, hbMat));
    g.add(segment(V(tipA.x, tipA.y + 0.14, tipA.z), V(tipB.x, tipB.y + 0.14, tipB.z), 0.05, hbMat));
  }
  return g;
}

// ---------- etap 1: DNA ----------
function makeDNAStage() {
  const seq = state.seq.slice(0, 60); // shortcut: helisa limitowana do 60 bp
  const group = new THREE.Group();
  const atomGrp = state.simplified ? null : buildAtomicDNA(seq, state.geom, { hideH: state.hideH });
  group.add(atomGrp || buildDNA(seq));
  const fit = Math.max(16, seq.length * 1.1);
  return {
    group,
    enter() {
      camera.position.set(fit * 0.4, fit * 0.18, fit);
      controls.target.set(0, 0, 0);
      controls.autoRotate = autoSpin;
      controls.autoRotateSpeed = 0.7;
    },
    update() { if (atomGrp) atomGrp.userData.letterAmt.value = letterZoom(); },
    leave() { controls.autoRotate = false; },
  };
}

// ---------- etap 2: transkrypcja (RNA polymeraza + mRNA) ----------
function makeTranscriptStage() {
  const seq = state.seq.slice(0, 40);
  const rna = state.data.rna.slice(0, seq.length);
  const n = seq.length;
  const group = new THREE.Group();
  const atomGrp = state.simplified ? null : buildAtomicDNA(seq, state.geom);
  group.add(atomGrp || buildDNA(seq));
  const yBot = -n / 2, yTop = n / 2;

  const poly = new THREE.Group();
  const polyMat = new THREE.MeshStandardMaterial({ color: 0x7e57c2, transparent: true, opacity: 0.55, roughness: 0.35 });
  for (const [x, y, z, r] of [[0, 0, 0, 2.0], [1.3, 0.6, 0.4, 1.4], [-1.2, 0.5, -0.5, 1.3], [0.3, -1.1, 0.6, 1.2]])
    poly.add(new THREE.Mesh(new THREE.SphereGeometry(r, 20, 16), polyMat));
  const pl = makeLabel('RNA polymerase');
  pl.position.set(0, 3.4, 0);
  poly.add(pl);
  group.add(poly);

  const rnaGroup = new THREE.Group();
  group.add(rnaGroup);
  const rnaBackMat = new THREE.MeshStandardMaterial({ color: 0xb39ddb, roughness: 0.5 });
  const rnaBaseMat = {};
  const bmat = (b) => (rnaBaseMat[b] ??= new THREE.MeshStandardMaterial({ color: BASE_COLOR[b], roughness: 0.4 }));
  const ml = makeLabel('mRNA');
  ml.position.set(9, -4, 2);
  group.add(ml);

  const tailPoint = (j) => {
    const ang = j * 0.5;
    return V(5.4 + 1.3 * Math.sin(ang) + j * 0.05, poly.position.y - 1.4 - j * 0.62, 1.8 + 1.3 * Math.cos(ang));
  };
  let rnaAtom = null;
  function rebuildRNA(k) {
    while (rnaGroup.children.length) disposeGroup(rnaGroup.children[0]);
    rnaAtom = null;
    if (k < 2) return;
    const pts = [];
    for (let j = 0; j < k; j++) pts.push(tailPoint(j));
    if (state.simplified) {
      rnaGroup.add(new THREE.Mesh(new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), k * 3, 0.15, 6), rnaBackMat));
      for (let j = 0; j < k; j++) {
        const s = new THREE.Mesh(new THREE.SphereGeometry(0.3, 10, 8), bmat(rna[j]));
        s.position.copy(pts[j]);
        rnaGroup.add(s);
      }
    } else {
      rnaAtom = buildAtomicRNA(pts, rna.slice(0, k), state.geom, { hideH: state.hideH });
      rnaGroup.add(rnaAtom);
    }
  }

  const DUR = 7;
  let t = 0, lastK = -1, done = false;
  return {
    group,
    enter() {
      camera.position.set(12, 3, 26);
      controls.target.set(2, -2, 0);
      t = 0; lastK = -1; done = false;
      poly.position.y = yBot;
      rebuildRNA(0);
    },
    update(dt) {
      if (atomGrp) atomGrp.userData.letterAmt.value = letterZoom();
      if (rnaAtom) rnaAtom.userData.letterAmt.value = letterZoom();
      if (done) return;
      t += dt;
      const p = Math.min(1, t / DUR);
      const e = ease(p);
      poly.position.y = yBot + (yTop - yBot) * e;
      const k = Math.max(0, Math.floor(e * n));
      if (k !== lastK) { lastK = k; rebuildRNA(k); }
      if (p >= 1) done = true;
    },
    leave() {},
  };
}
// ---------- etap 3: tłumaczenie (rybosom + tRNA + łańcuch peptydowy) ----------
function makeTranslationStage() {
  const UTR = 'GCAUCCAU';                       // syntetyczne 5' UTR
  const rnaFull = UTR + state.data.rna;
  const codons = [];
  for (let i = UTR.length; i + 3 <= rnaFull.length && codons.length < 14; i += 3)
    codons.push(rnaFull.slice(i, i + 3));
  const si = codons.findIndex((c) => STOP_CODONS.has(c));
  if (si >= 0) codons.length = si + 1;
  const residues = state.data.residues.slice(0, codons.length);
  const group = new THREE.Group();

  // mRNA — pozioma, 1.3 j./nukleotyd
  const SP = 1.3;
  const nts = rnaFull.slice(0, UTR.length + codons.length * 3).split('');
  const x0 = -(nts.length * SP) / 2;
  const mrna = new THREE.Group();
  group.add(mrna);
  const pts = nts.map((_, i) => V(x0 + i * SP, 0, 0));
  mrna.add(new THREE.Mesh(
    new THREE.TubeGeometry(new THREE.CatmullRomCurve3(pts), pts.length * 2, 0.16, 6),
    new THREE.MeshStandardMaterial({ color: 0xb39ddb, roughness: 0.5 })));
  const bmat = {};
  nts.forEach((b, i) => {
    const m = (bmat[b] ??= new THREE.MeshStandardMaterial({ color: BASE_COLOR[b], roughness: 0.4 }));
    const s = new THREE.Mesh(new THREE.SphereGeometry(0.34, 10, 8), m);
    s.position.copy(pts[i]);
    mrna.add(s);
  });
  const m5 = makeLabel("5'"); m5.position.set(x0 - 1.6, 1.3, 0); mrna.add(m5);
  const m3 = makeLabel("3'"); m3.position.set(-x0 + 1.6, 1.3, 0); mrna.add(m3);

  // Rybosom: podjednostka duża + mała
  const ribo = new THREE.Group();
  group.add(ribo);
  const bigMat = new THREE.MeshStandardMaterial({ color: 0xa8b6c2, transparent: true, opacity: 0.82, roughness: 0.6 });
  const smallMat = new THREE.MeshStandardMaterial({ color: 0x8fa3b3, transparent: true, opacity: 0.82, roughness: 0.6 });
  const big = new THREE.Group(), small = new THREE.Group();
  for (const [x, y, z, r] of [[0, 0, 0, 2.6], [-1.6, 0.5, 0.6, 1.7], [1.5, 0.4, -0.5, 1.6], [0.4, 1.3, 0.9, 1.4], [-0.8, 1.1, -0.8, 1.3]])
    big.add(new THREE.Mesh(new THREE.SphereGeometry(r, 18, 14), bigMat));
  for (const [x, y, z, r] of [[0, 0, 0, 1.7], [-1.1, 0.2, 0.3, 1.1], [1.0, 0.1, -0.3, 1.0], [0.2, -0.8, 0.5, 0.9]])
    small.add(new THREE.Mesh(new THREE.SphereGeometry(r, 16, 12), smallMat));
  big.position.y = 3.4;
  small.position.y = -3.2;
  ribo.add(big, small);
  const bigL = makeLabel('large subunit'); bigL.position.set(0, 3.4, 0); big.add(bigL);
  const smallL = makeLabel('small subunit'); smallL.position.set(0, -2.7, 0); small.add(smallL);

  // tRNA z aminokwasem na końcu acceptorowym
  function makeTRNA(codon, res) {
    const t = new THREE.Group();
    const bodyMat = new THREE.MeshStandardMaterial({ color: 0x26c6da, transparent: true, opacity: 0.9, roughness: 0.4 });
    t.add(new THREE.Mesh(new THREE.CylinderGeometry(0.28, 0.28, 2.4, 10), bodyMat));
    const arm = new THREE.Mesh(new THREE.CylinderGeometry(0.24, 0.24, 1.7, 10), bodyMat);
    arm.rotation.z = Math.PI / 2;
    arm.position.set(0.85, -0.9, 0);
    t.add(arm);
    const anti = codon.split('').reverse().map((b) => COMP_RNA[b]).join('');
    const am = {};
    anti.split('').forEach((b, i) => {
      const m = (am[b] ??= new THREE.MeshStandardMaterial({ color: BASE_COLOR[b], roughness: 0.4 }));
      const s = new THREE.Mesh(new THREE.SphereGeometry(0.22, 8, 6), m);
      s.position.set(0.45 + i * 0.4, -1.4, 0);
      t.add(s);
    });
    const aa = new THREE.Mesh(new THREE.SphereGeometry(0.55, 14, 10),
      new THREE.MeshStandardMaterial({ color: AA_COLOR[res.cls], roughness: 0.35 }));
    aa.position.y = 1.8;
    t.add(aa);
    return { group: t, aa };
  }

  // Rosnący łańcuch peptydowy (tunel wyjścia dużej podjednostki)
  const chainGroup = new THREE.Group();
  group.add(chainGroup);
  const chainMat = new THREE.LineBasicMaterial({ color: 0xcfd8dc });
  const chainPts = [];
  let chainLine = null;
  const chainEnd = V(3.4, 6.2, 0.8);
  function addChainAA(res) {
    const i = chainPts.length;
    const a = i * 0.95;
    const p = chainEnd.clone().add(i === 0 ? V(0.4, -0.8, 0.2) : V(Math.cos(a), -0.75, Math.sin(a)));
    chainPts.push(p);
    const s = new THREE.Mesh(new THREE.SphereGeometry(0.5, 14, 10),
      new THREE.MeshStandardMaterial({ color: AA_COLOR[res.cls], roughness: 0.35 }));
    s.position.copy(p);
    chainGroup.add(s);
    if (!chainLine) {
      chainLine = new THREE.Line(new THREE.BufferGeometry(), chainMat);
      chainGroup.add(chainLine);
    }
    chainLine.geometry.dispose();
    chainLine.geometry = new THREE.BufferGeometry().setFromPoints(chainPts);
  }

  let codonLabel = null;
  function setCodonLabel(text) {
    if (codonLabel) { codonLabel.material.map.dispose(); codonLabel.removeFromParent(); }
    codonLabel = makeLabel(text);
    codonLabel.position.set(0.5, 2.4, 2.6);
    codonLabel.scale.multiplyScalar(0.8);
    group.add(codonLabel);
  }
  const ASITE = V(0.5, 0.6, 0);      // miejsce docelowe tRNA (site A) na mRNA
  const FROM = V(14, 9, 6);          // punkt startowy tRNA
  const D = 1.15;                    // sekundy na jeden kodon
  const JOIN = 1.6;                  // czas złączania podjednostek
  let t = 0, codonIdx = -1, trna = null, released = false;

  return {
    group,
    enter() {
      camera.position.set(6, 6, 30);
      controls.target.set(0, 1.5, 0);
      t = 0; codonIdx = -1; trna = null; released = false;
      big.position.y = 12;
      small.position.y = -10;
      mrna.position.x = 0;
      while (chainGroup.children.length) disposeGroup(chainGroup.children[0]);
      chainPts.length = 0;
      chainLine = null;
    },
    update(dt) {
      t += dt;
      // faza 1: podjednostki zbliżają się do mRNA i złączają
      const je = ease(Math.min(1, t / JOIN));
      big.position.y = 12 + (3.4 - 12) * je;
      small.position.y = -10 + (-3.2 + 10) * je;
      if (je < 1) return;

      const tc = t - JOIN;
      const idx = Math.floor(tc / D);
      if (idx >= codons.length) return;
      const codon = codons[idx], res = residues[idx];
      const isStop = STOP_CODONS.has(codon);
      if (idx !== codonIdx) {
        codonIdx = idx;
        setCodonLabel(isStop ? `STOP ${codon}` : `codon ${codon}`);
        if (!isStop) {
          trna = makeTRNA(codon, res);
          group.add(trna.group);
        } else {
          trna = null;
          released = true;
        }
      }
      if (released) {
        // kodon STOP: uwolnienie łańcucha i rozpad rybosomu
        const e = ease(Math.min(1, (tc - idx * D) / 1.5));
        big.position.y = 3.4 + e * 8;
        small.position.y = -3.2 - e * 8;
        chainGroup.position.y = e * 3;
        return;
      }
      const ph = (tc % D) / D;
      if (ph < 0.4) {                       // tRNA podjeżdża do site A
        trna.group.position.lerpVectors(FROM, ASITE, ease(ph / 0.4));
      } else if (ph < 0.55) {               // pauza: parowanie antykodon–kodon
        trna.group.position.copy(ASITE);
        trna.group.scale.setScalar(1 + 0.15 * Math.sin(ph * 40));
      } else {                              // aminokwas przenosi się do łańcucha
        if (!trna._moved) { trna._moved = true; trna.aa.visible = false; addChainAA(res); }
        const e = ease((ph - 0.55) / 0.45);
        trna.group.position.set(ASITE.x + e * 10, ASITE.y + e * 7, ASITE.z + e * 4);
        trna.group.scale.setScalar(Math.max(0.001, 1 - e));
      }
      mrna.position.x = 0.5 - x0 - (UTR.length + 3 * idx + 1) * SP; // kodon idx trafia na site A
    },
    leave() {
      if (codonLabel) { codonLabel.material.map.dispose(); codonLabel.removeFromParent(); }
      codonLabel = null;
    },
  };
}
// ---------- etap 4: składanie białka (folding) ----------
// Deterministyczny "hydrophobic collapse": hydrofobowe residue ciągną się do
// rdzenia, wszystkie krótkodystansowo się odpychają, sąsiedzi trzyma wiązanie peptydowe.
function foldPositions(residues) {
  const n = residues.length;
  const pts = [];
  for (let i = 0; i < n; i++)
    pts.push(V(Math.cos(i * 0.9) * 7, 6 - i * 0.5, Math.sin(i * 0.9) * 7));
  const hydro = residues.map((r, i) => (r.cls === 'H' ? i : -1)).filter((i) => i >= 0);
  const d = V();
  for (let it = 0; it < 350; it++) {
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {   // odpychanie
      d.subVectors(pts[i], pts[j]);
      const L = d.length();
      if (L < 2.3 && L > 1e-3) {
        const f = ((2.3 - L) / L) * 0.5;
        pts[i].addScaledVector(d, f);
        pts[j].addScaledVector(d, -f);
      }
    }
    if (hydro.length) {                                             // rdzeń hydrofobowy
      const c = V();
      hydro.forEach((i) => c.add(pts[i]));
      c.divideScalar(hydro.length);
      hydro.forEach((i) => pts[i].lerp(c, 0.025));
    }
    for (let i = 0; i < n - 1; i++) {                                // wiązania peptydowe
      d.subVectors(pts[i + 1], pts[i]);
      const L = d.length();
      if (L > 1e-3) {
        const f = ((L - 1.6) / L) * 0.5;
        pts[i].addScaledVector(d, f);
        pts[i + 1].addScaledVector(d, -f);
      }
    }
    for (const p of pts) p.multiplyScalar(0.996);                    // globalna kompaktacja
  }
  return pts;
}

function makeFoldStage() {
  const residues = state.data.residues.filter((r) => r.aa !== '*').slice(0, 30);
  const group = new THREE.Group();
  const n = residues.length;
  const folded = foldPositions(residues);
  const extended = residues.map((_, i) => V(Math.cos(i * 0.5) * 9, 8 - i * 0.65, Math.sin(i * 0.5) * 9));

  const spheres = residues.map((r) => {
    const s = new THREE.Mesh(new THREE.SphereGeometry(0.8, 16, 12),
      new THREE.MeshStandardMaterial({ color: AA_COLOR[r.cls], roughness: 0.35 }));
    group.add(s);
    return s;
  });
  const bondLine = new THREE.Line(new THREE.BufferGeometry(), new THREE.LineBasicMaterial({ color: 0xcfd8dc }));
  group.add(bondLine);

  // środowisko wodne: cząsteczki rozpuszczalnika
  const wCount = 500;
  const wPos = new Float32Array(wCount * 3);
  for (let i = 0; i < wCount; i++) {
    const r = 14 + Math.random() * 14;
    const th = Math.random() * Math.PI * 2, ph = Math.acos(2 * Math.random() - 1);
    wPos[i * 3] = r * Math.sin(ph) * Math.cos(th);
    wPos[i * 3 + 1] = r * Math.cos(ph);
    wPos[i * 3 + 2] = r * Math.sin(ph) * Math.sin(th);
  }
  const wGeo = new THREE.BufferGeometry();
  wGeo.setAttribute('position', new THREE.BufferAttribute(wPos, 3));
  // okrągły "sprite" cząsteczki wody zamiast kwadratowego punktu
  const wCv = document.createElement('canvas');
  wCv.width = wCv.height = 32;
  const wCtx = wCv.getContext('2d');
  const wGrad = wCtx.createRadialGradient(16, 16, 2, 16, 16, 16);
  wGrad.addColorStop(0, 'rgba(255,255,255,1)');
  wGrad.addColorStop(1, 'rgba(255,255,255,0)');
  wCtx.fillStyle = wGrad;
  wCtx.fillRect(0, 0, 32, 32);
  const water = new THREE.Points(wGeo, new THREE.PointsMaterial({
    color: 0x4fc3f7, size: 0.5, map: new THREE.CanvasTexture(wCv),
    transparent: true, opacity: 0.6, depthWrite: false,
  }));
  group.add(water);
  const wLabel = makeLabel('aqueous environment');
  wLabel.position.set(0, 17, 0);
  group.add(wLabel);

  // znacznik rdzenia hydrofobowego
  const hydroPts = folded.filter((_, i) => residues[i].cls === 'H');
  if (hydroPts.length) {
    const c = V();
    hydroPts.forEach((p) => c.add(p));
    c.divideScalar(hydroPts.length);
    const core = new THREE.Mesh(new THREE.SphereGeometry(3.2, 16, 12),
      new THREE.MeshBasicMaterial({ color: 0xffb74d, transparent: true, opacity: 0.14, depthWrite: false }));
    core.position.copy(c);
    group.add(core);
    const cl = makeLabel('hydrophobic core');
    cl.position.copy(c).add(V(0, -4.6, 0));
    group.add(cl);
  }

  const DUR = 3.5;
  let t = 0, done = false;
  const p = V();
  function layout(k) {
    for (let i = 0; i < n; i++) {
      p.lerpVectors(extended[i], folded[i], k);
      spheres[i].position.copy(p);
    }
    bondLine.geometry.dispose();
    bondLine.geometry = new THREE.BufferGeometry().setFromPoints(spheres.map((s) => s.position));
  }
  return {
    group,
    enter() {
      camera.position.set(0, 6, 30);
      controls.target.set(0, 0, 0);
      t = 0;
      done = false;
      layout(0);
    },
    update(dt) {
      water.rotation.y += dt * 0.05;
      if (done) return;
      t += dt;
      layout(ease(Math.min(1, t / DUR)));
      if (t >= DUR) done = true;
    },
    leave() {},
  };
}

// etap TEST: wolna podstrona 3D do podglądu dowolnych struktur — teraz atomowa para
// Watsona-Cicka A–T (krystal 1BNA) z hydrogen bondami HB1/HB2.
// Każdy kolejny eksperyment 3D może być pokazywany tutaj zamiast psuć etapy biologiczne.
function makeTestStage() {
  const group = new THREE.Group();
  let pair = null;
  const S = 2.2;                                        // skala pary (jednostki sceny)
  return {
    group,
    enter() {
      camera.position.set(0, 0.4, 8.5);
      controls.target.set(0, 0, 0);
      while (group.children.length) disposeGroup(group.children[0]);
      pair = buildATPair(state.geom, { hideH: state.hideH });
      pair.scale.setScalar(S);
      group.add(pair);
      const a = pair.userData.anchors;
      const lab = (txt, x, y, sc) => {
        const l = makeLabel(txt);
        l.scale.multiplyScalar(sc);
        l.position.set(x, y, 0);
        group.add(l);
      };
      lab('Adenine', a.A.x * S, a.A.y * S + 2.1, 0.42);
      lab('Thymine', a.T.x * S, a.T.y * S + 2.1, 0.42);
      // HB1 = gorniy mostek N1...N3, HB2 = dolny N6...O4; etykiety odkladamy na
      // zewnatrz (gora/dol) zeby nie nachodzily na siebie miedzy mostkami
      lab('HB1', a.hb[0].x * S, a.hb[0].y * S + 0.55, 0.30);
      lab('HB2', a.hb[1].x * S, a.hb[1].y * S - 0.55, 0.30);
    },
    update() { if (pair) pair.userData.letterAmt.value = letterZoom(); },
  };
}
// ---------- UI ----------
const STAGE_INFO = {
  dna: { title: 'DNA — double helix', desc: 'Edit the sequence on the left; the helix updates live. Drag to rotate, scroll to zoom.' },
  transcription: { title: 'Transcription — DNA → mRNA', desc: 'RNA polymerase moves along the template strand and synthesizes mRNA (U instead of T).' },
  translation: { title: 'Translation — ribosome + tRNA + mRNA', desc: 'Ribosomal subunits assemble around the mRNA; aminoacyl-tRNAs dock at the codons and the peptide chain grows.' },
  protein: { title: 'Protein — folding in an aqueous environment', desc: 'Hydrophobic residues collapse into the core; polar and charged ones stick out toward the water.' },
  test: { title: 'Test — free 3D playground', desc: 'Preview stage for any structure we build in 3D. Currently: the adenine–thymine (A–T) Watson–Crick base pair from crystal 1BNA, with its two hydrogen bonds.' },
};
const dot = (c) => `<span><i class="dot" style="background:${c}"></i>`;
const LEGENDS = {
  dna: `${dot('#66bb6a')}A — adenine</span>${dot('#ff7043')}T — thymine</span>${dot('#42a5f5')}C — cytosine</span>${dot('#ef5350')}G — guanine</span><span>hydrogen bonds between base pairs</span>`,
  transcription: `${dot('#7e57c2')}RNA polymerase</span>${dot('#b39ddb')}mRNA backbone</span><span>RNA has uracil (U) instead of thymine (T)</span>`,
  translation: `${dot('#a8b6c2')}large subunit</span>${dot('#8fa3b3')}small subunit</span>${dot('#26c6da')}tRNA</span>${dot('#ffb74d')}hydrophobic amino acid</span>${dot('#4fc3f7')}polar</span>${dot('#f06292')}charged</span>`,
  protein: `${dot('#ffb74d')}hydrophobic (core)</span>${dot('#4fc3f7')}polar</span>${dot('#f06292')}charged</span>${dot('#4fc3f7')}water molecules</span>`,
  test: `${dot('#e8544f')}O — oxygen</span>${dot('#4f7fe8')}N — nitrogen</span>${dot('#8b97a3')}C — carbon</span>${dot('#eef2f5')}H — hydrogen</span><span>hydrogen bonds: N3–H···N1 and N6–H···O4 (A–T pair)</span>`,
};
// legendy dla widoku atomowego (etapy z helisą DNA); Simplified => LEGENDS
const LEGENDS_ATOMIC = {
  dna: `${dot('#f0a03c')}P — phosphate</span>${dot('#e8544f')}O — oxygen</span>${dot('#4f7fe8')}N — nitrogen</span>${dot('#8b97a3')}C — carbon</span><span>hydrogen bonds: A–T (2), G–C (3)</span><span>5' / 3' ends — antiparallel strands</span>`,
  transcription: `${dot('#f0a03c')}P — phosphate</span>${dot('#e8544f')}O — oxygen</span>${dot('#4f7fe8')}N — nitrogen</span>${dot('#8b97a3')}C — carbon</span>${dot('#7e57c2')}RNA polymerase</span>${dot('#b39ddb')}mRNA backbone</span>`,
  test: `${dot('#e8544f')}O — oxygen</span>${dot('#4f7fe8')}N — nitrogen</span>${dot('#8b97a3')}C — carbon</span>${dot('#eef2f5')}H — hydrogen</span><span>hydrogen bonds: N3–H···N1 and N6–H···O4 (A–T pair)</span>`,
};

function renderChain() {
  const el = $('#chain');
  el.innerHTML = '';
  const frag = document.createDocumentFragment();
  state.seq.split('').forEach((ch, i) => {
    if (i === state.cursor) frag.appendChild(makeCaret());
    const t = document.createElement('div');
    t.className = `tile ${ch}` + (i === state.selected ? ' sel' : '');
    t.textContent = ch;
    t.title = `${ch} @ ${i + 1}`;
    t.onclick = () => { state.cursor = i + 1; state.selected = i; renderChain(); };
    frag.appendChild(t);
  });
  if (state.cursor >= state.seq.length) frag.appendChild(makeCaret());
  el.appendChild(frag);
}
const makeCaret = () => Object.assign(document.createElement('div'), { className: 'caret' });

function insert(s) {
  state.seq = state.seq.slice(0, state.cursor) + s + state.seq.slice(state.cursor);
  state.cursor += s.length;
  state.selected = -1;
  onSeqChanged();
}
function onSeqChanged() {
  state.cursor = Math.min(state.cursor, state.seq.length);
  renderChain();
  clearTimeout(debounceT);
  debounceT = setTimeout(analyze, 250);
}

async function analyze() {
  try {
    if (!state.seq) {                    // pusta sekwencja — czyściemy podgląd 3D
      if (active) { active.leave?.(); disposeGroup(active.group); active = null; }
      state.data = null;
      $('#status').textContent = '—';
      $('#rna-line').textContent = '—';
      $('#protein-chips').innerHTML = '';
      $('#seq-error').textContent = '';
      return;
    }
    const res = await fetch('/api/analyze', {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ seq: state.seq }),
    });
    const data = await res.json();
    if (!res.ok) throw new Error(data.error || 'API error');
    state.data = data;
    $('#seq-error').textContent = '';
    $('#status').textContent =
      `${data.length} nt · GC ${data.gc}% · ${data.protein.replace(/\*/g, '').length} aa`;
    renderResults();
    setStage(state.stage);          // przestaw scenę pod nową sekwencję
  } catch (e) {
    $('#seq-error').textContent = e.message;
  }
}

function renderResults() {
  $('#rna-line').textContent = state.data.rna;
  const el = $('#protein-chips');
  el.innerHTML = '';
  state.data.residues.forEach((r) => {
    const c = document.createElement('div');
    c.className = 'chip ' + (r.aa === '*' ? 'stop' : r.cls);
    c.textContent = r.aa;
    c.title = r.name;
    el.appendChild(c);
  });
}

// ---------- menedżer etapów ----------
const stageFactories = {
  dna: makeDNAStage,
  transcription: makeTranscriptStage,
  translation: makeTranslationStage,
  protein: makeFoldStage,
  test: makeTestStage,
};

function setStage(name) {
  if (!state.data && name !== 'test') return;   // TEST nie wymaga sekwencji
  if (active) {
    active.leave?.();
    disposeGroup(active.group);
  }
  state.stage = name;
  history.replaceState(null, '', '#' + name);
  document.querySelectorAll('#tabs button')
    .forEach((b) => b.classList.toggle('active', b.dataset.stage === name));
  $('#stage-title').textContent = STAGE_INFO[name].title;
  $('#stage-desc').textContent = STAGE_INFO[name].desc;
  $('#legend').innerHTML = (!state.simplified && LEGENDS_ATOMIC[name]) || LEGENDS[name];
  active = stageFactories[name]();
  scene.add(active.group);
  active.enter();
}

function zoom(f) {
  const dir = camera.position.clone().sub(controls.target);
  camera.position.copy(controls.target).addScaledVector(dir, f);
}

// litery pierwiastków na atomach: fade w zależności od odległości kamery
const letterZoom = () => THREE.MathUtils.clamp((26 - camera.position.distanceTo(controls.target)) / 8, 0, 1);

// ---------- start ----------
$('#wheel').appendChild(buildCodonWheel(insert));
$('#btn-del').onclick = () => {
  if (state.selected >= 0) {
    state.seq = state.seq.slice(0, state.selected) + state.seq.slice(state.selected + 1);
    state.selected = -1;
    onSeqChanged();
  }
};
$('#btn-clear').onclick = () => { state.seq = ''; state.cursor = 0; state.selected = -1; onSeqChanged(); };
$('#btn-demo').onclick = () => { state.seq = DEFAULT_SEQ; state.cursor = DEFAULT_SEQ.length; state.selected = -1; onSeqChanged(); };
addEventListener('keydown', (e) => {
  if (e.key === 'Backspace' && state.selected >= 0 && e.target.tagName !== 'INPUT') {
    e.preventDefault();
    $('#btn-del').click();
  }
});
document.querySelectorAll('#tabs button').forEach((b) => (b.onclick = () => setStage(b.dataset.stage)));
// Play/Stop = przełącznik automatycznego obrotu kamerą (punkt 8)
$('#btn-play').onclick = () => {
  autoSpin = !autoSpin;
  $('#btn-play').textContent = autoSpin ? '■ Stop' : '▶ Play';
  controls.autoRotate = autoSpin;
};
$('#btn-play').textContent = autoSpin ? '■ Stop' : '▶ Play';
$('#reset-view').onclick = () => active?.enter();
$('#zoom-in').onclick = () => zoom(0.8);
$('#zoom-out').onclick = () => zoom(1.25);
$('#simplified-cb').onchange = (e) => { state.simplified = e.target.checked; if (state.data) setStage(state.stage); };
$('#hide-h-cb').onchange = (e) => { state.hideH = e.target.checked; if (!state.simplified) setStage(state.stage); };

const clock = new THREE.Clock();
function animate() {
  requestAnimationFrame(animate);
  const dt = Math.min(clock.getDelta(), 0.1);
  controls.update();
  active?.update?.(dt);
  renderer.render(scene, camera);
}

resize();
renderChain();
const hashStage = location.hash.slice(1);
state.stage = stageFactories[hashStage] ? hashStage : 'dna';
const step = parseFloat(new URLSearchParams(location.search).get('step') || '0');
if (new URLSearchParams(location.search).get('simplified') === '1') { $('#simplified-cb').checked = true; state.simplified = true; }
state.geom = await fetch('./data/geom.json').then((r) => r.json());
setStage(state.stage);   // buduj etap od razu — analyze() wraca wcześnie przy pustej sekwencji (#test bez danych)
await analyze();
if (step > 0 && active) for (let i = 0; i < step * 10; i++) active.update(0.1);
animate();
