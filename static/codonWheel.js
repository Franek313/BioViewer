// ---------- koło kodonów (klasyczne, NCBI-style) ----------
// Kolejność zegarowa zgodna z obrazem referencyjnym: ćwiartki C, G, U, A zaczynając od góry.
const CODON_ORDER = [
  'CAC','CAU','CAG','CAA','CCU','CCC','CCA','CCG','CGU','CGC','CGA','CGG','CUU','CUC','CUA','CUG',
  'GAU','GAC','GAA','GAG','GCU','GCC','GCA','GCG','GGU','GGC','GGA','GGG','GUU','GUC','GUA','GUG',
  'UAU','UAC','UAA','UAG','UCU','UCC','UCA','UCG','UGU','UGC','UGA','UGG','UUU','UUC','UUA','UUG',
  'AAU','AAC','AAA','AAG','ACU','ACC','ACA','ACG','AGU','AGC','AGA','AGG','AUU','AUC','AUA','AUG',
];

// klasyczna tabela genetyczna (kodony rosnąco: UUU, UUC, ... GGG)
const AA1 = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const CODON_AA = {};
{
  const B = 'UCAG';
  let i = 0;
  for (const b1 of B) for (const b2 of B) for (const b3 of B) CODON_AA[b1 + b2 + b3] = AA1[i++];
}

const NAME = {
  A: 'Alanine', R: 'Arginine', N: 'Asparagine', D: 'Aspartic acid', C: 'Cysteine',
  Q: 'Glutamine', E: 'Glutamic acid', G: 'Glycine', H: 'Histidine', I: 'Isoleucine',
  L: 'Leucine', K: 'Lysine', M: 'Methionine', F: 'Phenylalanine', P: 'Proline',
  S: 'Serine', T: 'Threonine', W: 'Tryptophan', Y: 'Tyrosine', V: 'Valine', '*': 'STOP',
};
const ABBR = {
  A: 'Ala', R: 'Arg', N: 'Asn', D: 'Asp', C: 'Cys', Q: 'Gln', E: 'Glu', G: 'Gly',
  H: 'His', I: 'Ile', L: 'Leu', K: 'Lys', M: 'Met', F: 'Phe', P: 'Pro', S: 'Ser',
  T: 'Thr', W: 'Trp', Y: 'Tyr', V: 'Val', '*': 'STP',
};

const WCOL = { green: '#52d726', cyan: '#8ee3f2', gray: '#8a94a0', inner: '#e05252', center: '#f6d64a', line: '#fff' };

// 0° = góra, dodatnio zegarowo
function polar(r, deg) {
  const a = ((deg - 90) * Math.PI) / 180;
  return [r * Math.cos(a), r * Math.sin(a)];
}

function arcPath(r0, r1, a0, a1) {
  const [x0, y0] = polar(r1, a0), [x1, y1] = polar(r1, a1);
  const [x2, y2] = polar(r0, a1), [x3, y3] = polar(r0, a0);
  const big = a1 - a0 > 180 ? 1 : 0;
  return `M${x0.toFixed(2)} ${y0.toFixed(2)} A${r1} ${r1} 0 ${big} 1 ${x1.toFixed(2)} ${y1.toFixed(2)} ` +
         `L${x2.toFixed(2)} ${y2.toFixed(2)} A${r0} ${r0} 0 ${big} 0 ${x3.toFixed(2)} ${y3.toFixed(2)} Z`;
}

// ćwiartka koła: od środka po promień r — klikalne pola zasad w środku koła
function quadrantPath(r, a0, a1) {
  const [x0, y0] = polar(r, a0), [x1, y1] = polar(r, a1);
  return `M0 0 L${x0.toFixed(2)} ${y0.toFixed(2)} A${r} ${r} 0 0 1 ${x1.toFixed(2)} ${y1.toFixed(2)} Z`;
}

const SVGNS = 'http://www.w3.org/2000/svg';
function el(tag, attrs, parent) {
  const e = document.createElementNS(SVGNS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (parent) parent.appendChild(e);
  return e;
}

// tekst w kole: styczny (wzdłuż łuku, domyślnie) lub promienny (wzdłuż promienia, radial=true).
// styczny: na dolnej półkoli (y > 0) obracamy o 180°, żeby nie był "do góry nogami".
// promienny: czytelny wzdłuż promienia — na lewej półkuli (deg 180–360) też dodajemy 180°,
// bo "na zewnątrz" tam odwraca literaki; dzięki temu minden jest czytelnie.
function arcText(parent, r, deg, str, font, fill = '#000', radial = false) {
  const [x, y] = polar(r, deg);
  let rot = radial ? deg - 90 : deg;
  if (radial) { if (deg > 180) rot += 180; }
  else if (y > 0) rot += 180;
  const t = el('text', {
    x, y, transform: `rotate(${rot.toFixed(1)} ${x.toFixed(1)} ${y.toFixed(1)})`,
    'text-anchor': 'middle', 'dominant-baseline': 'middle',
    'font-family': '"Segoe UI", sans-serif', 'font-size': font, 'font-weight': 700, fill,
  }, parent);
  t.textContent = str;
  return t;
}
// Buduje koło kodonów; onPick(dnaTriplet) — klik w kodon LUB w literę
// trzeciej pozycji (wewnętrzny pierścień) wstawia dokładnie ten triplet.
export function buildCodonWheel(onPick) {
  const svg = el('svg', { viewBox: '-205 -205 410 410', class: 'codon-wheel' });
  // od środka: żółte ćwiartki (0–98) → pomarańczowy (98–128) → czerwone przyciski (128–163) → zielone skróty (163–198)
  const RG = [153, 198], RO = [98, 128], RI = [128, 153];
  const STEP = 360 / CODON_ORDER.length;

  // zielony pierścień (na zewnątrz): grupy sąsiednich kodonów tego samego aminokwasu
  let s = 0;
  while (s < CODON_ORDER.length) {
    let e = s + 1;
    while (e < CODON_ORDER.length && CODON_AA[CODON_ORDER[e]] === CODON_AA[CODON_ORDER[s]]) e++;
    const aa = CODON_AA[CODON_ORDER[s]];
    const a0 = s * STEP, a1 = e * STEP, mid = (a0 + a1) / 2;
    el('path', { d: arcPath(RG[0], RG[1], a0, a1), fill: 'none', stroke: WCOL.line, 'stroke-width': 2 }, svg);
    arcText(svg, 175, mid, ABBR[aa], 15, '#fff', true);
    s = e;
  }

  // szary pierścień: 16 sect po 22.5° (4 na każdą żółtą ćwiartkę) — litery 2. pozycji.
  // każda sect pokrywa 4 kodony (4. pozycji); na razie bez akcji kliknięcia.
  const SECOND = ['A', 'C', 'G', 'T'];
  for (let q = 0; q < 4; q++) {
    for (let k = 0; k < 4; k++) {
      const a0 = q * 90 + k * 22.5, a1 = a0 + 22.5, mid = a0 + 11.25;
      el('path', { d: arcPath(RO[0], RO[1], a0, a1), fill: 'none', stroke: WCOL.line, 'stroke-width': 1.5 }, svg);
      arcText(svg, 113, mid, SECOND[k], 20, '#fff');
    }
  }

  // czerwony pierścień: litera 3. pozycji DNA — tymina T zamiast uracylu U;
  // klik wstawia cały triplet DNA danego kodonu
  CODON_ORDER.forEach((cod, i) => {
    const a0 = i * STEP, a1 = a0 + STEP, mid = a0 + STEP / 2;
    const dna = cod.replaceAll('U', 'T');
    const title = `${cod} → ${NAME[CODON_AA[cod]]} · DNA: ${dna}`;
    const l = el('path', { d: arcPath(RI[0], RI[1], a0, a1), fill: WCOL.inner, stroke: WCOL.line, 'stroke-width': 1.5, class: 'cw-seg cw-letter' }, svg);
    el('title', {}, l).textContent = title;
    l.addEventListener('click', () => onPick(dna));
    arcText(svg, 140.5, mid, dna[2], 16, '#000');
  });

  // środek (żółty): 4 ćwiartki zasad DNA — klik w środku wstawia jedną zasadę (A/T/C/G)
  for (const [a0, a1, ch] of [[0, 90, 'C'], [90, 180, 'G'], [180, 270, 'T'], [270, 360, 'A']]) {
    const q = el('path', { d: quadrantPath(98, a0, a1), fill: WCOL.center, stroke: WCOL.line, 'stroke-width': 2, class: 'cw-seg' }, svg);
    el('title', {}, q).textContent = `Insert ${ch}`;
    q.addEventListener('click', () => onPick(ch));
    const [x, y] = polar(50, (a0 + a1) / 2);
    const t = el('text', { x, y, 'text-anchor': 'middle', 'dominant-baseline': 'middle',
      'font-family': '"Segoe UI", sans-serif', 'font-size': 44, 'font-weight': 800, fill: '#000' }, svg);
    t.textContent = ch;
  }
  return svg;
}