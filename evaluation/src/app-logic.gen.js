// FICHIER GÉNÉRÉ par evaluation/build.js à partir de src/app.js : ne pas modifier.
import { complement } from '../../src/sequence.js';
import { readEvidence, soughtOutcome } from '../../src/sought.js';
import { snapshot } from '../../src/trace-view.js';
import { mutantBox } from '../../src/mutant.js';
import { proteinName, translate, THREE } from '../../src/protein.js';
import { variantLocation, parseVariantC, variantKey, hgvsNames } from '../../src/hgvs.js';

/** Fonctions de l'interface de JANUS, appliquées à `state` au lieu de la page. */
export function appLogic(state) {
  const report = { images: new Map() };
  let soughtText = '';
  const $ = id => (id === 'sought' ? { value: soughtText } : {});
  const renderSought = () => {}, renderVariants = () => {};
  const renderSoughtError = message => { throw new Error(message); };

const READ_VERDICT = {
  direct: 'variant appelé',
  modèle: 'variant confirmé par modélisation (lecture débutant dans la zone décalée)',
  signal: 'signal compatible avec le variant, mais non appelé : à vérifier sur le chromatogramme',
  absent: 'pas de signal du variant à cette position',
  'non couverte': 'position non couverte',
  extrémité: 'non informative à cette position (trop près d’une extrémité)',
  'zone illisible': 'non informative à cette position (signal local illisible)',
};

const isRead = x => ['direct', 'modèle', 'signal', 'absent'].includes(x.evidence);

function centerFor(result, g) {
  let center = null, best = Infinity;
  for (const [k, a] of annotationsOf(result).map) if (a.g && Math.abs(a.g - g) < best) { best = Math.abs(a.g - g); center = k; }
  return best <= 2 ? center : null;
}

function equivalentCalls(v) {
  const seq = state.ref.seq, A = v.pos - 40, B = v.pos + v.del.length + 40;
  const apply = vars => {
    let out = '', cur = A;
    for (const x of [...vars].sort((a, b) => a.pos - b.pos)) {
      if (x.pos < cur || x.pos + x.del.length > B) return null;
      out += seq.slice(cur, x.pos) + x.ins;
      cur = x.pos + x.del.length;
    }
    return out + seq.slice(cur, B);
  };
  const target = apply([v]);
  const near = state.merged.filter(m => m.pos + m.del.length >= v.pos - 20 && m.pos <= v.pos + v.del.length + 20);
  for (let size = 1; size <= Math.min(3, near.length); size++) {
    const pick = (start, acc) => {
      if (acc.length === size) return apply(acc) === target ? acc : null;
      for (let i = start; i < near.length; i++) { const r = pick(i + 1, [...acc, near[i]]); if (r) return r; }
      return null;
    };
    const found = pick(0, []);
    if (found) return found;
  }
  return null;
}

function evaluateSought() {
  const text = $('sought').value.trim();
  state.sought = null;
  if (!text) { $('soughtStatus').hidden = true; renderVariants(); return; }
  if (!state.ref) return renderSoughtError('chargez d’abord une référence (étape 1)');
  let parsed;
  try { parsed = parseVariantC(text, state.ref); } catch (e) { return renderSoughtError(e.message, e.span); }
  const v = parsed.variant;
  Object.assign(v, { key: variantKey(v), names: hgvsNames(v, state.ref), protein: proteinName(v, state.ref), location: variantLocation(v, state.ref.mapper) });
  const s = { variant: v, transcript: parsed.transcript, found: null, near: null, reads: [] };
  if (state.results.length) {
    s.found = state.merged.find(m => m.key === v.key) || null;
    // Même allèle décrit autrement (ex. c.6405C>A + c.6407_6411del au lieu de c.6405_6409del) : trouvé.
    if (!s.found) {
      const group = equivalentCalls(v);
      if (group) { s.found = group.find(m => m.type !== 'snv') || group[0]; s.foundAs = group; }
    }
    // Indel de même bilan à quelques bases : probablement le même événement, nommé autrement.
    const net = x => x.ins.length - x.del.length;
    if (!s.found && v.type !== 'snv') s.near = state.merged.find(m => m.type !== 'snv' && net(m) === net(v) && Math.abs(m.pos - v.pos) <= 10) || null;
    for (const r of state.results.filter(x => x.quality.verdict !== 'illisible')) {
      const called = s.found?.reads.some(x => x.result === r) ? 'direct' : s.found?.supportedBy.some(x => x.name === r.name) ? 'modèle' : null;
      s.reads.push({ result: r, strand: r.strand, evidence: readEvidence(r, v, state.ref.seq, called), center: centerFor(r, v.pos + 1) });
    }
    Object.assign(s, soughtOutcome(s));
  }
  state.sought = s;
  renderSought();
  renderVariants();
}

function annotationsOf(result) {
  const map = new Map(), gaps = new Map(), flip = result.strand === '-';
  const show = b => (flip && b !== '-' ? complement(b) : b);
  let pending = [], prev = null;
  for (const c of result.cols) {
    if (c.q === null) { pending.push({ genome: show(c.ref), g: result.winStart + c.t + 1 }); continue; }
    const k = result.profile[c.q].index;
    map.set(k, { genome: show(c.ref), a1: show(c.a1), a2: show(c.a2), g: c.t !== null ? result.winStart + c.t + 1 : null, mixed: c.mixed });
    if (pending.length && prev !== null) {
      // Forward : entre la base lue précédente et celle-ci. Reverse : la lecture parcourt la référence à
      // l'envers, les bases sautées viennent après celle-ci, dans l'ordre inverse.
      if (flip) gaps.set(k, pending.reverse()); else gaps.set(prev, pending);
    }
    pending = [];
    prev = k;
  }
  return { map, gaps };
}

function contextFor(result, flipped = false) {
  const ref = state.ref, m = ref.mapper;
  if (!m) return null;
  if (!ref._protein && ref.cds) {
    const spliced = m.exons.map(([s, e]) => ref.seq.slice(s - 1, e)).join('');
    ref._protein = translate(spliced.slice(ref.cds.cdsStart - 1));
  }
  const reverse = result.strand === '-' && !flipped;
  return g => {
    const region = m.region(g);
    let nearest = null;
    if (region.kind === 'intron') {
      // c.N+d : exon en amont (positions génomiques plus petites) ; c.N-d : exon en aval.
      const upstream = /\+\d+$/.test(m.c(g));
      nearest = { n: upstream ? region.n : region.next, left: upstream !== reverse };
    }
    let codon = null;
    const t = m.exonic(g);
    if (t !== null && ref.cds && ref._protein && t >= ref.cds.cdsStart && t <= ref.cds.cdsEnd) {
      const i = t - ref.cds.cdsStart, n = Math.floor(i / 3), aa = ref._protein[n] || 'X';
      codon = { n: n + 1, phase: i % 3, aa, aa3: aa === '*' ? 'Ter' : THREE[aa] || 'Xaa' };
    }
    return { region, nearest, codon };
  };
}

function alteredSpan(v) {
  if (v.del.length) return { from: v.pos + 1, to: v.pos + v.del.length };
  if (v.type === 'dup') return { from: v.pos - v.ins.length + 1, to: v.pos };
  return { from: v.pos, to: v.pos + 1 };
}

function variantCenter(result, v, fallback = null) {
  return centerFor(result, alteredSpan(v).from) ?? fallback;
}

function variantCaptures(v) {
  const sources = [
    ...v.reads.map(x => ({ result: x.result, center: variantCenter(x.result, v, x.readBase - 1), how: 'appel direct' })),
    ...v.supportedBy.map(x => {
      const result = state.results.find(r => r.name === x.name);
      if (!result) return null;
      // Base de la lecture la plus proche de la position du variant sur la référence.
      let center = null, best = Infinity;
      for (const [k, a] of annotationsOf(result).map) if (a.g && Math.abs(a.g - (v.pos + 1)) < best) { best = Math.abs(a.g - (v.pos + 1)); center = k; }
      return center === null ? null : { result, center, how: 'confirmé par modélisation' };
    }),
  ].filter(Boolean);
  return sources.map(({ result, center, how }) => {
    const key = `${v.key}|${result.name}`;
    const mut = mutantBox(result, v), size = mut ? mut.to - mut.from + 1 : 1;
    // Altération plus large que la capture : on en montre le début.
    const middle = !mut ? center : size > 30 ? mut.from : Math.floor((mut.from + mut.to) / 2);
    const marked = mut ? Array.from({ length: size }, (_, i) => mut.from + i) : [center];
    if (!report.images.has(key)) {
      const ann = annotationsOf(result);
      report.images.set(key, snapshot(result.read, ann.map, marked, middle, { gaps: ann.gaps, context: contextFor(result), box: mut ?? { genome: alteredSpan(v) } }));
    }
    return { result, how, mut, marked, src: report.images.get(key) };
  });
}

function soughtCapture(v, x) {
  const key = `recherche|${v.key}|${x.result.name}`;
  if (!report.images.has(key)) {
    const ann = annotationsOf(x.result);
    report.images.set(key, snapshot(x.result.read, ann.map, [x.center], x.center, { gaps: ann.gaps, context: contextFor(x.result), box: { genome: alteredSpan(v) } }));
  }
  return report.images.get(key);
}

  /** Équivaut à saisir `text` dans le champ « Variant recherché » ; lève une erreur s'il est invalide. */
  const seek = text => { soughtText = text; evaluateSought(); return state.sought; };
  return { seek, isRead, READ_VERDICT, variantCaptures, soughtCapture };
}
