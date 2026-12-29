// Exécution : références, analyse de chaque cas par le moteur de JANUS, verdicts.

import { parseABIF } from '../../src/abif.js';
import { analyzeRead, mergeCalls, DEFAULTS } from '../../src/decompose.js';
import { loadGene, fetchGenBank, cdsOfTranscript, referenceFromRecord, referenceFromGenBank } from '../../src/reference.js';
import { parseVariantC, variantKey, hgvsNames } from '../../src/hgvs.js';
import { translate, THREE } from '../../src/protein.js';
import { caseKey, strip, restore } from './journal.js';
import { appLogic } from './app-logic.gen.js';

/**
 * NCBI refuse plus de 3 requêtes par seconde (HTTP 429) : un tableau de plusieurs gènes les enchaîne plus
 * vite. Les requêtes passent donc une par une, espacées, et un refus est retenté.
 */
export function throttleNcbi(gap = 400, retries = 5) {
  const direct = globalThis.fetch.bind(globalThis), wait = ms => new Promise(r => setTimeout(r, ms));
  let queue = Promise.resolve();
  globalThis.fetch = (...args) => {
    const request = queue.then(async () => {
      for (let i = 0; ; i++) {
        await wait(gap);
        const response = await direct(...args);
        if (response.status !== 429 || i === retries) return response;
        await wait(1000 * 2 ** i);
      }
    });
    queue = request.catch(() => {});
    return request;
  };
}

const base = id => String(id).trim().toUpperCase().replace(/\.\d+$/, '');
const titleGene = ref => ref.definition?.match(/\(([A-Za-z0-9-]+)\)/)?.[1]?.toUpperCase();

/**
 * Fournisseur de références, une par gène et transcrit. Un fichier GenBank présent dans le dossier est
 * prioritaire ; sinon NCBI, comme dans JANUS (seul le symbole du gène est envoyé).
 */
export function referenceProvider(genbankTexts = []) {
  const locals = genbankTexts.map(text => ({ text, ref: referenceFromGenBank(text) }));
  const cache = new Map();
  const load = async (gene, transcript, onProgress) => {
    const local = locals.find(x => titleGene(x.ref) === gene) || locals.find(x => x.ref.transcripts.some(t => t.gene.toUpperCase() === gene));
    const pick = list => {
      const t = list.find(x => x.id === transcript) || list.find(x => base(x.id) === base(transcript));
      if (!t) throw new Error(`transcrit ${transcript} absent de la référence de ${gene}`);
      return t.id;
    };
    if (local) {
      const own = local.ref.transcripts.filter(t => t.gene.toUpperCase() === gene);
      if (!transcript && !own.length) throw new Error(`aucun transcrit de ${gene} dans le fichier GenBank`);
      return referenceFromGenBank(local.text, transcript ? pick(local.ref.transcripts) : (own.find(t => /MANE Select/i.test(t.note)) || own[0]).id);
    }
    const ref = await loadGene(gene, onProgress);
    // Une référence NG_ décrit aussi les gènes voisins, et loadGene peut retenir le transcrit de l'un d'eux
    // (ZAR1L pour BRCA2) : à défaut de transcrit dans le tableau, on prend le premier du gène demandé.
    const own = ref.transcripts.filter(t => t.gene.toUpperCase() === gene);
    const id = transcript ? pick(ref.transcripts) : (own.find(t => /MANE Select/i.test(t.note)) || own[0])?.id;
    if (!id) throw new Error(`aucun transcrit de ${gene} dans ${ref.accession}`);
    return id === ref.transcript?.id ? ref : referenceFromRecord(ref.record, id);
  };
  return (gene, transcript = '', onProgress = () => {}) => {
    const key = `${gene}|${transcript}`;
    if (!cache.has(key)) {
      const ref = load(gene, transcript, onProgress);
      cache.set(key, ref);
      ref.catch(() => cache.delete(key)); // un échec de réseau n'est pas retenu pour les lignes suivantes
    }
    return cache.get(key);
  };
}

const codingSeq = ref => ref.mapper.exons.map(([a, b]) => ref.seq.slice(a - 1, b)).join('').slice(ref.cds.cdsStart - 1, ref.cds.cdsEnd);
const versions = new Map();
/**
 * Le tableau cite souvent une version antérieure du transcrit (NM_000059.3 pour NM_000059.4). La
 * numérotation c. est la même si la séquence codante est identique : on le vérifie auprès de NCBI.
 */
function compareVersions(asked, ref) {
  const key = `${asked}|${ref.transcript.id}`;
  if (!versions.has(key)) versions.set(key, (async () => {
    const note = `${asked} demandé, ${ref.transcript.id} utilisé`;
    try {
      const nm = await fetchGenBank(asked), cds = cdsOfTranscript(nm);
      const old = nm.seq.slice(cds.cdsStart - 1, cds.cdsEnd), now = codingSeq(ref);
      if (old === now) return { note: `${note} : séquence codante identique`, ok: true };
      if (old.length === now.length) return { note: `${note} : même longueur codante, quelques bases différentes`, ok: true };
      return { note: `${note} : longueurs codantes différentes, numérotation à vérifier`, ok: false };
    } catch { return { note: `${note} : équivalence non vérifiée`, ok: false }; }
  })());
  return versions.get(key);
}

/** Charge la référence du cas et contrôle ses mutations ; une ligne incohérente reçoit c.error. */
export async function prepareCase(c, getReference, onProgress) {
  if (c.error || c.excluded) return;
  try {
    c.ref = await getReference(c.gene, c.transcript, onProgress);
    if (!c.ref.mapper) throw new Error('coordonnées c. indisponibles sur cette référence');
    if (c.transcript.includes('.') && c.transcript !== c.ref.transcript.id) {
      c.version = await compareVersions(c.transcript, c.ref);
      if (!c.version.ok) c.warnings.push(c.version.note);
    }
    // JANUS accepte une position après la fin du CDS (elle tombe dans la région 3′) : ici, c'est le signe
    // d'un gène ou d'une mutation mal reporté dans le tableau.
    const length = c.ref.cds.cdsEnd - c.ref.cds.cdsStart + 1;
    for (const text of [c.mutation, ...c.known].filter(Boolean)) {
      const last = Math.max(...[...text.matchAll(/(?<=[._])(\d+)/g)].map(m => Number(m[1])));
      if (last > length) throw new Error(`${text} dépasse la fin de la séquence codante de ${c.gene} (c.${length}) : gène ou mutation à corriger`);
    }
    if (c.mutation) {
      const v = c.variant = parseVariantC(c.mutation, c.ref).variant;
      if (v.del === v.ins) throw new Error('la mutation ne change pas la séquence');
      c.name = hgvsNames(v, c.ref).c.split(':')[1];
      if (v.del.length > DEFAULTS.maxDeletion || v.ins.length > DEFAULTS.maxInsertion) {
        c.excluded = `${v.del.length > DEFAULTS.maxDeletion ? `délétion de ${v.del.length} nt` : `insertion de ${v.ins.length} nt`}, au-delà de ce que JANUS recherche (${DEFAULTS.maxDeletion} nt supprimés, ${DEFAULTS.maxInsertion} insérés)`;
        return;
      }
      // Le premier acide aminé d'une description p. est celui de la référence : s'il n'y est pas, la
      // mutation n'est pas sur ce gène (ou ce transcrit), même si sa position c. existe.
      const p = c.protein.match(/^([A-Z][a-z]{2})(\d+)$/);
      const aa = p && THREE[translate(codingSeq(c.ref))[Number(p[2]) - 1]];
      if (p && aa !== p[1]) throw new Error(`p. du tableau incohérente : l’acide aminé ${p[2]} de ${c.gene} est ${aa ?? 'absent'}, pas ${p[1]} : gène ou mutation à corriger`);
    }
    for (const k of c.known) parseVariantC(k, c.ref);
  } catch (e) { c.error = e.message; }
}

/** Analyse des lectures d'un cas : mêmes étapes que le bouton « Analyser » de JANUS, paramètres par défaut. */
export async function analyse(c) {
  const results = [], failed = [];
  for (const file of c.reads) {
    let buffer;
    try { buffer = await file.arrayBuffer(); } catch (e) { throw new Error(`fichier inaccessible, dossier partagé déconnecté ? (${e.message})`); }
    try {
      const read = parseABIF(buffer);
      read.name = file.name;
      results.push(analyzeRead(read, c.ref, {}));
    } catch (e) { failed.push({ name: file.name, reason: e.message.replace(file.name, '').replace(/^\s*:\s*/, '') }); }
  }
  const state = { ref: c.ref, results, failed, merged: mergeCalls(results.filter(r => r.quality.verdict !== 'illisible'), c.ref), sought: null };
  return { state, app: appLogic(state) };
}

const shortName = v => (v.names.c || v.names.g).split(':')[1];

/** Verdicts d'un cas. `others` : cas de même référence, dont les mutations servent de contrôles croisés. */
export async function evaluateCase(c, others = []) {
  const { state, app } = await analyse(c);
  const usable = state.results.filter(r => r.quality.verdict !== 'illisible');
  // Sans lecture analysée, JANUS ne rend aucun verdict : non concluant.
  const seek = text => (state.results.length ? app.seek(text) : { found: null, near: null, reads: [], outcome: 'non concluant', reason: 'aucune lecture reconnue sur ce gène ou lisible' });
  const explained = s => (s.foundAs ?? [s.found]).filter(Boolean);

  const known = new Set(c.known.flatMap(k => explained(seek(k))));
  const r = { line: c.line, id: c.id, gene: c.gene, transcript: c.ref.transcript.id, expected: c.expected, mutation: c.name || '', case: c,
    type: c.variant?.type ?? '', size: c.variant ? Math.max(c.variant.del.length, c.variant.ins.length) : 0,
    targeted: null, blind: null, reason: '', called: '', status: '', genotype: '', fractions: '', decoys: [],
    reads: state.results.map(x => ({ name: x.name, strand: x.strand, quality: x.quality.verdict, evidence: '' })), failed: state.failed };

  let s = null;
  if (c.mutation) {
    s = seek(c.mutation);
    for (const x of s.reads) r.reads.find(y => y.name === x.result.name && !y.evidence).evidence = app.READ_VERDICT[x.evidence];
    r.reason = s.reason ?? '';
    const hit = s.found ?? s.near;
    if (hit) {
      r.called = (s.found ? explained(s) : [s.near]).map(shortName).join(' + ');
      r.status = hit.status;
      r.genotype = hit.genotype;
      r.fractions = hit.reads.map(x => x.alleleFraction).filter(Number.isFinite).map(f => `${Math.round(100 * f)} %`).join(' / ');
    }
    r.targeted = s.outcome === 'non concluant' ? 'NC' : c.expected === 'présent' ? (s.outcome === 'trouvé' ? 'VP' : 'FN') : s.outcome === 'trouvé' ? 'FP' : 'VN';
  }
  const carrier = c.expected === 'présent';
  const accounted = new Set([...known, ...(carrier && s ? [...explained(s), s.near] : [])]);
  const extras = state.merged.filter(v => !accounted.has(v));
  r.extras = extras.map(v => ({ name: shortName(v), status: v.status, genotype: v.genotype }));

  if (carrier) {
    r.blind = s.found ? (explained(s).every(v => v.status === 'confirmé F/R') ? 'confirmé' : 'à confirmer')
      : s.near ? 'autre nom' : s.reads.some(app.isRead) ? 'manqué' : 'NC';
  } else {
    // Sans variant recherché, JANUS ne conclut pas tant qu'un variant reste à confirmer (v0.11.1).
    r.blind = !usable.length ? 'NC' : extras.some(v => v.status === 'confirmé F/R')
      // « Non détecté » porte sur la mutation recherchée : un autre variant peut être réel, à relire.
      ? (c.expected === 'aucun' ? 'appel en trop' : 'autre appel') : extras.length ? 'NC' : 'sans appel';
  }

  // Contrôles croisés : seulement si la position est lue, et hors variants que le cas porte ou pourrait porter.
  const own = new Set([c.variant && variantKey(c.variant), ...c.known.map(k => variantKey(parseVariantC(k, c.ref).variant))]);
  const covered = v => usable.some(r => v.pos + 1 >= r.refStart && v.pos <= r.refEnd);
  for (const o of others.filter(x => covered(x.variant))) {
    const key = variantKey(o.variant);
    if (own.has(key)) continue;
    own.add(key);
    const d = seek(o.mutation);
    if (d.found || d.near || d.reads.some(app.isRead)) r.decoys.push({ name: o.name, outcome: d.outcome, reason: d.reason ?? '' });
  }
  return r;
}

const digest = async buffer => [...new Uint8Array(await crypto.subtle.digest('SHA-256', buffer))].map(b => b.toString(16).padStart(2, '0')).join('');

/** Signal mesuré par le moteur en face d'une substitution : base lue, part de chaque base, seuil d'appel. */
function measure(result, v) {
  const col = result.cols.find(x => x.t !== null && x.q !== null && result.winStart + x.t === v.pos);
  if (!col) return 'position non lue';
  const x = result.profile[col.q], part = b => Math.round(100 * x.h['ACGT'.indexOf(b)] / Math.max(1, x.h.reduce((a, b) => a + b, 0)));
  const near = result.profile.slice(Math.max(0, col.q - 10), col.q + 11).map(y => y.h.slice().sort((a, b) => b - a)[2]).sort((a, b) => a - b);
  const noise = near[Math.floor(near.length / 2)] || 0, weak = Math.min(x.h['ACGT'.indexOf(v.del)], x.h['ACGT'.indexOf(v.ins)]);
  return `base ${x.index + 1}, ${v.del} ${part(v.del)} %, ${v.ins} ${part(v.ins)} %, plus petit pic / bruit ${noise ? (weak / noise).toFixed(1).replace('.', ',') : 'sans bruit'}, allèles ${col.a1}/${col.a2}`;
}

/**
 * Contrôle d'un verdict contesté : compare les fichiers du cas à ceux que l'utilisateur a ouverts dans JANUS, par
 * leur contenu, puis analyse chacun seul et les réunit. Renvoie des lignes de texte sans aucun nom de fichier.
 */
export async function compareFiles(c, files) {
  const load = async (file, label) => { const buffer = await file.arrayBuffer(); return { label, hash: await digest(buffer), file: { name: label, arrayBuffer: async () => buffer.slice(0) } }; };
  const own = [], chosen = [];
  for (const [i, f] of c.reads.entries()) own.push(await load(f, `évaluation ${i + 1}`));
  for (const [i, f] of files.entries()) chosen.push(await load(f, `choisi ${i + 1}`));
  const lines = [`${c.gene} ${c.name}, ${c.ref.transcript.id}`];
  const describe = async (list, title) => {
    const { state, app } = await analyse({ ...c, reads: list.map(x => x.file) });
    if (!state.results.length) return lines.push(`${title} : lecture ignorée (${state.failed[0]?.reason})`);
    const s = app.seek(c.mutation);
    lines.push(`${title} : ${s.found ? `trouvé (${s.found.status})` : s.outcome}`);
    if (list.length === 1) for (const r of state.results) lines.push(`    ${r.strand === '+' ? 'Forward' : 'Reverse'}, ${r.quality.verdict}${c.variant.type === 'snv' ? `, ${measure(r, c.variant)}` : ''}`);
  };
  for (const x of own) await describe([x], x.label);
  await describe(own, 'évaluation, toutes les lectures réunies');
  for (const x of chosen) {
    const same = own.filter(o => o.hash === x.hash).map(o => o.label);
    const namesake = c.reads.some(f => f.name === files[chosen.indexOf(x)].name);
    await describe([x], `${x.label} (${same.length ? `contenu identique à ${same.join(', ')}` : namesake ? 'même nom qu’un fichier de l’évaluation, contenu différent' : 'absent de l’évaluation'})`);
  }
  if (chosen.length > 1) await describe(chosen, 'fichiers choisis, réunis');
  return lines;
}

/** Captures d'un cas (nouvelle analyse, à la demande) : mêmes images que dans JANUS. */
export async function captures(c) {
  const { state, app } = await analyse(c);
  if (!state.results.length) return [];
  const call = v => app.variantCaptures(v).map(x => ({ src: x.src, name: x.result.name, text: `${x.result.strand === '+' ? 'Forward' : 'Reverse'} : ${shortName(v)}, ${v.status}` }));
  if (!c.mutation) return state.merged.flatMap(call);
  const s = app.seek(c.mutation);
  const out = s.found ? (s.foundAs ?? [s.found]).flatMap(call) : s.near ? call(s.near) : [];
  const seen = s.found ? [] : s.reads.filter(x => x.center !== null).map(x => ({ src: app.soughtCapture(s.variant, x), name: x.result.name, text: `${x.result.strand === '+' ? 'Forward' : 'Reverse'} : ${app.READ_VERDICT[x.evidence]}` }));
  return [...out, ...seen];
}

/** Rend la main à la page. Pas de setTimeout : le navigateur le ralentit à une fois par minute dans un onglet caché. */
const breathe = () => new Promise(resolve => {
  const { port1, port2 } = new MessageChannel();
  port1.onmessage = () => { port1.close(); resolve(); };
  port2.postMessage(0);
});

/**
 * Évalue tous les cas valides, l'un après l'autre. Avec un journal (journal.js), chaque résultat est mémorisé
 * dès qu'il est obtenu, et un cas déjà analysé à l'identique est repris sans nouvelle analyse.
 */
export async function evaluateLot(cases, { onProgress = () => {}, stopped = () => false, journal = null, onResult = async () => {} } = {}) {
  const valid = cases.filter(c => !c.error && !c.excluded), out = [];
  // Contrôles croisés : mutations détectées dans le lot, une fois chacune, par référence.
  const decoys = new Map();
  for (const c of valid) {
    if (!decoys.has(c.ref)) decoys.set(c.ref, new Map());
    if (c.expected === 'présent') decoys.get(c.ref).set(variantKey(c.variant), c);
  }
  let resumed = 0;
  for (const [i, c] of valid.entries()) {
    if (stopped()) break;
    onProgress({ index: i, total: valid.length, resumed, current: c });
    await breathe();
    try {
      const others = [...decoys.get(c.ref).values()], key = journal && await caseKey(c, others);
      const stored = journal && await journal.get(key);
      if (stored) { out.push(restore(stored, c)); resumed++; }
      else {
        const r = await evaluateCase(c, others);
        out.push(r);
        await journal?.put(key, strip(r, c));
      }
    } catch (e) { c.error = `erreur pendant l’analyse : ${e.message}`; } // non mémorisé : refait à la reprise
    await onResult(out);
  }
  return { results: out, resumed };
}
