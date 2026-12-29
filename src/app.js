// Interface de JANUS : chargement de la référence, analyse des .ab1, résultats et chromatogramme.

import { parseABIF } from './abif.js';
import { analyzeRead, mergeCalls } from './decompose.js';
import { manualCall, readEvidence, soughtOutcome } from './sought.js';
import { fetchGenBank, loadGene, referenceFromRecord, referenceFromFasta, referenceFromGenBank, preferredTranscript, listTranscripts } from './reference.js';
import { complement } from './sequence.js';
import { alignStrings } from './align.js';
import { TraceView, snapshot } from './trace-view.js';
import { mutantBox } from './mutant.js';
import { CLASSES, classOf, conclusion, geneOf } from './report.js';
import { NAME, releaseLabel } from './version.js';

document.getElementById('release').textContent = releaseLabel();
import { proteinName, translate, THREE } from './protein.js';
import { variantLocation, parseVariantC, variantKey, hgvsNames } from './hgvs.js';
import { directCheck, explainDiscrepancy, explainShift } from './check.js';
import { genomicMapping, gnomadId, gnomadFrequencies, gnomadUrl } from './gnomad.js';

const $ = id => document.getElementById(id);
const state = { ref: null, ngRecord: null, localGenBank: null, results: [], failed: [], merged: [],
  // Chromatogramme : position génomique suivie (variant cliqué, base sélectionnée), brin préféré, et
  // lecture Reverse affichée dans le sens du gène (retournée, bases complémentées) ou non.
  focus: null, strandPref: '+', flipReverse: false };
try { state.flipReverse = localStorage.getItem('janus.flip') === '1'; } catch { /* facultatif */ }

const TYPE_LABEL = { snv: 'SNV', del: 'délétion', dup: 'duplication', ins: 'insertion', delins: 'délétion-insertion' };

function setStatus(id, text, error = false) {
  const el = $(id);
  el.textContent = text;
  el.hidden = false;
  el.classList.toggle('error', error);
}

function option(value, text) {
  const o = document.createElement('option');
  o.value = value;
  o.textContent = text;
  return o;
}

function cell(tr, content, className) {
  const td = document.createElement('td');
  if (content instanceof Node) td.append(content); else td.textContent = content ?? '';
  if (className) td.className = className;
  tr.append(td);
  return td;
}

function tag(text, kind) {
  const s = document.createElement('span');
  s.className = 'tag ' + kind;
  s.textContent = text;
  return s;
}

// Aide : chaque bouton « ? » ouvre ou ferme le texte désigné par aria-controls.
for (const b of document.querySelectorAll('button.help')) {
  b.addEventListener('click', () => {
    const panel = $(b.getAttribute('aria-controls'));
    panel.hidden = !panel.hidden;
    b.setAttribute('aria-expanded', String(!panel.hidden));
  });
}

// ---------------------------------------------------------------------------
// 1. Référence

function describeReference(ref) {
  const lines = [`Référence : ${ref.accession} (${ref.seq.length.toLocaleString('fr-FR')} nt) · ${ref.source}`];
  if (ref.definition) lines.push(ref.definition);
  if (ref.transcript) {
    lines.push(`Transcrit : ${ref.transcript.id} · ${ref.transcript.exons.length} exons` + (ref.cds ? ` · CDS ${ref.cds.cdsStart}–${ref.cds.cdsEnd} du transcrit` : ''));
  } else {
    lines.push('Aucun transcrit sélectionné : nomenclature g. uniquement.');
  }
  if (ref.exonNumbering) lines.push(`Exons : ${ref.exonNumbering}.`);
  for (const w of ref.warnings) lines.push('⚠ ' + w);
  return lines.join('\n');
}

/**
 * Nouvelle analyse ou nouvelle référence : on oublie la position suivie (sinon le centrage gardait le
 * variant de la requête précédente).
 */
function resetTraceInfo() {
  state.focus = null;
  if ($('deconvDialog').open) $('deconvDialog').close();
}

function setReference(ref) {
  resetTraceInfo();
  state.ref = ref;
  markQuickGene(String(geneOf(ref) || '').toUpperCase());
  setStatus('refStatus', describeReference(ref));
  if (state.results.length) setStatus('readStatus', 'Référence modifiée : relancez l’analyse.');
}

function fillTranscripts(transcripts, selected = '') {
  const select = $('nmSelect');
  select.replaceChildren();
  select.append(option('', '— aucun (nomenclature g.) —'));
  for (const t of transcripts) {
    const label = `${t.id}${t.product ? ' — ' + t.product.slice(0, 80) : ''}${/MANE Select/i.test(t.note) ? ' · MANE Select' : ''}`;
    select.append(option(t.id, label));
  }
  select.value = selected;
  select.disabled = !transcripts.length;
}

/** Affiche une référence chargée depuis NCBI et sa liste de transcrits. */
function showLoaded(ref) {
  state.ngRecord = ref.record;
  state.localGenBank = null;
  fillTranscripts(ref.transcripts, ref.transcript?.id || '');
  setReference(ref);
}

async function loadGeneClick() {
  const gene = $('gene').value.trim();
  if (!gene) return setStatus('refStatus', 'Saisissez un symbole de gène (ex. BRCA2).', true);
  try {
    showLoaded(await loadGene(gene, text => setStatus('refStatus', text)));
    try { localStorage.setItem('janus.gene', gene); } catch { /* facultatif */ }
  } catch (e) {
    setStatus('refStatus', `Chargement impossible : ${e.message}. Vous pouvez saisir une accession NG_ précise ou importer un fichier local.`, true);
  }
}
$('loadGene').addEventListener('click', loadGeneClick);
$('gene').addEventListener('keydown', e => { if (e.key === 'Enter') $('loadGene').click(); });

// Accès rapide : un clic sur un gène fréquent le charge directement.
const QUICK_GENES = ['BRCA1', 'BRCA2', 'PALB2', 'RAD51C', 'RAD51D', 'PTEN', 'CDH1', 'MSH2', 'MSH6', 'MLH1'];
function markQuickGene(gene) {
  for (const b of $('geneChips').querySelectorAll('button')) b.setAttribute('aria-pressed', String(b.textContent === gene));
}
for (const gene of QUICK_GENES) {
  const b = document.createElement('button');
  b.type = 'button';
  b.textContent = gene;
  b.title = `Charger ${gene}`;
  b.setAttribute('aria-pressed', 'false');
  b.addEventListener('click', async () => {
    $('gene').value = gene;
    const chips = [...$('geneChips').querySelectorAll('button')];
    chips.forEach(c => { c.disabled = true; });
    try { await loadGeneClick(); } finally { chips.forEach(c => { c.disabled = false; }); }
  });
  $('geneChips').append(b);
}
try { const last = localStorage.getItem('janus.gene'); if (last) $('gene').value = last; } catch { /* facultatif */ }

$('loadNg').addEventListener('click', async () => {
  const acc = $('ngAccession').value.trim().toUpperCase();
  setStatus('refStatus', `Chargement de ${acc}…`);
  try {
    const record = await fetchGenBank(acc);
    const t = preferredTranscript(record, listTranscripts(record));
    showLoaded(await referenceFromRecord(record, t?.id || null));
  } catch (e) {
    setStatus('refStatus', `Chargement impossible : ${e.message}`, true);
  }
});

// Changer de transcrit reconstruit la référence (le NM_ est téléchargé une seule fois puis mémorisé).
$('nmSelect').addEventListener('change', async () => {
  const nm = $('nmSelect').value || null;
  try {
    if (state.localGenBank) setReference(referenceFromGenBank(state.localGenBank, nm));
    else if (state.ngRecord) {
      setStatus('refStatus', nm ? `Chargement du transcrit ${nm}…` : 'Construction de la référence…');
      setReference(await referenceFromRecord(state.ngRecord, nm));
    }
  } catch (e) {
    setStatus('refStatus', `Erreur : ${e.message}`, true);
  }
});

$('loadRefFile').addEventListener('click', async () => {
  const file = $('refFile').files[0];
  if (!file) return setStatus('refStatus', 'Choisissez un fichier GenBank ou FASTA.', true);
  try {
    const text = await file.text();
    if (/^LOCUS/m.test(text)) {
      const ref = referenceFromGenBank(text);
      state.localGenBank = text;
      state.ngRecord = null;
      fillTranscripts(ref.transcripts);
      setReference(ref);
      if (ref.transcripts.length) setStatus('refStatus', describeReference(ref) + '\nChoisissez un transcrit pour les coordonnées c.');
    } else {
      setReference(referenceFromFasta(text));
    }
  } catch (e) {
    setStatus('refStatus', `Fichier refusé : ${e.message}`, true);
  }
});

// ---------------------------------------------------------------------------
// 2. Analyse

// Paramètres réglables : valeur par défaut, libellé, et plage au-delà de laquelle l'analyse se dégrade.
const PARAMS = [
  { id: 'optRatio', key: 'ratio', def: 0.25, label: 'rapport secondaire / primaire', max: 0.35,
    why: 'au-dessus de 0,35, une partie des vrais doubles pics d’un hétérozygote n’est plus vue (risque d’indel mal nommé)' },
  { id: 'optSignal', key: 'minSignal', def: 0.08, label: 'signal minimal de l’allèle 2' },
  { id: 'optSnr', key: 'snrMin', def: 4, label: 'rapport signal / bruit d’un SNV' },
];
const options = () => Object.fromEntries(PARAMS.map(x => [x.key, Number($(x.id).value) || x.def]));
/** Paramètres différents des valeurs par défaut (affichés dans la page et le rapport). */
function changedParams() {
  const o = options();
  return PARAMS.filter(x => o[x.key] !== x.def).map(x => ({ ...x, value: o[x.key], risky: x.max !== undefined && o[x.key] > x.max }));
}
const paramText = list => list.map(x => `${x.label} ${String(x.value).replace('.', ',')} (défaut ${String(x.def).replace('.', ',')})`).join(', ');

$('analyze').addEventListener('click', async () => {
  const files = [...$('abFiles').files];
  if (!state.ref) return setStatus('readStatus', 'Chargez d’abord une référence (étape 1).', true);
  if (!files.length) return setStatus('readStatus', 'Choisissez au moins un fichier .ab1.', true);
  setStatus('readStatus', 'Analyse en cours…');
  await new Promise(r => setTimeout(r, 20));

  const results = [], failed = [];
  for (const file of files) {
    try {
      const read = parseABIF(await file.arrayBuffer());
      read.name = file.name;
      results.push(analyzeRead(read, state.ref, options()));
    } catch (e) {
      const reason = e.message.startsWith(file.name) ? e.message.slice(file.name.length).replace(/^\s*:\s*/, '') : e.message;
      failed.push({ name: file.name, reason });
    }
  }
  state.results = results;
  resetTraceInfo();
  state.failed = failed;
  $('gnomadStatus').hidden = true;
  // Une lecture illisible n'apporte que du bruit : ni appels, ni confirmation.
  state.merged = mergeCalls(results.filter(r => r.quality.verdict !== 'illisible'), state.ref);
  // Contrôle indépendant : bases du séquenceur alignées directement sur le génome.
  for (const r of results) r.check = r.quality.verdict === 'illisible' ? null : directCheck(r, state.ref);
  for (const v of state.merged) { v.protein = proteinName(v, state.ref); v.location = variantLocation(v, state.ref.mapper); }
  renderReads();
  renderVariants();
  renderTraceSelect();
  report.images = new Map(); // captures de l'analyse précédente
  evaluateSought();
  resetReport();
  setStatus('readStatus', readSummary(), !results.length);
  // Variant recherché absent : chromatogramme positionné sur sa position, sur la première lecture informative.
  const s = state.sought;
  if (s && !s.found) {
    const first = s.reads.find(x => x.center !== null && ['signal', 'absent'].includes(x.evidence)) || s.reads.find(x => x.center !== null);
    if (first) focusOn(s.variant.pos + 1, { r: first.result, center: first.center });
  }
});

// ---------------------------------------------------------------------------
// Variant recherché : trouvé ou non, et ce que dit chaque lecture à sa position.

/** Base de la lecture la plus proche d'une position génomique (null si la lecture ne la couvre pas). */
function centerFor(result, g) {
  let center = null, best = Infinity;
  for (const [k, a] of annotationsOf(result).map) if (a.g && Math.abs(a.g - g) < best) { best = Math.abs(a.g - g); center = k; }
  return best <= 2 ? center : null;
}

/** Variants appelés par JANUS, sans ceux que l'utilisateur a validés à l'œil. */
const calledVariants = () => state.merged.filter(m => !m.manual);

/**
 * Variants appelés (au plus 3, à moins de 20 nt) qui, ensemble, donnent exactement l'allèle du variant v ;
 * null sinon.
 */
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
  const near = calledVariants().filter(m => m.pos + m.del.length >= v.pos - 20 && m.pos <= v.pos + v.del.length + 20);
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
    s.found = calledVariants().find(m => m.key === v.key) || null;
    // Même allèle décrit autrement (ex. c.6405C>A + c.6407_6411del au lieu de c.6405_6409del) : trouvé.
    if (!s.found) {
      const group = equivalentCalls(v);
      if (group) { s.found = group.find(m => m.type !== 'snv') || group[0]; s.foundAs = group; }
    }
    // Indel de même bilan à quelques bases : probablement le même événement, nommé autrement.
    const net = x => x.ins.length - x.del.length;
    if (!s.found && v.type !== 'snv') s.near = calledVariants().find(m => m.type !== 'snv' && net(m) === net(v) && Math.abs(m.pos - v.pos) <= 10) || null;
    for (const r of state.results.filter(x => x.quality.verdict !== 'illisible')) {
      const called = s.found?.reads.some(x => x.result === r) ? 'direct' : s.found?.supportedBy.some(x => x.name === r.name) ? 'modèle' : null;
      s.reads.push({ result: r, strand: r.strand, evidence: readEvidence(r, v, state.ref.seq, called), center: centerFor(r, v.pos + 1) });
    }
    Object.assign(s, soughtOutcome(s));
    s.manual = state.merged.find(m => m.manual && m.key === v.key) || null; // déjà validé, puis recherché à nouveau
  }
  state.sought = s;
  renderSought();
  renderVariants();
}

/** Valide à l'œil le signal compatible d'une lecture, ou annule cette validation. */
function toggleManual(x) {
  const s = state.sought, v = s.variant;
  const validated = new Set(s.manual?.reads.map(y => y.result));
  if (!validated.delete(x.result)) validated.add(x.result);
  const before = s.manual, m = manualCall(v, s.reads, validated);
  if (m && before?.gnomad) m.gnomad = before.gnomad;
  state.merged = [...state.merged.filter(y => y !== before), ...(m ? [m] : [])].sort((a, b) => a.pos - b.pos);
  s.manual = m;
  if (!m) report.choices.delete(v.key);
  else if (!before) report.choices.set(v.key, { checked: true, classId: '', rejected: false });
  renderSought();
  renderVariants();
  renderReportTable();
  updateConclusion();
  renderReportPreview();
  if (view.result) showTrace(state.results.indexOf(view.result)); // repères du chromatogramme
  $('soughtStatus').querySelectorAll('.proof figure')[s.reads.indexOf(x)]?.querySelector('.validate')?.focus();
}

function renderSoughtError(message, span = null) {
  const box = $('soughtStatus');
  box.hidden = false;
  box.className = 'sought-box error';
  box.replaceChildren(el('b', {}, 'Variant recherché non valide : '), message);
  // Description incomplète (ex. « c.931_945delins ») : variants appelés sur cette zone, à reprendre d'un clic.
  if (!span || !state.results.length) return;
  const near = state.merged.filter(m => m.pos + Math.max(1, m.del.length) >= span.from - 2 && m.pos + 1 <= span.to + 2);
  box.append(el('p', {}, near.length ? 'Variant(s) appelé(s) sur cette zone :' : 'Aucun variant appelé sur cette zone.'));
  if (!near.length) return;
  box.append(el('ul', {}, near.map(m => {
    const name = m.names.c ? m.names.c.split(':')[1] : m.names.g.split(':')[1];
    const use = el('button', { type: 'button', class: 'ghost' }, 'Rechercher celui-ci');
    use.addEventListener('click', () => { $('sought').value = name.replace(/^c\./, ''); $('sought').dispatchEvent(new Event('change')); });
    return el('li', {}, el('span', { class: 'mono' }, name), ` (${m.status})`, use);
  })));
}

/** Verdict d'une lecture sur le variant recherché, selon readEvidence (sought.js). */
const READ_VERDICT = {
  direct: 'variant appelé',
  modèle: 'variant confirmé par modélisation (lecture débutant dans la zone décalée)',
  signal: 'signal compatible avec le variant, mais non appelé : à vérifier sur le chromatogramme',
  absent: 'pas de signal du variant à cette position',
  'non couverte': 'position non couverte',
  extrémité: 'non informative à cette position (trop près d’une extrémité)',
  'zone illisible': 'non informative à cette position (signal local illisible)',
};

const VALIDATED = 'signal compatible avec le variant, non appelé par JANUS, validé manuellement';

/** Même chose en deux ou trois mots, pour le bandeau. */
const READ_SHORT = {
  direct: 'présent', modèle: 'présent', signal: 'à vérifier', absent: 'absent',
  'non couverte': 'non lu', extrémité: 'non lisible', 'zone illisible': 'non lisible',
};
const isRead = x => ['direct', 'modèle', 'signal', 'absent'].includes(x.evidence);
const strandName = r => (r.strand === '+' ? 'Forward' : 'Reverse');

const ICONS = {
  found: ['M24 4a20 20 0 1 0 0 40a20 20 0 1 0 0-40', 'M15 25l6.5 6.5L34 18'],
  absent: ['M24 4a20 20 0 1 0 0 40a20 20 0 1 0 0-40', 'M15 24h18'],
  unsure: ['M24 5L45 42H3Z', 'M24 19v11M24 36v.1'],
};
function verdictIcon(kind) {
  const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
  svg.setAttribute('viewBox', '0 0 48 48');
  svg.setAttribute('aria-hidden', 'true');
  for (const d of ICONS[kind]) {
    const path = document.createElementNS(svg.namespaceURI, 'path');
    path.setAttribute('d', d);
    svg.append(path);
  }
  return svg;
}

/** Résultat du variant recherché : bandeau (verdict, une étiquette par lecture), puis la preuve (captures). */
function renderSought() {
  const s = state.sought, box = $('soughtStatus');
  box.hidden = false;
  const v = s.variant;
  const name = `${v.names.c}${v.protein?.short ? ` ${v.protein.short}` : ''}`;
  const notes = [];
  if (s.transcript && state.ref.transcript && s.transcript !== state.ref.transcript.id) {
    notes.push(`⚠ Saisi sur ${s.transcript}, interprété sur ${state.ref.transcript.id} : vérifier que la numérotation c. est la même.`);
  }
  const noteList = () => (notes.length ? el('ul', {}, notes.map(n => el('li', {}, n))) : '');
  if (!state.results.length) {
    box.className = 'sought-box';
    box.replaceChildren(
      el('h3', {}, 'Variant recherché : ', el('span', { class: 'mono' }, name), v.location ? el('span', { class: 'note' }, `(${v.location})`) : null, tag('sera recherché à l’analyse', 'warn')),
      noteList());
    return;
  }
  if (s.foundAs && (s.foundAs.length > 1 || s.foundAs[0].key !== v.key)) {
    notes.push(`Même allèle, décrit dans le tableau comme : ${s.foundAs.map(m => m.names.c || m.names.g).join(' + ')}`);
  }
  if (s.near) notes.push(`≈ Indel de même taille appelé à proximité : ${s.near.names.c || s.near.names.g} — vérifier s’il s’agit du même événement décrit autrement.`);

  if (s.manual) {
    if (s.manual.absentOn) notes.push(`⚠ Signal non retrouvé sur au moins une lecture ${s.manual.absentOn}.`);
    const same = calledVariants().filter(m => m.pos <= v.pos + v.del.length && m.pos + m.del.length >= v.pos);
    if (s.near && !same.includes(s.near)) same.push(s.near);
    if (same.length) notes.push(`⚠ JANUS appelle aussi au même endroit : ${same.map(m => m.names.c || m.names.g).join(', ')}. S’il s’agit du même événement, décochez-le dans le rapport.`);
  }

  const kind = s.found || s.manual ? 'found' : s.outcome === 'absent' ? 'absent' : 'unsure';
  const title = s.manual ? 'Variant validé manuellement' : { found: 'Variant trouvé', absent: 'Variant non trouvé', unsure: 'Non concluant' }[kind];
  const detail = s.found ? [s.found.genotype, s.found.status]
    : s.manual ? [`signal compatible, non appelé par JANUS, validé à l’œil sur ${s.manual.reads.length > 1 ? `${s.manual.reads.length} lectures` : 'une lecture'}`]
    : [s.outcome !== 'absent' ? s.reason : s.singleStrand ? 'position lue sur un seul brin, à vérifier' : 'position lue sur les deux brins, aucun signal du variant'];
  const isValidated = x => Boolean(s.manual?.reads.some(y => y.result === x.result));
  const chips = s.reads.map(x => {
    const fraction = s.found?.reads.find(y => y.result === x.result)?.alleleFraction;
    return el('span', {}, `${strandName(x.result)} : ${Number.isFinite(fraction) ? `${Math.round(100 * fraction)} %` : isValidated(x) ? 'validé' : READ_SHORT[x.evidence]}`);
  });
  const captures = s.found ? variantCaptures(s.found) : [];
  const proof = s.reads.map(x => {
    const go = el('button', { type: 'button', class: 'ghost' }, 'Voir');
    go.setAttribute('aria-label', `Voir ${x.result.name} sur le chromatogramme`);
    go.addEventListener('click', () => {
      state.strandPref = x.result.strand;
      focusOn(v.pos + 1, { r: x.result, center: x.center });
      $('step-trace').scrollIntoView({ behavior: 'smooth', block: 'start' });
    });
    // Signal compatible mais non appelé (tracé de mauvaise qualité…) : l'utilisateur peut le valider à l'œil.
    let validate = null;
    if (!s.found && x.evidence === 'signal' && x.center !== null) {
      validate = el('button', { type: 'button', class: `validate${isValidated(x) ? ' ghost' : ''}` }, isValidated(x) ? 'Annuler la validation' : 'Valider ce signal');
      validate.setAttribute('aria-label', `${validate.textContent} (${x.result.name})`);
      validate.title = isValidated(x) ? 'Revenir à « signal compatible, à vérifier »' : 'Confirmer ce variant après relecture du chromatogramme ; le rapport indiquera « validé manuellement »';
      validate.addEventListener('click', () => toggleManual(x));
    }
    const src = captures.find(c => c.result === x.result)?.src ?? (isRead(x) && x.center !== null ? soughtCapture(v, x) : null);
    return el('figure', {},
      el('figcaption', {}, el('span', {}, `${x.result.name} (${strandName(x.result)})`), el('b', {}, isValidated(x) ? VALIDATED : READ_VERDICT[x.evidence]), x.center !== null ? go : null, validate),
      src ? el('img', { src, alt: `Chromatogramme ${x.result.name} à la position ${v.names.c}` }) : el('div', { class: 'unread' }, 'Cette lecture ne permet pas de juger la position.'));
  });
  box.className = `sought-box verdict ${kind}`;
  box.replaceChildren(
    el('div', { class: 'banner' }, verdictIcon(kind),
      el('div', {}, el('h3', {}, title), el('div', { class: 'name mono' }, name),
        el('div', {}, [v.location, ...detail].filter(Boolean).join(' · '))),
      el('div', { class: 'chips' }, chips)),
    noteList(),
    el('div', { class: 'proof' }, s.reads.some(isRead) ? proof
      : el('div', { class: 'unread' }, `On ne peut pas conclure à l’absence du variant : ${s.reason}.`)));
}

$('sought').addEventListener('change', () => {
  // « c. » déjà affiché devant le champ : retiré s'il a été tapé ou collé.
  $('sought').value = $('sought').value.trim().replace(/^c\.\s*/i, '');
  evaluateSought();
  if (!state.results.length) return;
  // Le variant recherché, s'il est trouvé, est coché pour le rapport ; les autres choix sont conservés.
  const f = state.sought?.found;
  if (f && report.choices.has(f.key)) report.choices.get(f.key).checked = true;
  renderReportTable();
  updateConclusion();
  renderReportPreview();
});
$('sought').addEventListener('keydown', e => { if (e.key === 'Enter') $('sought').dispatchEvent(new Event('change')); });

/** Orientation devinée d'après le nom de fichier (lectures non localisées). */
function strandFromName(name) {
  if (/forward|fwd/i.test(name)) return '+';
  if (/reverse|rev/i.test(name)) return '-';
  const m = name.match(/(?<![A-Za-z])([FR])(?![A-Za-z])/i);
  return m ? (m[1].toUpperCase() === 'F' ? '+' : '-') : null;
}

/** Bilan des lectures : combien sont exploitables, par brin, et ce qui manque pour confirmer. */
function readSummary() {
  const usable = state.results.filter(r => r.quality.verdict !== 'illisible');
  const lines = [`${usable.length} lecture(s) exploitable(s) sur ${state.results.length + state.failed.length}, ${state.merged.length} variant(s).`];
  for (const [strand, label] of [['+', 'Forward'], ['-', 'Reverse']]) {
    const ok = usable.some(r => r.strand === strand);
    const bad = [...state.results.filter(r => r.strand === strand && r.quality.verdict === 'illisible').map(r => r.name),
      ...state.failed.filter(f => strandFromName(f.name) === strand).map(f => f.name)];
    if (!ok) lines.push(`⚠ Aucune lecture ${label} exploitable${bad.length ? ` (${bad.join(', ')} illisible)` : ''} : les variants ne pourront pas être confirmés sur les deux brins.`);
  }
  for (const f of state.failed) lines.push(`⚠ ${f.name} : illisible — ${f.reason}`);
  const changed = changedParams();
  if (changed.length) lines.push(`⚠ Paramètres modifiés : ${paramText(changed)}.${changed.filter(x => x.risky).map(x => ` Attention : ${x.why}.`).join('')}`);
  return lines.join('\n');
}

function regionLabel(r) {
  const m = state.ref.mapper;
  const g = `g.${r.refStart}_${r.refEnd}`;
  return m ? `${g} (c.${m.c(r.refStart)}_${m.c(r.refEnd)})` : g;
}

const QUALITY_TAG = { bonne: ['exploitable', 'ok'], médiocre: ['exploitable avec prudence', 'warn'], illisible: ['illisible', 'bad'] };

function renderReads() {
  const table = $('readTable'), body = table.querySelector('tbody');
  body.replaceChildren();
  table.hidden = !state.results.length && !state.failed.length;
  for (const r of state.results) {
    const tr = document.createElement('tr');
    cell(tr, r.name, 'mono read-name');
    cell(tr, r.strand === '+' ? 'Forward (+)' : 'Reverse (−)');
    const [label, kind] = QUALITY_TAG[r.quality.verdict];
    const q = cell(tr, tag(label, kind));
    const details = [...r.quality.reasons, `signal/bruit ${r.quality.snr.toFixed(0)}`, r.quality.meanQ !== null ? `Q moyen ${Math.round(r.quality.meanQ)}` : null].filter(Boolean);
    const note = document.createElement('div');
    note.className = 'note';
    note.textContent = details.join(' · ');
    q.append(note);
    const ck = checkSummary(r);
    const cc = cell(tr, ck ? tag(ck.ok ? 'concordant' : 'à vérifier', ck.ok ? 'ok' : 'warn') : '—');
    if (ck) cc.append(el('div', { class: 'note' }, ck.lines.join(' · ')));
    cell(tr, regionLabel(r), 'mono read-region');
    cell(tr, `${r.alignedBases} / ${r.usableBases}`);
    cell(tr, `${Math.round(100 * r.mixedFraction)} %`);
    const shift = r.partial ? Math.abs(r.partial.ins.length - r.partial.del.length) : 0;
    cell(tr, r.quality.verdict === 'illisible' ? 'ignorée' : String(r.variants.length) + (shift ? ` · décalage d’environ ${shift} nt dès le début de la lecture (taille exacte donnée par l’autre lecture)` : ''));
    body.append(tr);
  }
  for (const f of state.failed) {
    const tr = document.createElement('tr');
    cell(tr, f.name, 'mono read-name');
    const strand = strandFromName(f.name);
    cell(tr, strand ? `${strand === '+' ? 'Forward' : 'Reverse'} ? (d’après le nom)` : '—');
    const q = cell(tr, tag('illisible', 'bad'));
    const note = document.createElement('div');
    note.className = 'note';
    note.textContent = f.reason;
    q.append(note);
    cell(tr, '—'); cell(tr, '—'); cell(tr, '—'); cell(tr, '—'); cell(tr, 'ignorée');
    body.append(tr);
  }
}

function statusTag(v) {
  if (v.manual) return tag(v.status, 'warn');
  if (v.status === 'confirmé F/R') return tag('confirmé F/R', 'ok');
  if (v.status === 'une seule lecture') return tag('une seule lecture', 'warn');
  return tag('non retrouvé sur l’autre lecture', 'bad');
}

// Tri du tableau des variants : clic sur un en-tête (une seconde fois pour inverser l'ordre).
const sort = { key: 'position', dir: 1 };
const STATUS_ORDER = { 'confirmé F/R': 0, 'une seule lecture': 1, 'non retrouvé sur l’autre lecture': 2 };
const meanFraction = v => {
  const f = v.reads.map(x => x.alleleFraction).filter(Number.isFinite);
  return f.length ? f.reduce((a, b) => a + b, 0) / f.length : null;
};
// Valeur de tri ; null = inconnue, toujours rangée en fin de tableau.
const SORT_VALUE = {
  position: v => v.pos,
  protein: v => { const m = v.protein?.short?.match(/(\d+)/); return m ? Number(m[1]) : null; },
  type: v => TYPE_LABEL[v.type] || v.type,
  genotype: v => v.genotype,
  fraction: meanFraction,
  status: v => v.manual ? 1 : STATUS_ORDER[v.status] ?? 3,
  gnomad: v => (v.gnomad?.freq ? v.gnomad.freq.af : v.gnomad?.freq === null ? 0 : null),
  reads: v => v.reads.length + v.supportedBy.length,
};

function sortedVariants() {
  const value = SORT_VALUE[sort.key];
  return state.merged.slice().sort((a, b) => {
    const x = value(a), y = value(b);
    if (x === null || y === null) return x === y ? a.pos - b.pos : x === null ? 1 : -1;
    const d = typeof x === 'string' ? x.localeCompare(y, 'fr') : x - y;
    return d ? sort.dir * d : a.pos - b.pos;
  });
}

$('variantTable').querySelectorAll('th[data-sort]').forEach(th => th.querySelector('button').addEventListener('click', () => {
  const key = th.dataset.sort;
  sort.dir = sort.key === key ? -sort.dir : 1;
  sort.key = key;
  $('variantTable').querySelectorAll('th[data-sort]').forEach(h => h.removeAttribute('aria-sort'));
  th.setAttribute('aria-sort', sort.dir === 1 ? 'ascending' : 'descending');
  renderVariants();
}));

function renderVariants() {
  const body = $('variantTable').querySelector('tbody');
  body.replaceChildren();
  $('exportCsv').disabled = !state.merged.length;
  $('gnomadButton').disabled = !state.merged.length;
  $('variantDetail').hidden = true;
  if (!state.merged.length) {
    const tr = document.createElement('tr');
    cell(tr, state.results.length ? 'Aucun variant détecté. Un résultat vide n’exclut pas un variant.' : 'Aucune analyse.', 'empty').colSpan = 10;
    body.append(tr);
    return;
  }
  for (const v of sortedVariants()) {
    const tr = document.createElement('tr');
    tr.className = 'clickable' + (state.sought && state.sought.variant.key === v.key ? ' sought' : '');
    cell(tr, v.names.g.split(':')[1], 'mono');
    cell(tr, v.names.c ? v.names.c.split(':')[1] : '—', 'mono');
    const p = cell(tr, v.protein?.short || '—', 'mono');
    p.title = v.protein?.effect || '';
    cell(tr, v.location || '—');
    cell(tr, TYPE_LABEL[v.type] || v.type);
    cell(tr, v.genotype);
    const fractions = v.reads.map(x => x.alleleFraction).filter(Number.isFinite);
    cell(tr, fractions.length ? fractions.map(f => `${Math.round(100 * f)} %`).join(' / ') : '—');
    cell(tr, statusTag(v));
    cell(tr, gnomadCell(v));
    cell(tr, [...v.reads.map(x => `${x.name} (${x.strand})`), ...v.supportedBy.map(x => `${x.name} (${x.strand}, par modélisation)`)].join(', '), 'mono');
    tr.addEventListener('click', () => {
      body.querySelectorAll('tr').forEach(x => x.classList.remove('selected'));
      tr.classList.add('selected');
      showVariant(v);
    });
    body.append(tr);
  }
}

function showVariant(v) {
  const seq = state.ref.seq, flank = 25;
  const left = seq.slice(Math.max(0, v.pos - flank), v.pos);
  const right = seq.slice(v.pos + v.del.length, v.pos + v.del.length + flank);
  const width = Math.max(v.del.length, v.ins.length);
  const pad = s => s + '-'.repeat(width - s.length);
  const lines = [
    v.names.c || v.names.g,
    v.protein?.name ? `${v.protein.name} · ${v.protein.effect}` : v.protein?.effect ? `Conséquence : ${v.protein.effect}` : '',
    v.location ? `Localisation : ${v.location}` : '',
    v.names.c ? v.names.g : '',
    v.gnomad?.id ? `GRCh38 ${v.gnomad.id} · gnomAD v4 : ${formatFrequency(v.gnomad)}` : '',
    `${TYPE_LABEL[v.type] || v.type} · ${v.genotype} · ${v.status}`,
    '',
    `Référence  ${left.toLowerCase()}${pad(v.del)}${right.toLowerCase()}`,
    `Variant    ${left.toLowerCase()}${pad(v.ins)}${right.toLowerCase()}`,
    '',
    ...v.reads.map(x => `${x.name} (${x.strand}) : base ${x.readBase} · ${x.evidence}${Number.isFinite(x.alleleFraction) ? ` · fraction ${Math.round(100 * x.alleleFraction)} %` : ''}${x.flags.length ? ' · ' + x.flags.join(', ') : ''}`),
    ...v.supportedBy.map(x => `${x.name} (${x.strand}) : non appelé directement, mais signal nettement mieux expliqué avec ce variant (gain d’ajustement ${Math.round(x.gain)})`),
    ...(v.missing.length ? [`Non retrouvé sur : ${v.missing.join(', ')} (lecture informative à cette position)`] : []),
  ].filter((l, i) => l !== '' || i > 5);
  const detail = $('variantDetail');
  detail.textContent = lines.join('\n');
  detail.hidden = false;

  focusOn(v.pos + 1, pickRead(v));
  $('step-trace').scrollIntoView({ behavior: 'smooth', block: 'start' });
}

/**
 * Lecture sur laquelle montrer un variant : celle du brin choisi en dernier (Forward par défaut), de
 * préférence une lecture qui l'a appelé, sinon une lecture qui couvre sa position.
 */
function pickRead(v) {
  const g = v.pos + 1;
  const cands = state.results.map(r => {
    const called = v.reads.find(x => x.result === r);
    // Même position génomique sur les deux brins (le changement de lecture reste ainsi sur le variant).
    const center = variantCenter(r, v, called ? called.readBase - 1 : null);
    return center === null ? null : { r, center, rank: (r.strand === state.strandPref ? 0 : 2) + (called ? 0 : 1) };
  }).filter(Boolean).sort((a, b) => a.rank - b.rank);
  return cands[0] || null;
}

/** Centre le chromatogramme sur la position génomique g (1-based), sur la lecture choisie. */
function focusOn(g, pick) {
  state.focus = { g };
  if (!pick) return;
  const i = state.results.indexOf(pick.r);
  $('traceRead').value = String(i);
  showTrace(i, pick.center);
}

$('exportCsv').addEventListener('click', () => {
  const header = ['HGVS_c', 'localisation', 'HGVS_p', 'consequence', 'HGVS_g', 'GRCh38', 'gnomAD_AF', 'gnomAD_AC_AN', 'type', 'genotype', 'statut', 'lectures', 'fractions', 'arguments'];
  const rows = sortedVariants().map(v => [ // dans l’ordre affiché
    v.names.c || '', v.location || '', v.protein?.name || '', v.protein?.effect || '', v.names.g, v.gnomad?.id || '',
    v.gnomad?.freq ? v.gnomad.freq.af : v.gnomad?.freq === null ? 0 : '',
    v.gnomad?.freq ? `${v.gnomad.freq.ac}/${v.gnomad.freq.an}` : '',
    v.type, v.genotype, v.status,
    v.reads.map(x => `${x.name} (${x.strand})`).join('; '),
    v.reads.map(x => Number.isFinite(x.alleleFraction) ? x.alleleFraction.toFixed(2) : '').join('; '),
    v.reads.map(x => x.evidence).join('; '),
  ]);
  const csv = [header, ...rows].map(r => r.map(x => `"${String(x).replace(/"/g, '""')}"`).join(',')).join('\r\n');
  const url = URL.createObjectURL(new Blob(['﻿' + csv], { type: 'text/csv;charset=utf-8' }));
  const a = document.createElement('a');
  a.href = url;
  a.download = 'janus_variants.csv';
  a.click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});

// ---------------------------------------------------------------------------
// 4. Chromatogramme

const view = new TraceView($('trace'), { onSelect: k => describeBase(k), label: col => hoverLabel(col) });

/** Étiquette de survol : position c. (sinon g.) en titre, puis g., base de la lecture, génome et allèles. */
function hoverLabel(col) {
  const r = view.result;
  const cOf = g => (state.ref.mapper ? `c.${state.ref.mapper.c(g)}` : null);
  if (col.k === null) {
    const { g, genome } = col.gap;
    return [cOf(g) || `g.${g}`, [cOf(g) ? `g.${g}` : null, `génome ${genome}`, 'aucun pic en face (base absente de la lecture)'].filter(Boolean).join(' · ')];
  }
  const k = col.k, a = view.annotationMap?.get(k), o = r ? toOrig(r, k) : k;
  if (!r || !a?.g) return [`base ${o + 1}`, o < r?.trim[0] || o >= r?.trim[1] ? 'hors de la zone analysée' : a?.genome === '-' ? 'base lue absente du génome (insertion)' : 'non alignée sur la référence'];
  const alleles = a.a1 === a.a2 ? `${a.a1}` : `${a.a1}/${a.a2}`;
  // Bases dans le sens de la lecture, comme sous les pics : complémentaires du transcrit sur une Reverse.
  const strand = view.disp?.flipped ? ' (sens du gène)' : r.strand === '-' ? ' (brin −)' : '';
  const cd = view.context?.(a.g)?.codon;
  const codon = cd ? `codon ${cd.n} (${cd.aa3}, base ${cd.phase + 1}/3)` : null;
  return [cOf(a.g) || `g.${a.g}`, [cOf(a.g) ? `g.${a.g}` : null, `base ${o + 1}`, `génome ${a.genome}`, `allèles ${alleles}${strand}`, codon].filter(Boolean).join(' · ')];
}

/**
 * Contexte d'une position génomique pour le bandeau du chromatogramme : exon / intron (et, dans un
 * intron, l'exon le plus proche et son côté à l'écran), codon et acide aminé de référence.
 */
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

/**
 * Annotations d'une lecture, dans le sens de la lecture, à partir de l'alignement de JANUS sur
 * l'allèle de référence :
 *  - map : base lue → { genome, a1, a2, g } (génome « - » pour une base lue absente du génome) ;
 *  - gaps : base lue → bases du génome sans pic, à afficher juste après elle (ligne Génome continue).
 */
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

/** Bilan du contrôle direct d'une lecture : discordances et alertes non expliquées par les variants retenus. */
function checkSummary(r) {
  const ck = r.check;
  if (!ck) return null;
  const pos = g => (state.ref.mapper ? `c.${state.ref.mapper.c(g)}` : `g.${g}`);
  const unexplained = ck.discrepancies.filter(d => !explainDiscrepancy(d, r, state.merged));
  const shifts = ck.mapping.ranges.filter(x => !explainShift(x, r, state.merged));
  const lines = [`identité ${(100 * ck.identity).toLocaleString('fr-FR', { maximumFractionDigits: 1 })} % sur ${ck.compared} bases`];
  const alerts = [];
  if (!ck.strandAgrees) alerts.push('orientation différente de celle retenue par JANUS');
  for (const s of ck.skippedInMixed) alerts.push(`JANUS a sauté ${s.bases} base(s) du génome en ${pos(s.gStart)} juste avant une zone de doubles pics : vérifier que l’indel n’est pas nommé à l’envers`);
  for (const s of shifts) alerts.push(`positionnement différent de JANUS sur ${s.n} bases autour de ${pos(s.gStart)} (zone propre)`);
  if (unexplained.length) {
    const list = unexplained.slice(0, 5).map(d => `${pos(d.g)} ${d.type === 'délétion' ? `${d.ref} absent` : d.type === 'insertion' ? `+${d.read}` : `${d.ref}>${d.read}`}`);
    alerts.push(`${unexplained.length} discordance(s) lecture / génome non expliquée(s) par les variants retenus : ${list.join(', ')}${unexplained.length > 5 ? '…' : ''}`);
  }
  if (!alerts.length) lines.push(ck.discrepancies.length ? `${ck.discrepancies.length} discordance(s), toutes expliquées par les variants retenus` : 'aucune discordance');
  return { ok: !alerts.length, lines: [...lines, ...alerts] };
}

function renderTraceSelect() {
  const select = $('traceRead');
  select.replaceChildren();
  state.results.forEach((r, i) => select.append(option(String(i), `${r.name} (${r.strand === '+' ? 'Forward' : 'Reverse'})`)));
  if (state.results.length) showTrace(0);
}

/**
 * Données affichées pour une lecture : telles quelles, ou, pour une Reverse affichée dans le sens du
 * gène, retournées (de droite à gauche) et complémentées, courbes A↔T et C↔G échangées. Les indices de
 * base affichés sont alors n − 1 − k ; toOrig / toDisp convertissent.
 */
function displayOf(r) {
  const flipped = r.strand === '-' && state.flipReverse;
  r._disp ??= {};
  if (r._disp[flipped]) return r._disp[flipped];
  const ann = annotationsOf(r), n = r.read.bases.length;
  let d;
  if (!flipped) d = { read: r.read, map: ann.map, gaps: ann.gaps, flipped, n };
  else {
    const src = r.read, L = src.traces.A.length, rev = a => Array.from(a).reverse();
    const read = {
      ...src,
      bases: Array.from({ length: n }, (_, i) => complement(src.bases[n - 1 - i])).join(''),
      positions: Array.from({ length: n }, (_, i) => L - 1 - src.positions[n - 1 - i]),
      traces: { A: rev(src.traces.T), C: rev(src.traces.G), G: rev(src.traces.C), T: rev(src.traces.A) },
    };
    const c = b => (b && b !== '-' ? complement(b) : b);
    const map = new Map(), gaps = new Map();
    for (const [k, a] of ann.map) map.set(n - 1 - k, { ...a, genome: c(a.genome), a1: c(a.a1), a2: c(a.a2) });
    // Bases du génome placées après la base k (sens de la lecture) : à l'écran, juste avant n − 1 − k.
    for (const [k, list] of ann.gaps) if (n - 2 - k >= 0) gaps.set(n - 2 - k, list.slice().reverse().map(x => ({ ...x, genome: c(x.genome) })));
    d = { read, map, gaps, flipped, n };
  }
  r._disp[flipped] = d;
  return d;
}
const toDisp = (r, k) => (k === null || k === undefined ? k : displayOf(r).flipped ? displayOf(r).n - 1 - k : k);
const toOrig = toDisp; // la conversion est sa propre inverse

function showTrace(i, center = null) {
  const r = state.results[i];
  if (!r) return;
  const d = displayOf(r);
  // Repères : variants appelés sur cette lecture et position du variant recherché.
  const markers = state.merged.filter(v => v.reads.some(x => x.result === r) || v.supportedBy.some(x => x.name === r.name))
    .map(v => variantCenter(r, v, v.reads.find(x => x.result === r)?.readBase - 1)).filter(k => Number.isInteger(k));
  const soughtAt = state.sought?.reads.find(x => x.result === r)?.center;
  if (soughtAt !== undefined && soughtAt !== null) markers.push(soughtAt);
  const shown = markers.map(k => toDisp(r, k));
  if (view.result !== r || view.disp !== d) {
    view.result = r;
    view.disp = d;
    view.annotationMap = d.map;
    view.context = contextFor(r, d.flipped);
    view.numberOf = k => toOrig(r, k) + 1; // numéros de base du fichier, même retourné
    view.setRead(d.read, d.map, shown, d.gaps);
  } else {
    view.markers = shown;
    view.draw();
  }
  renderStrandNote(r, d);
  if (center !== null) {
    view.centerOn(toDisp(r, center));
    describeBase(toDisp(r, center));
  }
}

/** Mention discrète du sens d'affichage, et case pour retourner une lecture Reverse. */
function renderStrandNote(r, d) {
  const reverse = r.strand === '-';
  $('flipBox').hidden = !reverse;
  $('flipReverse').checked = state.flipReverse;
  const note = $('strandNote');
  note.hidden = !reverse;
  note.textContent = !reverse ? '' : d.flipped
    ? '⇄ Lecture Reverse retournée : bases complémentées, gène de gauche à droite (5′→3′), comme sur une Forward.'
    : '⇄ Lecture Reverse affichée dans son sens de lecture : brin complémentaire, le gène va de droite à gauche.';
}

/** Base sélectionnée (clic sur un pic ou variant) : devient la position suivie. */
function describeBase(k) {
  const a = view.result && view.annotationMap.get(k);
  if (a?.g) state.focus = { g: a.g };
}

// Changement de lecture : on garde la position suivie (variant cliqué ou base sélectionnée) et l'on
// retient le brin choisi pour les prochains clics sur un variant.
$('traceRead').addEventListener('change', e => {
  const i = Number(e.target.value), r = state.results[i];
  if (!r) return;
  state.strandPref = r.strand;
  const center = state.focus ? centerFor(r, state.focus.g) : null;
  showTrace(i, center);
});
$('flipReverse').addEventListener('change', e => {
  state.flipReverse = e.target.checked;
  try { localStorage.setItem('janus.flip', state.flipReverse ? '1' : '0'); } catch { /* facultatif */ }
  const r = view.result;
  if (!r) return;
  const center = state.focus ? centerFor(r, state.focus.g) : toOrig(r, Math.round(view.start + view.count / 2));
  showTrace(state.results.indexOf(r), center);
});
// ---------------------------------------------------------------------------
// Déconvolution : allèle 1, référence et allèle 2 alignés base par base (sens du gène), avec une barre
// pointillée entre les bases identiques. Les allèles sont ceux que JANUS a séparés sur la lecture affichée.

/** Alignement d'un allèle sur la référence : base en face de chaque position, bases insérées avant elle. */
function alleleOnRef(allele, refSeg) {
  const at = new Array(refSeg.length).fill(null), ins = new Map();
  if (!allele.length) return { at, ins };
  for (const o of alignStrings(allele, refSeg).ops) {
    if (o.op === 'M') at[o.t] = allele[o.q];
    else if (o.op === 'D') at[o.t] = '-';
    else if (o.t > 0 && o.t < refSeg.length) { if (!ins.has(o.t)) ins.set(o.t, []); ins.get(o.t).push(allele[o.q]); }
  }
  // Trous décalés au plus 3′ dans les répétitions, comme la nomenclature HGVS (c.752dup : le G ajouté
  // s'affiche au bout de la série de G, pas au début).
  for (let a = 0; a < at.length; a++) {
    if (at[a] !== '-') continue;
    let b = a; while (b < at.length && at[b] === '-') b++;
    while (b < at.length && at[b] === refSeg[b] && refSeg[a] === refSeg[b]) { at[a] = refSeg[a]; at[b] = '-'; a++; b++; }
    a = b;
  }
  for (const t of [...ins.keys()].sort((x, y) => y - x)) {
    let u = t, chars = ins.get(t);
    ins.delete(t);
    while (u < refSeg.length - 1 && at[u] === refSeg[u] && chars[0] === refSeg[u] && !ins.has(u + 1)) { chars = [...chars.slice(1), refSeg[u]]; u++; }
    ins.set(u, chars);
  }
  return { at, ins };
}

function deconvolutionColumns(r) {
  const cs = r.cols.filter(c => c.q !== null);
  const ts = cs.filter(c => c.t !== null).map(c => c.t);
  if (!ts.length) return null;
  const t0 = Math.min(...ts), t1 = Math.max(...ts);
  const g0 = r.winStart + t0 + 1, refSeg = state.ref.seq.slice(g0 - 1, r.winStart + t1 + 1);
  const a1 = alleleOnRef(cs.map(c => c.a1).join(''), refSeg), a2 = alleleOnRef(cs.map(c => c.a2).join(''), refSeg);
  const cols = [];
  for (let j = 0; j < refSeg.length; j++) {
    const i1 = a1.ins.get(j) || [], i2 = a2.ins.get(j) || [];
    for (let k = 0; k < Math.max(i1.length, i2.length); k++) cols.push({ ref: '-', a1: i1[k] ?? '-', a2: i2[k] ?? '-', g: null });
    cols.push({ ref: refSeg[j], a1: a1.at[j] ?? ' ', a2: a2.at[j] ?? ' ', g: g0 + j });
  }
  return cols;
}

function openDeconvolution() {
  const r = view.result;
  if (!r) return;
  const center = state.focus?.g ?? view.annotationMap.get(Math.round(view.start + view.count / 2))?.g;
  renderDeconvolution(state.results.indexOf(r), center);
  const dlg = $('deconvDialog');
  if (!dlg.open) dlg.showModal();
}

/** Position génomique au centre de la fenêtre de déconvolution (colonne encadrée, sinon milieu visible). */
function deconvCenterG() {
  const row = $('deconvBody').querySelector('.deconv-row');
  if (!row) return null;
  const f = row.querySelector('.dc.focus');
  if (f?.dataset.g) return Number(f.dataset.g);
  const sc = row.parentElement, mid = sc.scrollLeft + sc.clientWidth / 2;
  const c = [...row.querySelectorAll('.dc[data-g]')].find(x => x.dataset.g && x.offsetLeft >= mid);
  return c ? Number(c.dataset.g) : null;
}

/**
 * Fenêtre de déconvolution pour la lecture i, centrée sur la position génomique centerG. Une lecture
 * Reverse s'affiche dans le sens du gène (5′→3′) ou, au choix, dans son sens de lecture (bases
 * complémentées, gène de droite à gauche), comme sous son chromatogramme.
 */
function renderDeconvolution(i, centerG) {
  const r = state.results[i];
  if (!r) return;
  const geneCols = deconvolutionColumns(r);
  if (!geneCols) return;
  state.deconvRead = i;
  // Reverse : affichée comme son chromatogramme (retournée, bases complémentaires), sauf si l'option
  // « sens du gène » est cochée — la même que sous le chromatogramme.
  const readSense = r.strand === '-' && !state.flipReverse;
  const m = state.ref.mapper, pos = g => (m ? `c.${m.c(g)}` : `g.${g}`);
  const body = $('deconvBody');
  const row = document.createElement('div');
  row.className = 'deconv-row';
  const letter = (b, cls) => el('span', { class: `dl ${cls}${'ACGT'.includes(b) ? ' b-' + b : ''}` }, b === ' ' ? '\u00a0' : b === '-' ? '–' : b);
  const link = (a, b) => el('span', { class: 'dk' }, a !== ' ' && a === b && a !== '-' ? '┆' : '\u00a0');
  // Étendue de chaque variant retenu sur la référence (bases supprimées ou remplacées, bases dupliquées,
  // ou les deux bases qui encadrent une insertion), avec son nom au début (à gauche à l'écran).
  const inRange = state.merged.filter(v => v.reads.some(x => x.result === r) || v.supportedBy.some(x => x.name === r.name));
  const spanOf = new Map();
  for (const v of inRange) { const { from, to } = alteredSpan(v); for (let g = from; g <= to; g++) if (!spanOf.has(g)) spanOf.set(g, v); }
  let prev = null;
  for (const c of geneCols) {
    // Colonne d'insertion (sans position) entre deux bases d'un même variant : dans son étendue aussi.
    c.sp = c.g !== null ? spanOf.get(c.g) ?? null : prev;
    if (c.g !== null) prev = c.sp && spanOf.get(c.g + 1) === c.sp ? c.sp : null;
  }
  const comp = b => (b === ' ' || b === '-' ? b : complement(b));
  const cols = readSense ? geneCols.slice().reverse().map(c => ({ ...c, ref: comp(c.ref), a1: comp(c.a1), a2: comp(c.a2) })) : geneCols;
  const labelled = new Set();
  for (const c of cols) {
    const diff = (c.a1 !== c.ref && c.a1 !== ' ') || (c.a2 !== c.ref && c.a2 !== ' ');
    const tick = c.g !== null && c.g % 10 === 0 ? pos(c.g) : '';
    const name = c.sp && !labelled.has(c.sp) ? (labelled.add(c.sp), c.sp.names.c ? c.sp.names.c.split(':')[1] : c.sp.names.g.split(':')[1]) : '';
    const col = el('div', { class: 'dc' + (diff ? ' diff' : '') + (c.sp ? ' invar' : ''), 'data-g': c.g ?? '' },
      el('span', { class: 'dv' }, name || '\u00a0'),
      el('span', { class: 'dt' }, tick || '\u00a0'),
      letter(c.a1, c.a1 !== c.ref && c.a1 !== ' ' ? 'alt' : ''),
      link(c.a1, c.ref),
      letter(c.ref, 'ref'),
      link(c.a2, c.ref),
      letter(c.a2, c.a2 !== c.ref && c.a2 !== ' ' ? 'alt' : ''));
    col.title = c.g !== null ? `${pos(c.g)} · allèle 1 ${c.a1} · référence ${c.ref} · allèle 2 ${c.a2}` : `base insérée · allèle 1 ${c.a1} · allèle 2 ${c.a2}`;
    row.append(col);
  }
  const labels = el('div', { class: 'deconv-labels' }, el('span', {}, 'Variant'), el('span', {}, '\u00a0'), el('span', {}, 'Allèle 1'), el('span', {}, '\u00a0'), el('span', {}, 'Référence'), el('span', {}, '\u00a0'), el('span', {}, 'Allèle 2'));
  body.replaceChildren(labels, el('div', { class: 'deconv-scroll' }, row));
  const ends = [geneCols.find(c => c.g)?.g, [...geneCols].reverse().find(c => c.g)?.g];
  $('deconvInfo').textContent = `${r.name} · ${pos(ends[0])} → ${pos(ends[1])} · allèles séparés par JANUS sur cette lecture.`;
  $('deconvSenseNote').textContent = readSense
    ? 'sens de la lecture Reverse : bases complémentaires, gène de droite à gauche (comme sous son chromatogramme)'
    : 'sens du gène (5′→3′)';
  // Choix de la lecture (Forward / Reverse), en restant sur la même position.
  $('deconvReads').replaceChildren(...state.results.map((x, j) => {
    if (x.quality?.verdict === 'illisible') return null;
    const b = el('button', { type: 'button', class: 'ghost', 'aria-pressed': String(j === i), title: x.name }, x.strand === '+' ? 'Forward' : 'Reverse');
    b.addEventListener('click', () => renderDeconvolution(j, deconvCenterG()));
    return b;
  }).filter(Boolean));
  $('deconvSenseBox').hidden = r.strand !== '-';
  $('deconvSense').checked = state.flipReverse;
  const scrollTo = g => {
    const target = row.querySelector(`.dc[data-g="${g}"]`);
    if (!target) return;
    row.querySelectorAll('.dc.focus').forEach(x => x.classList.remove('focus'));
    target.classList.add('focus');
    const sc = row.parentElement;
    sc.style.scrollBehavior = 'auto';
    sc.scrollLeft = target.offsetLeft - sc.clientWidth / 2;
    sc.style.scrollBehavior = '';
  };
  $('deconvVariants').replaceChildren(...(inRange.length ? [el('span', { class: 'note' }, 'Variants retenus : ')] : []),
    ...inRange.map(v => { const b = el('button', { type: 'button', class: 'ghost' }, v.names.c ? v.names.c.split(':')[1] : v.names.g.split(':')[1]); b.addEventListener('click', () => scrollTo(alteredSpan(v).from)); return b; }));
  requestAnimationFrame(() => scrollTo(centerG ?? (inRange[0] ? alteredSpan(inRange[0]).from : null)));
}
$('deconvSense').addEventListener('change', e => {
  state.flipReverse = e.target.checked;
  try { localStorage.setItem('janus.flip', state.flipReverse ? '1' : '0'); } catch { /* facultatif */ }
  // Le chromatogramme suit le même choix.
  if (view.result) showTrace(state.results.indexOf(view.result), state.focus ? centerFor(view.result, state.focus.g) : null);
  renderDeconvolution(state.deconvRead, deconvCenterG());
});
$('deconvOpen').addEventListener('click', openDeconvolution);
$('deconvClose').addEventListener('click', () => $('deconvDialog').close());


// ---------------------------------------------------------------------------
// Fréquences gnomAD (à la demande : envoie les positions des variants à Ensembl et gnomAD)

function formatFrequency(g) {
  if (g.error) return `indisponible (${g.error})`;
  if (g.freq === undefined) return 'non interrogé';
  if (g.freq === null) return 'absent';
  const { af, ac, an } = g.freq;
  const pct = af === 0 ? '0' : 100 * af >= 1e-4 ? (100 * af).toLocaleString('fr-FR', { maximumSignificantDigits: 2 }) : (100 * af).toExponential(1).replace('.', ',');
  return `${pct} % (${ac.toLocaleString('fr-FR')} / ${an.toLocaleString('fr-FR')})`;
}

function gnomadCell(v) {
  if (!v.gnomad) return '—';
  if (!v.gnomad.id) return v.gnomad.error ? `indisponible` : '—';
  const a = document.createElement('a');
  a.href = gnomadUrl(v.gnomad.id);
  a.target = '_blank';
  a.rel = 'noopener noreferrer';
  a.textContent = formatFrequency(v.gnomad);
  a.title = `${v.gnomad.id} — ouvrir dans gnomAD`;
  a.addEventListener('click', e => e.stopPropagation());
  return a;
}

$('gnomadButton').addEventListener('click', async () => {
  if (!state.merged.length) return;
  const button = $('gnomadButton');
  button.disabled = true;
  setStatus('gnomadStatus', 'Correspondance avec le génome de référence GRCh38 (Ensembl)…');
  try {
    const map = await genomicMapping(state.ref);
    for (const v of state.merged) v.gnomad = { id: gnomadId(v, map) };
    const ids = state.merged.map(v => v.gnomad.id).filter(Boolean);
    setStatus('gnomadStatus', `Interrogation de gnomAD v4 pour ${ids.length} variant(s)…`);
    try {
      const freqs = await gnomadFrequencies(ids);
      for (const v of state.merged) if (v.gnomad.id) v.gnomad.freq = freqs.get(v.gnomad.id);
      setStatus('gnomadStatus', `gnomAD v4 (exomes + génomes), chromosome ${map.chrom} (GRCh38), référence sur le brin ${map.strand === "+" ? "+" : "−"}. « absent » = variant non observé dans gnomAD. Cliquer sur une fréquence ouvre la page gnomAD.`);
    } catch (e) {
      // API gnomAD inaccessible : on garde les liens vers le site, qui reste consultable.
      for (const v of state.merged) if (v.gnomad.id) v.gnomad.error = 'API gnomAD inaccessible';
      setStatus('gnomadStatus', `L’API gnomAD n’a pas répondu (${e.message}). Les liens de la colonne gnomAD ouvrent quand même chaque variant sur le site.`, true);
    }
  } catch (e) {
    for (const v of state.merged) v.gnomad = { id: null, error: e.message };
    setStatus('gnomadStatus', `Correspondance GRCh38 impossible : ${e.message}`, true);
  }
  renderVariants();
  renderReportPreview();
  button.disabled = false;
});

// ---------------------------------------------------------------------------
// 5. Rapport

const report = { choices: new Map(), edited: false, images: new Map() };

function el(tag, props = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) {
    if (k === 'class') node.className = v; else if (k in node) node[k] = v; else node.setAttribute(k, v);
  }
  for (const c of children.flat()) if (c !== null && c !== undefined && c !== '') node.append(c instanceof Node ? c : String(c));
  return node;
}

/** Nouvelle analyse : variants confirmés F/R cochés par défaut, à classer. */
function resetReport() {
  report.choices = new Map(state.merged.map(v => [v.key, { checked: v.status === 'confirmé F/R' || (state.sought?.foundAs ?? [state.sought?.found]).includes(v), classId: '', rejected: false }]));
  report.edited = false;
  renderReportTable();
  updateConclusion();
  renderReportPreview();
}

const selectedForReport = () => state.merged
  .filter(v => report.choices.get(v.key)?.checked)
  .map(v => ({ variant: v, classId: report.choices.get(v.key).classId }));

/** Variants non confirmés sur les deux brins, ni retenus ni écartés : ils empêchent de conclure à l'absence. */
const isPending = v => !v.manual && v.status !== 'confirmé F/R' && !report.choices.get(v.key)?.checked && !report.choices.get(v.key)?.rejected;

function renderReportTable() {
  const body = $('reportTable').querySelector('tbody');
  body.replaceChildren();
  if (!state.merged.length) {
    body.append(el('tr', {}, el('td', { colSpan: 4, class: 'empty' }, state.results.length ? 'Aucun variant détecté.' : 'Lancez d’abord une analyse.')));
    return;
  }
  for (const v of state.merged) {
    const choice = report.choices.get(v.key);
    const box = el('input', { type: 'checkbox', checked: choice.checked });
    box.setAttribute('aria-label', `Inclure ${v.names.c || v.names.g} dans le rapport`);
    const select = el('select', {}, el('option', { value: '' }, '— à classer —'), CLASSES.map(c => el('option', { value: c.id }, c.long)));
    select.value = choice.classId;
    // Variant non confirmé : l'écarter après relecture (artefact) permet de conclure à l'absence.
    const reject = v.manual || v.status === 'confirmé F/R' ? null : el('button', { type: 'button', class: 'ghost reject' });
    const showReject = () => {
      if (!reject) return;
      reject.hidden = choice.checked;
      reject.textContent = choice.rejected ? 'Écarté · annuler' : 'Écarter';
      reject.title = choice.rejected ? 'Remettre ce variant à confirmer' : 'Écarter ce variant après relecture du chromatogramme';
    };
    showReject();
    reject?.addEventListener('click', () => { choice.rejected = !choice.rejected; refresh(); });
    const refresh = () => {
      choice.checked = box.checked;
      if (choice.checked) choice.rejected = false;
      showReject();
      choice.classId = select.value;
      select.classList.toggle('missing', choice.checked && !choice.classId);
      updateConclusion();
      renderReportPreview();
    };
    box.addEventListener('change', refresh);
    select.addEventListener('change', refresh);
    select.classList.toggle('missing', choice.checked && !choice.classId);
    body.append(el('tr', {},
      el('td', {}, box),
      el('td', { class: 'mono' }, `${v.names.c ? v.names.c.split(':')[1] : v.names.g.split(':')[1]} ${v.protein?.short || ''}`),
      el('td', {}, statusTag(v), reject),
      el('td', {}, select)));
  }
}

/** Un variant validé à l'œil compte comme trouvé tant qu'il reste coché ; décoché, la recherche redevient non concluante. */
const manualKept = s => Boolean(s?.manual && report.choices.get(s.manual.key)?.checked);
const soughtForReport = () => (manualKept(state.sought) ? { ...state.sought, outcome: 'trouvé' } : state.sought);

function updateConclusion(force = false) {
  if (report.edited && !force) return;
  $('repConclusion').value = state.ref && state.results.length ? conclusion(selectedForReport(), state.ref, state.results, soughtForReport(), state.merged.filter(isPending)) : '';
  report.edited = false;
}

$('repConclusion').addEventListener('input', () => { report.edited = true; renderReportPreview(); });
$('repRegenerate').addEventListener('click', () => { updateConclusion(true); renderReportPreview(); });
for (const id of ['repSample', 'repAuthor']) $(id).addEventListener('input', () => renderReportPreview());

/**
 * Bandeau au-dessus d'une capture du rapport : sens de la lecture par rapport au gène. Une lecture
 * Reverse est affichée dans son propre sens : bases complémentaires, gène orienté de droite à gauche.
 */
function directionBadge(result) {
  const forward = result.strand === '+';
  return el('div', { class: `direction ${forward ? 'forward' : 'reverse'}` },
    el('span', { class: 'badge' }, forward ? 'FORWARD' : 'REVERSE'),
    el('span', { class: 'arrow', 'aria-hidden': 'true' }, forward ? '5′ ━━━━━━━━━▶ 3′' : '3′ ◀━━━━━━━━━ 5′'));
}

/**
 * Bases de la référence génomique concernées par un variant normalisé (1-based, bornes incluses) :
 * bases supprimées ou substituées, bases dupliquées, ou les deux bases qui encadrent une insertion.
 */
function alteredSpan(v) {
  if (v.del.length) return { from: v.pos + 1, to: v.pos + v.del.length };
  if (v.type === 'dup') return { from: v.pos - v.ins.length + 1, to: v.pos };
  return { from: v.pos, to: v.pos + 1 };
}

/**
 * Base de la lecture en face du variant sur la référence (première base concernée), sur les deux brins.
 * readBase, lui, désigne le point de rupture visible (où les doubles pics commencent) : sur une Reverse
 * il peut être à plusieurs bases du variant, d'où des captures et repères décentrés.
 */
function variantCenter(result, v, fallback = null) {
  return centerFor(result, alteredSpan(v).from) ?? fallback;
}

/**
 * Capture pour chaque lecture qui soutient le variant (appel direct ou modélisation), centrée sur
 * l'altération de l'allèle muté, encadrée en rouge. À défaut de la localiser, on encadre la référence.
 */
function variantCaptures(v) {
  const sources = [
    ...v.reads.map(x => ({ result: x.result, center: variantCenter(x.result, v, x.readBase - 1), how: v.manual ? 'signal validé manuellement' : 'appel direct' })),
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

/** Rapport : ces captures, avec le sens de lecture et leur légende. */
function variantFigures(v) {
  return variantCaptures(v).map(({ result, how, mut, marked, src }) => {
    const where = marked.length > 1 ? `bases ${marked[0] + 1} à ${marked.at(-1) + 1} surlignées` : `base ${marked[0] + 1} surlignée`;
    const boxed = !mut ? 'bases de référence concernées encadrées en rouge (altération non localisée sur l’allèle muté)'
      : `${mut.junction ? 'jonction de la délétion' : 'altération'} encadrée en rouge sur ${mut.rows.length > 1 ? 'les deux allèles' : 'l’allèle muté'}`;
    const pos = state.ref.mapper ? `c.${state.ref.mapper.c(v.pos + 1)}` : `g.${v.pos + 1}`;
    return el('figure', {},
      directionBadge(result),
      el('img', { src, alt: `Chromatogramme ${result.name} autour de ${pos}` }),
      el('figcaption', {}, `${result.name} (${result.strand === '+' ? 'Forward' : 'Reverse'}, ${how}) — ${where}, ${boxed} ; lignes : lecture, génome, allèle 1, allèle 2 (sens de lecture).`));
  });
}

/** Capture d'une lecture à la position du variant recherché, bases de référence concernées encadrées. */
function soughtCapture(v, x) {
  const key = `recherche|${v.key}|${x.result.name}`;
  if (!report.images.has(key)) {
    const ann = annotationsOf(x.result);
    report.images.set(key, snapshot(x.result.read, ann.map, [x.center], x.center, { gaps: ann.gaps, context: contextFor(x.result), box: { genome: alteredSpan(v) } }));
  }
  return report.images.get(key);
}

/**
 * Rapport : variant recherché. S'il n'est pas retrouvé, capture de chaque lecture informative centrée
 * sur sa position, avec ce que dit la lecture (absence de signal, ou signal à vérifier).
 */
function soughtSection() {
  const s = state.sought;
  if (!s || !state.results.length) return [];
  const v = s.variant;
  const name = `${v.names.c}${v.protein?.short ? ` ${v.protein.short}` : ''}`;
  const out = [el('h2', {}, 'Variant recherché'),
    el('p', {}, el('span', { class: 'mono' }, name), v.location ? ` (${v.location})` : '', ' — ', manualKept(s) ? `signal compatible, non appelé par ${NAME}, ${s.manual.status}` : s.found ? `trouvé (${s.found.status})` : s.outcome === 'absent' ? 'non retrouvé' : `recherche non concluante : ${s.reason}`)];
  if (s.found) return out; // ses captures figurent avec les variants retenus
  for (const x of s.reads) {
    if (x.center === null) continue;
    if (manualKept(s) && s.manual.reads.some(y => y.result === x.result)) continue; // capture avec le variant retenu
    out.push(el('figure', {},
      directionBadge(x.result),
      el('img', { src: soughtCapture(v, x), alt: `Chromatogramme ${x.result.name} à la position ${v.names.c}` }),
      el('figcaption', {}, `${x.result.name} (${x.result.strand === '+' ? 'Forward' : 'Reverse'}) — position du variant recherché surlignée, bases de référence concernées encadrées en rouge : ${READ_VERDICT[x.evidence]}.`)));
  }
  return out;
}

/** Texte où chaque occurrence du symbole du gène est mise en italique (convention de nomenclature). */
function italicGene(text, gene) {
  if (!gene) return [text];
  const re = new RegExp(`(?<![A-Za-z0-9])${gene.replace(/[.*+?^${}()|[\]\\-]/g, '\\$&')}(?![A-Za-z0-9])`, 'g');
  const out = [];
  let last = 0;
  for (const m of text.matchAll(re)) {
    if (m.index > last) out.push(text.slice(last, m.index));
    out.push(el('i', { class: 'gene' }, m[0]));
    last = m.index + m[0].length;
  }
  if (last < text.length) out.push(text.slice(last));
  return out;
}

function renderReportPreview() {
  const view = $('reportView');
  const ready = Boolean(state.ref && state.results.length);
  $('repPrint').disabled = !ready;
  view.hidden = !ready;
  if (!ready) return;
  const ref = state.ref, gene = geneOf(ref);
  const selected = selectedForReport();
  const date = new Date().toLocaleDateString('fr-FR', { day: '2-digit', month: 'long', year: 'numeric' });

  const variants = selected.length
    ? selected.map(({ variant: v, classId }) => {
      const cls = classOf(classId);
      const fractions = v.reads.map(x => x.alleleFraction).filter(Number.isFinite).map(f => `${Math.round(100 * f)} %`).join(' / ');
      const rows = [
        ['Variant', v.names.c || v.names.g],
        ['Localisation', v.location || '—'],
        ['Protéine (prédite)', v.protein?.name ? `${v.protein.name} — ${v.protein.effect}` : v.protein?.effect || '—'],
        ['Génomique', v.names.g + (v.gnomad?.id ? ` · GRCh38 ${v.gnomad.id}` : '')],
        ['Génotype', `${v.genotype}${fractions ? ` (fraction ${fractions})` : ''}`],
        ['Confirmation', `${v.status} — ${[...v.reads.map(x => `${x.name} (${x.strand})`), ...v.supportedBy.map(x => `${x.name} (${x.strand}, modélisation)`)].join(', ')}`],
        ['gnomAD v4', v.gnomad ? formatFrequency(v.gnomad) : 'non interrogé'],
        ['Classification', cls ? cls.long : 'à préciser'],
      ];
      return el('div', { class: 'variant' },
        el('h3', { class: 'mono' }, v.names.c ? v.names.c.split(':')[1] : v.names.g.split(':')[1], v.protein?.short ? ` ${v.protein.short}` : ''),
        el('table', {}, el('tbody', {}, rows.map(([k, val]) => el('tr', {}, el('th', {}, k), el('td', { class: k === 'Classification' && cls ? `class-${cls.id}` : k === 'Variant' ? 'mono' : '' }, val))))),
        variantFigures(v));
    })
    : [el('p', {}, 'Aucun variant retenu.')];

  view.replaceChildren(
    el('img', { class: 'report-logo', src: 'img/janus-logo.png', alt: 'JANUS' }),
    el('h1', {}, 'Analyse par séquençage Sanger — gène ', el('i', { class: 'gene' }, gene)),
    el('p', { class: 'meta' }, [
      $('repSample').value.trim() ? `Échantillon : ${$('repSample').value.trim()}` : null,
      `Date : ${date}`,
      $('repAuthor').value.trim() ? `Analyse : ${$('repAuthor').value.trim()}` : null,
    ].filter(Boolean).join(' · ')),
    el('h2', {}, 'Conclusion'),
    el('p', { class: 'conclusion' }, italicGene($('repConclusion').value.trim() || '—', gene)),
    ...soughtSection(),
    el('h2', {}, selected.length > 1 ? 'Variants retenus' : 'Variant retenu'),
    ...variants,
    el('p', { class: 'disclaimer' }, `Analyse réalisée avec ${NAME} ${releaseLabel()} (déconvolution d’allèles de chromatogrammes Sanger, méthode inspirée de Tracy, Rausch et al., BMC Genomics 2020), outil de recherche non validé pour le diagnostic.${changedParams().length ? ` Paramètres modifiés : ${paramText(changedParams())}.` : ' Paramètres par défaut.'} Les nomenclatures p. sont prédites. Tout variant doit être confirmé visuellement sur le chromatogramme et par une méthode validée ; l’absence de variant détecté n’exclut pas un variant non détectable par cette méthode (mosaïque, grande délétion, allèle non amplifié). ${NAME} © 2026 — tous droits réservés.`),
  );
}

$('repPrint').addEventListener('click', () => {
  const missing = selectedForReport().filter(x => !x.classId);
  if (missing.length && !window.confirm(`${missing.length} variant(s) retenu(s) sans classification. Imprimer quand même ?`)) return;
  renderReportPreview();
  window.print();
});
