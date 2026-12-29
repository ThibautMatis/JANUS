// Page d'évaluation : choix du dossier et du tableau, vérification du lot, exécution, résultats.

import { NAME, releaseLabel } from '../../src/version.js';
import { readTable } from './table.js';
import { casesOfTables, place, byPlace, matchFiles, markDevelopment, markDuplicates } from './lot.js';
import { referenceProvider, prepareCase, throttleNcbi, evaluateLot, captures, compareFiles } from './run.js';
import { openJournal } from './journal.js';
import { openFolder, bothJournals, writeFile } from './save.js';
import { targetedScore, blindScore, byType, decoyScore, extraCalls, isDiscordant, conflicts } from './score.js';

throttleNcbi();
const $ = id => document.getElementById(id);
const GENES = ['BRCA1', 'BRCA2', 'PALB2', 'RAD51C', 'RAD51D', 'PTEN', 'CDH1', 'MSH2', 'MSH6', 'MLH1'];
const lot = { files: [], genbank: [], tables: [], cases: [], results: [], stop: false, running: false, date: null, journal: null, folder: null };

function el(tag, props = {}, ...children) {
  const node = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) { if (k === 'class') node.className = v; else if (k in node) node[k] = v; else node.setAttribute(k, v); }
  for (const c of children.flat()) if (c !== null && c !== undefined && c !== '') node.append(c instanceof Node ? c : String(c));
  return node;
}
const tag = (text, kind) => el('span', { class: `tag ${kind}` }, text);
function status(id, text, error = false) { const n = $(id); n.hidden = false; n.textContent = text; n.classList.toggle('error', error); }
function table(head, rows) {
  return el('div', { class: 'scroll' }, el('table', {},
    el('thead', {}, el('tr', {}, head.map(h => el('th', {}, h)))),
    el('tbody', {}, rows.map(r => (r instanceof Node ? r : el('tr', {}, r.map(x => el('td', {}, x))))))));
}
// Un nom de fichier .ab1 peut contenir un nom de patient : affiché à l'écran pour la relecture, il est retiré
// de l'export et masqué à l'impression.
const nameOf = name => el('span', { class: 'fname' }, name);
/** Découpe un texte autour des noms de fichiers du lot : [[texte, estUnNom], …]. */
function splitNames(text) {
  let parts = [[text, false]];
  if (!/\.(ab1|abi)/i.test(text)) return parts;
  const names = [...new Set(lot.files.map(f => f.name))].filter(n => text.includes(n)).sort((a, b) => b.length - a.length);
  for (const n of names) parts = parts.flatMap(([t, hit]) => (hit ? [[t, hit]] : t.split(n).flatMap((x, i) => (i ? [[n, true], [x, false]] : [[x, false]]))));
  return parts.filter(([t]) => t);
}
const withNames = text => splitNames(text).map(([t, hit]) => (hit ? nameOf(t) : t));
const withoutNames = text => splitNames(text).map(([t, hit]) => (hit ? '[fichier]' : t)).join('');
const nb = n => n.toLocaleString('fr-FR');
const plural = (n, one, many = one + 's') => `${nb(n)} ${n > 1 ? many : one}`;

$('engine').textContent = `Moteur : ${NAME} ${releaseLabel()}, paramètres par défaut`;

// --- Dossier et tableau -----------------------------------------------------------------------------

const isTrace = name => /\.(ab1|abi)$/i.test(name) && !name.startsWith('._');
const isGenbank = name => /\.(gb|gbk)$/i.test(name);

/** Parcourt un dossier et ses sous-dossiers. Seuls les noms sont lus : un .ab1 n'est ouvert qu'à l'analyse. */
async function walk(dir, path, out) {
  for await (const entry of dir.values()) {
    const p = `${path}/${entry.name}`;
    if (entry.kind === 'directory') {
      // Sous-dossier sans droit de lecture, fréquent sur un partage : signalé, sans arrêter la recherche.
      try { await walk(entry, p, out); } catch (e) { out.denied.push(`${p} (${e.message})`); }
    } else if (isTrace(entry.name)) {
      out.traces.push({ name: entry.name, path: p, arrayBuffer: async () => (await entry.getFile()).arrayBuffer() });
      if (out.traces.length % 200 === 0) status('folderStatus', `Recherche en cours : ${nb(out.traces.length)} fichiers .ab1…`);
    } else if (isGenbank(entry.name)) out.genbank.push(entry);
  }
}

function folderReady(name, out) {
  lot.files = out.traces;
  lot.genbank = out.genbank;
  resetLot();
  const lines = [`${name} : ${plural(out.traces.length, 'fichier .ab1 trouvé', 'fichiers .ab1 trouvés')}, sous-dossiers compris.`];
  if (out.genbank.length) lines.push(`${plural(out.genbank.length, 'référence GenBank', 'références GenBank')} dans ce dossier : utilisée(s) à la place de NCBI pour leur gène.`);
  for (const d of out.denied) lines.push(`⚠ Dossier non lu : ${d}`);
  status('folderStatus', lines.join('\n'), !out.traces.length);
}

$('folder').addEventListener('click', async () => {
  if (!window.showDirectoryPicker) return $('folderInput').click(); // Firefox, Safari
  let dir;
  try { dir = await window.showDirectoryPicker({ id: 'janus-lot', mode: 'read' }); } catch (e) {
    if (e.name !== 'AbortError') status('folderStatus', `Dossier non ouvert : ${e.message}`, true);
    return;
  }
  const out = { traces: [], genbank: [], denied: [] };
  status('folderStatus', 'Recherche des fichiers .ab1…');
  try { await walk(dir, dir.name, out); folderReady(dir.name, out); } catch (e) { status('folderStatus', `Dossier non lu : ${e.message}`, true); }
});
$('folderInput').addEventListener('change', e => {
  const all = [...e.target.files];
  if (all.length) folderReady(all[0].webkitRelativePath.split('/')[0], { traces: all.filter(f => isTrace(f.name)), genbank: all.filter(f => isGenbank(f.name)), denied: [] });
});
$('development').addEventListener('change', () => resetLot());
$('table').addEventListener('change', async e => {
  const files = [...e.target.files].sort((a, b) => a.name.localeCompare(b.name, 'fr', { numeric: true }));
  lot.tables = [];
  resetLot();
  $('tableStatus').hidden = $('several').hidden = true;
  if (!files.length) return;
  try {
    const tables = [];
    for (const f of files) {
      try { tables.push({ name: f.name, rows: await readTable(f) }); } catch (err) { throw new Error(files.length > 1 ? `${f.name} : ${err.message}` : err.message); }
    }
    const cases = casesOfTables(tables), count = n => plural(n, 'ligne lue', 'lignes lues');
    lot.tables = tables;
    const several = cases.filter(c => c.several);
    if (several.length) {
      $('severalTitle').textContent = `${plural(several.length, 'ligne contient', 'lignes contiennent')} plusieurs mutations : écartée(s) du calcul`;
      $('severalList').value = tables.map(t => [t.name, several.filter(c => c.table.name === t.name).map(c => c.line)]).filter(x => x[1].length).map(([name, lines]) => `${name} : ${lines.join(', ')}`).join('\n');
      $('several').hidden = false;
    }
    status('tableStatus', files.length === 1 ? `${count(cases.length)}.`
      : [...tables.map((t, i) => `T${i + 1} : ${t.name}, ${count(cases.filter(c => c.table.rank === i + 1).length)}.`), `Total : ${count(cases.length)}.`].join('\n'));
  } catch (err) { status('tableStatus', `${files.length > 1 ? 'Tableaux refusés' : 'Tableau refusé'} : ${err.message}.`, true); }
  updateButtons();
});

function resetLot() {
  lot.cases = [];
  lot.results = [];
  $('checkResult').replaceChildren();
  $('checkStatus').hidden = true;
  $('step-results').hidden = true;
  updateButtons();
}
function updateButtons() {
  $('check').disabled = lot.running || !lot.files.length || !lot.tables.length;
  $('run').disabled = lot.running || !lot.cases.some(c => !c.error && !c.excluded);
  for (const id of ['folder', 'table', 'development', 'forget', 'save']) $(id).disabled = lot.running;
}

// --- Vérification -----------------------------------------------------------------------------------

const EXPECTED = { présent: 'détecté', absent: 'non détecté', aucun: 'aucun variant' };

$('check').addEventListener('click', async () => {
  lot.running = true;
  resetLot();
  try {
    const texts = [];
    for (const g of lot.genbank) texts.push(await (g.getFile ? await g.getFile() : g).text());
    const cases = casesOfTables(lot.tables);
    lot.unknown = markDevelopment(cases, $('development').value);
    const unused = matchFiles(cases, lot.files, GENES);
    const getReference = referenceProvider(texts);
    for (const [i, c] of cases.entries()) await prepareCase(c, getReference, t => status('checkStatus', `Ligne ${nb(i + 1)} sur ${nb(cases.length)}. ${t}`));
    markDuplicates(cases);
    lot.cases = cases;
    renderCheck(cases, unused);
  } catch (e) { status('checkStatus', `Vérification interrompue : ${e.message}`, true); }
  lot.running = false;
  updateButtons();
});

function renderCheck(cases, unused) {
  const bad = cases.filter(c => c.error), out = cases.filter(c => c.excluded && !c.error), ok = cases.filter(c => !c.error && !c.excluded);
  const expected = k => ok.filter(c => c.expected === k).length;
  status('checkStatus', [
    `${plural(ok.length, 'cas prêt', 'cas prêts')} : ${expected('présent')} détecté(s), ${expected('absent')} non détecté(s)${expected('aucun') ? `, ${expected('aucun')} sans variant attendu` : ''}.`,
    bad.length ? `⚠ ${plural(bad.length, 'ligne à corriger', 'lignes à corriger')}, non évaluée(s) en l’état.` : '',
    out.length ? `${plural(out.length, 'ligne écartée', 'lignes écartées')} du calcul : statut autre que détecté ou non détecté, événement de plusieurs exons, plusieurs mutations dans la cellule, doublon, ou cas de mise au point.` : '',
    out.some(c => c.development) ? `Dont ${plural(out.filter(c => /mise au point/.test(c.excluded)).length, 'cas ayant servi', 'cas ayant servi')} à la mise au point de JANUS.` : '',
    lot.unknown.length ? `⚠ Cas de mise au point introuvables dans le tableau : ${lot.unknown.join(', ')}.` : '',
    ...new Set(ok.map(c => c.version?.note).filter(Boolean)),
  ].filter(Boolean).join('\n'));
  const rank = c => (c.error ? 0 : c.warnings?.length ? 1 : c.excluded ? 3 : 2);
  $('checkResult').replaceChildren(
    table(['Ligne', 'Prélèvement', 'Gène', 'Mutation', 'Attendu', 'Fichiers', 'Contrôle'], cases.slice().sort((a, b) => rank(a) - rank(b) || byPlace(a, b)).map(c => [
      place(c), c.id, c.gene, el('span', { class: 'mono' }, c.name || c.mutation || c.raw || '—'), EXPECTED[c.expected] ?? '—',
      el('span', { class: 'files' }, (c.reads || []).map(f => f.name).join('\n') || '—'),
      c.error ? [tag('à corriger', 'bad'), el('div', { class: 'note' }, c.error)]
        : c.excluded ? [tag('écarté', ''), el('div', { class: 'note' }, c.excluded)]
          : c.warnings.length ? [tag('à vérifier', 'warn'), ...c.warnings.map(w => el('div', { class: 'note' }, w))] : tag('prêt', 'ok')])),
    unused.length ? el('details', {}, el('summary', {}, `${plural(unused.length, 'fichier .ab1 non associé', 'fichiers .ab1 non associés')} à une ligne du tableau`),
      el('p', { class: 'files' }, unused.slice(0, 300).map(f => f.path || f.webkitRelativePath || f.name).join('\n'), unused.length > 300 ? `\n… et ${nb(unused.length - 300)} autres` : '')) : '');
}

// --- Exécution --------------------------------------------------------------------------------------

$('run').addEventListener('click', async () => {
  lot.running = true;
  lot.stop = false;
  updateButtons();
  $('stop').hidden = $('progress').hidden = false;
  $('step-results').hidden = true;
  // Erreurs d'une analyse précédente (dossier déconnecté, par exemple) : nouvelle tentative.
  for (const c of lot.cases) if (/^erreur pendant l’analyse/.test(c.error ?? '')) c.error = null;
  const start = Date.now();
  await keepAwake();
  let written = Date.now();
  const { results, resumed } = await evaluateLot(lot.cases, {
    journal: bothJournals(lot.journal, lot.folder?.journal),
    onResult: async done => {
      if (!lot.folder || Date.now() - written < 300000) return;
      await saveTable(PARTIAL, done);
      written = Date.now();
    },
    stopped: () => lot.stop,
    onProgress: ({ index, total, resumed: known, current }) => {
      $('progress').max = total;
      $('progress').value = index;
      const done = index - known; // la durée se mesure sur les cas réellement analysés
      const left = done > 4 ? Math.ceil((Date.now() - start) / done * (total - index) / 60000) : null;
      status('runStatus', `Cas ${nb(index + 1)} sur ${nb(total)} : ${current.id}${known ? ` · ${nb(known)} repris d’une analyse précédente` : ''}${left !== null ? ` · environ ${left > 90 ? `${Math.round(left / 60)} h` : `${left} min`} restante(s)` : ''}${lot.folder?.journal.error ? `\n⚠ Enregistrement dans le dossier impossible pour l’instant (${lot.folder.journal.error}). Nouvel essai en cours.` : ''}`);
    },
  });
  lot.results = results;
  lot.date = new Date();
  const saved = await saveEnd(results);
  lot.running = false;
  lot.awake?.release().catch(() => {});
  lot.awake = null;
  $('stop').hidden = $('progress').hidden = true;
  const failed = lot.cases.filter(c => /^erreur pendant l’analyse/.test(c.error ?? ''));
  status('runStatus', [`${lot.stop ? 'Arrêté : ' : 'Terminé : '}${plural(results.length, 'cas évalué', 'cas évalués')}${resumed ? `, dont ${nb(resumed)} repris d’une analyse précédente` : ''}.`,
    failed.length ? `⚠ ${plural(failed.length, 'cas non analysé', 'cas non analysés')} : ${failed[0].error}. Relancez l’évaluation pour les reprendre.` : '', saved.text].filter(Boolean).join('\n'), failed.length > 0 || saved.error);
  updateButtons();
  renderResults();
  showJournal();
});
$('stop').addEventListener('click', () => { lot.stop = true; });

// --- Enregistrement dans un dossier -----------------------------------------------------------------

const PARTIAL = 'evaluation_janus_en_cours.csv';

/** Écrit le tableau des résultats dans le dossier ; renvoie le message d'erreur, ou null (fichier ouvert dans Excel, par exemple). */
async function saveTable(name, results) {
  try { await writeFile(lot.folder.dir, name, csv(exportRows(results))); return null; } catch (e) { return e.message; }
}
/** Fin d'analyse : dernier lot, puis tableau complet daté (ou « en cours » si l'analyse a été arrêtée). */
async function saveEnd(results) {
  if (!lot.folder) return { text: '', error: false };
  await lot.folder.journal.flush();
  const d = lot.date, two = n => String(n).padStart(2, '0');
  const name = lot.stop ? PARTIAL : `evaluation_janus_${d.getFullYear()}-${two(d.getMonth() + 1)}-${two(d.getDate())}_${two(d.getHours())}h${two(d.getMinutes())}.csv`;
  const error = await saveTable(name, results) ?? lot.folder.journal.error;
  if (error) return { text: `⚠ Résultats non enregistrés dans le dossier : ${error}. Utilisez « Exporter le détail ».`, error: true };
  if (!lot.stop) await lot.folder.dir.removeEntry(PARTIAL).catch(() => {});
  return { text: `Résultats enregistrés dans ${lot.folder.dir.name}/${name}.`, error: false };
}

$('save').addEventListener('click', async () => {
  let dir;
  try { dir = await window.showDirectoryPicker({ id: 'janus-resultats', mode: 'readwrite' }); } catch (e) {
    if (e.name !== 'AbortError') status('saveStatus', `Dossier non ouvert : ${e.message}`, true);
    return;
  }
  try {
    const journal = await openFolder(dir), n = await journal.count();
    lot.folder = { dir, journal };
    status('saveStatus', `Enregistrement dans ${dir.name}.${n ? ` ${plural(n, 'résultat déjà enregistré', 'résultats déjà enregistrés')} : repris au lancement si le lot est le même.` : ''}`);
  } catch (e) { lot.folder = null; status('saveStatus', `Impossible d’écrire dans ce dossier : ${e.message}`, true); }
});
if (!window.showDirectoryPicker) {
  $('save').hidden = true;
  status('saveStatus', 'Ce navigateur ne permet pas d’enregistrer dans un dossier : utilisez Chrome ou Edge.', true);
}

/** Demande au poste de ne pas se mettre en veille pendant l'analyse (sans effet sur une extinction programmée). */
async function keepAwake() {
  try { lot.awake = await navigator.wakeLock?.request('screen'); } catch { lot.awake = null; }
}
// Le navigateur lève cette demande quand l'onglet est masqué : elle est renouvelée à son retour.
document.addEventListener('visibilitychange', () => { if (lot.running && $('stop').hidden === false && document.visibilityState === 'visible') keepAwake(); });

/** Résultats mémorisés dans ce navigateur : combien, et de quoi les effacer. */
async function showJournal() {
  const n = lot.journal ? await lot.journal.count() : 0;
  $('journal').textContent = !lot.journal ? 'Ce navigateur refuse la mémorisation : une analyse interrompue sera à refaire en entier.'
    : n ? `${plural(n, 'résultat mémorisé', 'résultats mémorisés')} dans ce navigateur, sans numéro de prélèvement ni nom de fichier.` : '';
  $('forget').hidden = !n;
}
openJournal().then(j => { lot.journal = j; showJournal(); });
$('forget').addEventListener('click', async () => { if (!lot.running) { await lot.journal.clear(); showJournal(); } });

// --- Résultats --------------------------------------------------------------------------------------

const pct = x => `${(100 * x).toLocaleString('fr-FR', { maximumFractionDigits: 1 })} %`;
const rate = w => (w ? [el('b', {}, pct(w.p)), ` (${w.k}/${w.n})`] : '—');
const interval = w => (w ? `${pct(w.lo)} à ${pct(w.hi)}` : '—');
const TARGETED = { VP: ['trouvé, attendu', 'ok'], VN: ['non trouvé, attendu', 'ok'], FN: ['faux négatif', 'bad'], FP: ['faux positif', 'bad'], NC: ['non concluant', 'warn'] };
const BLIND = { confirmé: ['trouvé, confirmé F/R', 'ok'], 'à confirmer': ['trouvé sur un seul brin', 'warn'], 'autre nom': ['indel nommé autrement', 'bad'], manqué: ['non trouvé', 'bad'],
  'sans appel': ['aucun appel', 'ok'], 'appel en trop': ['appel non attendu', 'bad'], 'autre appel': ['autre variant, à relire', 'warn'], NC: ['non concluant', 'warn'] };
const label = (map, k) => (k ? tag(...map[k]) : '—');
const strandName = x => (x.strand === '+' ? 'Forward' : 'Reverse');
const readText = x => `${strandName(x)}, ${x.quality}${x.evidence ? ` : ${x.evidence}` : ''}`;
const readLines = r => el('span', { class: 'files' }, [...r.reads.map(x => [nameOf(`${x.name} `), readText(x)]), ...r.failed.map(f => [nameOf(`${f.name} `), `Lecture ignorée : ${f.reason}`])].flatMap((x, i) => (i ? ['\n', ...x] : x)));

/** Verdict contesté : l'utilisateur choisit les .ab1 qu'il a ouverts dans JANUS, comparés à ceux du cas. */
function comparison(r) {
  const input = el('input', { type: 'file', accept: '.ab1,.abi', multiple: true }), out = el('pre', { class: 'detail', hidden: true });
  input.addEventListener('change', async () => {
    out.hidden = false;
    out.textContent = 'Comparaison…';
    try { out.textContent = (await compareFiles(r.case, [...input.files])).join('\n'); } catch (e) { out.textContent = `Comparaison impossible : ${e.message}`; }
  });
  return el('div', { class: 'compare' }, el('label', {}, `Vous voyez autre chose dans ${NAME} ? Choisissez les .ab1 que vous y avez ouverts : `, input), out);
}

function renderResults() {
  const R = lot.results;
  $('step-results').hidden = !R.length;
  if (!R.length) return;
  const t = targetedScore(R), b = blindScore(R), d = decoyScore(R), types = byType(R);
  const errors = lot.cases.filter(c => c.error), excluded = lot.cases.filter(c => c.excluded && !c.error);
  const bad = R.filter(isDiscordant), extras = extraCalls(R);
  const out = [];
  out.push(el('p', { class: 'note' }, `${NAME} ${releaseLabel()}, paramètres par défaut · évaluation du ${lot.date.toLocaleDateString('fr-FR')} · ${plural(R.length, 'cas évalué', 'cas évalués')}, ${plural(errors.length, 'ligne à corriger', 'lignes à corriger')}, ${plural(excluded.length, 'ligne écartée', 'lignes écartées')}${lot.stop ? ' · évaluation arrêtée avant la fin' : ''}`));
  if (lot.tables.length > 1) out.push(el('p', { class: 'note' }, `Tableaux réunis : ${lot.tables.map((x, i) => `T${i + 1} = ${x.name}`).join(', ')}.`));

  out.push(el('h3', {}, 'Avec la mutation recherchée'),
    table(['Indicateur', 'Résultat', 'Intervalle à 95 %', 'Calcul'], [
      ['Sensibilité', rate(t.sensitivity), interval(t.sensitivity), `${t.vp} trouvés, ${t.fn} faux négatifs`],
      ['Spécificité', rate(t.specificity), interval(t.specificity), `${t.vn} non trouvés, ${t.fp} faux positifs`],
      ['Non concluants', rate(t.inconclusive), interval(t.inconclusive), `${t.ncPos} chez les détectés, ${t.ncNeg} chez les non détectés`],
      ['Sensibilité, non concluants comptés comme échecs', rate(t.sensitivityAll), interval(t.sensitivityAll), 'lecture la plus sévère'],
    ]));

  out.push(el('h3', {}, 'Sans indiquer la mutation'),
    table(['Indicateur', 'Résultat', 'Intervalle à 95 %', 'Calcul'], [
      ['Mutation trouvée et bien nommée', rate(b.detection), interval(b.detection), `${b.confirmed} confirmées F/R, ${b.single} sur un seul brin, ${b.renamed} nommées autrement, ${b.missed} non trouvées, ${b.ncPos} positions non lues (hors calcul)`],
      ['… dont confirmée sur les deux brins', rate(b.confirmedRate), interval(b.confirmedRate), 'retenue d’office dans le rapport'],
      ['Négatifs sans aucun autre variant confirmé', rate(b.clean95), interval(b.clean95), `${b.clean} sans appel, ${b.other + b.extra} avec un autre variant à relire, ${b.ncNeg} non concluants (hors calcul)`],
    ]),
    el('p', { class: 'note' }, 'Un autre variant chez un cas négatif n’est pas forcément une erreur : « non détecté » ne porte que sur la mutation recherchée. Ce chiffre n’est donc pas une spécificité.'));

  if (d.total) out.push(el('h3', {}, 'Contrôles croisés'),
    el('p', {}, `Les mutations des autres prélèvements du même gène, recherchées là où elles ne sont pas attendues et où la position est lue : ${plural(d.total, 'recherche')}, ${d.absent} non trouvée(s), ${d.found} trouvée(s), ${d.nc} non concluante(s).`),
    el('p', { class: 'note' }, 'À titre indicatif : ces recherches ne sont pas indépendantes et le statut réel n’a pas été vérifié. Elles ne comptent pas dans la spécificité.'),
    d.found ? table(['Prélèvement', 'Gène', 'Mutation trouvée'], R.flatMap(r => r.decoys.filter(x => x.outcome === 'trouvé').map(x => [r.id, r.gene, el('span', { class: 'mono' }, x.name)]))) : '');

  if (types.length) out.push(el('h3', {}, 'Par type de variant'),
    table(['Type', 'Cas', 'Sensibilité, mutation recherchée', 'Intervalle à 95 %', 'Non concluants', 'Trouvée sans l’indiquer'], types.map(x =>
      [x.label, x.n, rate(x.targeted.sensitivity), interval(x.targeted.sensitivity), x.targeted.ncPos, rate(x.blind.detection)])));

  out.push(el('h3', {}, `Discordances et cas non concluants (${bad.length})`));
  if (!bad.length) out.push(el('p', {}, 'Aucune.'));
  for (const r of bad) {
    const pics = el('div', { class: 'proof' });
    const box = el('details', { class: 'case' },
      el('summary', {}, `${r.id} · ${r.gene} `, el('span', { class: 'mono' }, r.mutation || 'aucun variant attendu'), ` · attendu : ${EXPECTED[r.expected]} `, r.targeted ? label(TARGETED, r.targeted) : '', ' ', label(BLIND, r.blind)),
      r.reason ? el('p', {}, `Motif donné par ${NAME} : ${r.reason}.`) : '',
      r.called ? el('p', {}, 'Appelé : ', el('span', { class: 'mono' }, r.called), ` (${r.genotype}, ${r.status}${r.fractions ? `, ${r.fractions}` : ''})`) : '',
      r.extras.length ? el('p', {}, 'Autres appels : ', r.extras.map(x => `${x.name} (${x.status})`).join(', ')) : '',
      readLines(r), r.mutation ? comparison(r) : '', pics);
    box.addEventListener('toggle', async () => {
      if (!box.open || pics.childNodes.length) return;
      pics.append(el('p', { class: 'note' }, 'Chromatogrammes en préparation…'));
      await new Promise(x => setTimeout(x, 20));
      try {
        const list = await captures(r.case);
        pics.replaceChildren(...(list.length ? list.map(x => el('figure', {}, el('figcaption', {}, nameOf(`${x.name} `), x.text), el('img', { src: x.src, alt: x.text }))) : [el('p', { class: 'note' }, 'Aucune capture : position non lue.')]));
      } catch (e) { pics.replaceChildren(el('p', { class: 'note' }, `Capture impossible : ${e.message}`)); }
    });
    out.push(box);
  }

  const mixed = R.filter(r => conflicts(r).length);
  if (mixed.length) out.push(el('h3', {}, `Lectures contradictoires (${mixed.length})`),
    el('p', { class: 'note' }, `Sur un même brin, une lecture montre la mutation et une autre ne la montre pas. Le verdict de ${NAME} est gardé, mais vérifiez que tous ces fichiers viennent du même prélèvement.`),
    table(['Ligne', 'Prélèvement', 'Gène', 'Mutation', 'Attendu', 'Mutation recherchée', 'Lectures'], mixed.map(r =>
      [place(r.case), r.id, r.gene, el('span', { class: 'mono' }, r.mutation), EXPECTED[r.expected], label(TARGETED, r.targeted), readLines(r)])));

  if (extras.length) out.push(el('h3', {}, 'Autres variants appelés'),
    el('p', { class: 'note' }, 'Un variant revu dans plusieurs prélèvements est souvent un polymorphisme. Les autres sont à relire.'),
    table(['Gène', 'Variant', 'Prélèvements', 'Détail'], extras.map(x => [x.gene, el('span', { class: 'mono' }, x.name), new Set(x.cases.map(c => c.id)).size, x.cases.map(c => `${c.id} (${c.genotype}, ${c.status})`).join(', ')])));

  out.push(el('h3', {}, 'Tous les cas'),
    table(['Ligne', 'Prélèvement', 'Gène', 'Mutation', 'Attendu', 'Mutation recherchée', 'Sans l’indiquer', 'Lectures'], R.map(r =>
      [place(r.case), r.id, r.gene, el('span', { class: 'mono' }, r.mutation || '—'), EXPECTED[r.expected], label(TARGETED, r.targeted), label(BLIND, r.blind), readLines(r)])));
  if (errors.length || excluded.length) out.push(el('h3', {}, 'Lignes non évaluées'),
    table(['Ligne', 'Prélèvement', 'Gène', 'Mutation', 'Raison'], [...errors, ...excluded].map(c => [place(c), c.id, c.gene, el('span', { class: 'mono' }, c.raw), withNames(`${c.error ? 'à corriger' : 'écartée'} : ${c.error || c.excluded}`)])));
  $('results').replaceChildren(...out.filter(x => x !== ''));
  $('step-results').scrollIntoView({ behavior: 'smooth' });
}

// --- Export -----------------------------------------------------------------------------------------

function csv(rows) {
  // Une cellule commençant par = + - @ serait lue comme une formule par Excel.
  const cell = x => { const s = String(x ?? ''); return `"${(/^[=+\-@]/.test(s) ? `'${s}` : s).replace(/"/g, '""')}"`; };
  return '\uFEFF' + rows.map(r => r.map(cell).join(';')).join('\r\n');
}
function exportRows(results) {
  const head = ['ligne', 'prelevement', 'gene', 'transcrit', 'mutation', 'type', 'attendu', 'mutation_recherchee', 'sans_l_indiquer', 'motif', 'appel', 'genotype', 'confirmation', 'fractions', 'autres_appels', 'lectures', 'version_janus', 'lectures_contradictoires', 'tableau'];
  const rows = results.map(r => [r.line, r.id, r.gene, r.transcript, r.mutation, r.type, EXPECTED[r.expected], r.targeted ? TARGETED[r.targeted][0] : '', BLIND[r.blind][0], r.reason, r.called, r.genotype, r.status, r.fractions,
    r.extras.map(x => `${x.name} (${x.status})`).join(', '), [...r.reads.map(readText), ...r.failed.map(f => `lecture ignorée : ${withoutNames(f.reason)}`)].join(' | '), releaseLabel(), conflicts(r).map(x => (x === '+' ? 'Forward' : 'Reverse')).join(', '), r.case.table.name]);
  for (const c of lot.cases.filter(x => x.error || x.excluded)) rows.push([c.line, c.id, c.gene, c.transcript, c.raw, '', EXPECTED[c.expected] ?? '', 'non évalué', 'non évalué', withoutNames(c.error || c.excluded), '', '', '', '', '', '', releaseLabel(), '', c.table.name]);
  return [head, ...rows];
}
$('export').addEventListener('click', () => {
  const url = URL.createObjectURL(new Blob([csv(exportRows(lot.results))], { type: 'text/csv;charset=utf-8' }));
  el('a', { href: url, download: 'evaluation_janus.csv' }).click();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
});
// Fermer l'onglet perdrait l'évaluation en cours ou ses résultats.
window.addEventListener('beforeunload', e => { if (lot.running || lot.results.length) e.preventDefault(); });
$('print').addEventListener('click', () => window.print());
