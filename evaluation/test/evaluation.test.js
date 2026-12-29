import test from 'node:test';
import assert from 'node:assert/strict';
import { mkdtempSync, readFileSync, readdirSync, rmSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { tmpdir } from 'node:os';
import { join, basename } from 'node:path';
import { fileURLToPath } from 'node:url';
import { appLogicSource } from '../extract.js';
import { openFolder, bothJournals } from '../src/save.js';
import { parseDelimited, readTable } from '../src/table.js';
import { cleanMutation, cleanGene, casesOf, countMutations, casesOfTables, place, linkOf, matchFiles, markDevelopment, markDuplicates } from '../src/lot.js';
import { referenceProvider, prepareCase, evaluateLot, compareFiles } from '../src/run.js';
import { wilson, targetedScore, blindScore, conflicts } from '../src/score.js';

const at = p => fileURLToPath(new URL(p, import.meta.url));
const read = p => readFileSync(at(p), 'utf8');
const HEAD = 'N° prelevement;Gene;Mutation;Statut detection';
const fake = (name, folder = 'lot') => ({ name, path: `${folder}/${name}` });

test('verdicts repris de la version courante de JANUS', () => {
  assert.equal(read('../src/app-logic.gen.js'), appLogicSource(read('../../src/app.js')), 'relancer node evaluation/build.js');
  // Étapes du bouton « Analyser » reproduites dans run.js, et réglages par défaut du moteur.
  const app = read('../../src/app.js');
  assert.ok(app.includes("state.merged = mergeCalls(results.filter(r => r.quality.verdict !== 'illisible'), state.ref);"));
  for (const x of ["key: 'ratio', def: 0.25", "key: 'minSignal', def: 0.08", "key: 'snrMin', def: 4"]) assert.ok(app.includes(x), x);
});

test('colonnes Gene et Mutation du laboratoire', () => {
  assert.deepEqual(cleanGene('X1 (NM_1.3  )'), { gene: 'X1', transcript: 'NM_1.3' });
  const text = s => cleanMutation(s).text;
  assert.equal(text('GEC c.123dupA p.(Val42Glyfs*6)'), 'c.123dupA');
  assert.equal(text('GEC c.456G>A p.(Val99Glyfs*4) r.300_456del'), 'c.456G>A');
  assert.equal(text('GEC c.789delA'), 'c.789delA');
  assert.equal(text('NM_000059.4:c.1813dup'), 'c.1813dup');
  assert.equal(text('1813dup'), 'c.1813dup');
  assert.equal(cleanMutation('GEC c.123dupA').gene, '');
  assert.equal(cleanMutation('GEC MSH2 Del ex2-3_complexe').gene, 'MSH2');
  assert.ok(cleanMutation('GEC Del ex2-3 c.20-?_90+?del p.?').outOfScope);
});

test('statuts, lignes écartées et lignes à corriger', () => {
  const [a, b, c, d, e, f, g] = casesOf(parseDelimited([HEAD, 'AB123-01;X1;c.5del;Detecte', 'AB124-01;X1;c.5del;NonDetecte', 'AB125-01;X1;c.5del;NonTeste',
    'AB126-01;X1;GEC MSH2 c.5del;Detecte', 'AB127-01;X1;c.5del;', 'AB128-01;X1;;Detecte', 'AB129-01;X1;négatif;'].join('\n')));
  assert.deepEqual([a, b, g].map(x => [x.expected, x.error, x.excluded]), [['présent', null, null], ['absent', null, null], ['aucun', null, null]]);
  assert.equal(c.excluded, 'non testé');
  assert.match(d.error, /cite MSH2/);
  assert.equal(e.excluded, 'statut absent');
  assert.equal(f.excluded, 'mutation non renseignée');
  // Colonne inconnue ignorée ; point-virgule non protégé dans une cellule : ligne refusée.
  const [ok, shifted] = casesOf(parseDelimited('N° prelevement;Indications;Gene;Mutation;Statut detection\nABC123-1;"a;b";X1;GEC_RCP c.5del;Detecte\nABC124-1;a;b;X1;c.5del;Detecte'));
  assert.deepEqual([ok.gene, ok.mutation, ok.error], ['X1', 'c.5del', null]);
  assert.match(shifted.error, /plus de cellules/);
});

test('doublons du tableau brut', () => {
  const v = { pos: 4, del: 'A', ins: '' };
  const make = (line, expected, extra = {}) => ({ line, id: 'AB123-01', gene: 'X1', expected, variant: v, mutation: 'c.5del', known: [], error: null, excluded: null, ...extra });
  const same = [make(2, 'présent'), make(3, 'présent'), make(4, 'absent', { excluded: 'non testé' }), make(5, 'présent', { gene: 'X2' })];
  markDuplicates(same);
  assert.deepEqual(same.map(c => c.excluded), [null, 'doublon de la ligne 2', 'non testé', null]);
  const opposite = [make(2, 'présent'), make(3, 'absent')];
  markDuplicates(opposite);
  assert.ok(opposite.every(c => /contradictoires.*2, 3/.test(c.error)));
  // Numéro écrit avec et sans suffixe : mêmes fichiers, donc même prélèvement.
  const reads = [fake('X1_AB123-01-001_F.ab1'), fake('X1_AB123-01-001_R.ab1')], long = { id: 'AB123-01-001', reads: [...reads].reverse() };
  const twice = [make(2, 'présent', { reads }), make(3, 'présent', long), make(4, 'présent', { ...long, mutation: 'c.9A>G', variant: { pos: 8, del: 'A', ins: 'G' } }), make(5, 'présent', { id: 'AB123-02', reads: [fake('X1_AB123-02_F.ab1')] })];
  markDuplicates(twice);
  assert.deepEqual(twice.map(c => c.excluded), [null, 'doublon de la ligne 2', null, null]);
  assert.deepEqual(twice.map(c => c.known), [['c.9A>G'], ['c.9A>G'], ['c.5del', 'c.5del'], []], 'autre mutation du même prélèvement connue');
});

test('cas ayant servi à la mise au point', () => {
  const v = pos => ({ pos, del: 'A', ins: '' });
  const make = (line, id, pos) => ({ line, id, gene: 'X1', expected: 'présent', variant: v(pos), mutation: `c.${pos}del`, known: [], error: null, excluded: null });
  const list = [make(2, 'AB123-01', 4), make(3, 'AB123-01', 4), make(4, 'AB123-01', 9), make(5, 'AB124-01', 4), make(6, 'AB125-01', 4), make(7, 'AB126-01', 4)];
  assert.deepEqual(markDevelopment(list, '3, 6-6\nab126-01 99'), ['99']);
  markDuplicates(list);
  assert.deepEqual(list.map(c => /mise au point/.test(c.excluded)), [true, true, false, false, true, true], 'le doublon d’un cas exclu l’est aussi');
});

test('plusieurs mutations dans une cellule', () => {
  for (const [raw, n] of [['GEC c.2808_2811delACAA p.(Ala938Profs*21);GEC c.71T>A p.(Leu24*)', 2], ['GEC c.2585A>G p.(Tyr839_Lys862del) r.2515_2586del', 1], ['c.886delT c.886delT', 1],
    ['GEC C.2487delT P.(Phe829Leufs*17)', 1], ['GEC c.210-2A>C p.?;GEC c.*1516T>C p.?;GEC c.*1565C>A p.?', 3], ['négatif', 0]]) assert.equal(countMutations(raw), n, raw);
  const [a, b] = casesOf(parseDelimited([HEAD, 'AB123-01;X1;"GEC c.5del;GEC c.9A>G";Detecte', 'AB124-01;X1;c.5del;Detecte'].join('\n')));
  assert.deepEqual([a.excluded, b.excluded], ['plusieurs mutations dans la cellule', null]);
});

test('plusieurs tableaux réunis', () => {
  const rows = (head, ...lines) => parseDelimited([head, ...lines].join('\n'));
  const tables = [{ name: '2021.csv', rows: rows(HEAD, 'AB123-01;X1;c.5del;Detecte', 'AB124-01;X1;c.5del;Detecte') },
    { name: '2022.csv', rows: rows('Gene;Mutation;Statut detection;Indications;N° prelevement', 'X1;c.5del;Detecte;a;AB123-01', 'X1;c.5del;NonDetecte;a;AB125-01', 'X1;c.5del;NonDetecte;a;AB124-01') }];
  const cases = casesOfTables(tables);
  assert.deepEqual(cases.map(place), ['T1:2', 'T1:3', 'T2:2', 'T2:3', 'T2:4']);
  assert.deepEqual(cases.map(c => c.id), ['AB123-01', 'AB124-01', 'AB123-01', 'AB125-01', 'AB124-01'], 'colonnes propres à chaque tableau');
  for (const c of cases) c.variant = { pos: 4, del: 'A', ins: '' };
  assert.throws(() => markDevelopment(cases, '3'), /préciser lequel.*T1:3/);
  assert.deepEqual(markDevelopment(cases, 'T2:3-3, T3:2'), ['T3:2']);
  markDuplicates(cases);
  assert.deepEqual(cases.map(c => c.excluded), [null, null, 'doublon de la ligne T1:2', 'a servi à la mise au point de JANUS', null]);
  assert.match(cases[4].error, /contradictoires.*T1:3, T2:4/);
  assert.equal(place(casesOfTables(tables.slice(0, 1))[0]), '2', 'un seul tableau : numéros de ligne seuls');
  assert.throws(() => casesOfTables([tables[0], { name: 'vide.csv', rows: [] }]), /vide\.csv : tableau vide/);
});

test('enregistrement dans un dossier', async () => {
  // Dossier en mémoire, avec la partie de l'interface du navigateur utilisée par save.js.
  const make = () => { const items = new Map(); const dir = { items, broken: false, kind: 'directory',
    getDirectoryHandle: async n => { if (!items.has(n)) items.set(n, make()); return items.get(n); },
    getFileHandle: async n => { if (dir.broken) throw new Error('déconnecté'); return { createWritable: async () => { let t = ''; return { write: async x => { t += x; }, close: async () => { items.set(n, { kind: 'file', name: n, getFile: async () => ({ text: async () => t }) }); } }; } }; },
    async *values() { yield* items.values(); } }; return dir; };
  const dir = make();
  let time = 0;
  const a = await openFolder(dir, { every: 10, now: () => time }), sub = dir.items.get('reprise_janus');
  await a.put('k1', { x: 1 });
  assert.equal(sub.items.size, 0);
  time = 10;
  await a.put('k2', { x: 2 });
  assert.equal(sub.items.size, 1);
  sub.broken = true;
  time = 20;
  await a.put('k3', { x: 3 });
  assert.equal(a.error, 'déconnecté');
  sub.broken = false;
  await a.flush();
  assert.equal(a.error, null);
  // Fichier coupé par une extinction : la ligne incomplète est ignorée.
  sub.items.set('c', { kind: 'file', name: 'resultats_x.jsonl', getFile: async () => ({ text: async () => '["k4",{"x":4}]\n["k5",{"x"' }) });
  const b = await openFolder(dir);
  assert.deepEqual([await b.count(), await b.get('k3'), await b.get('k5')], [4, { x: 3 }, undefined]);
  // Résultat présent dans le navigateur seulement : repris et recopié ; navigateur en panne : sans effet.
  const both = bothJournals({ get: async k => (k === 'k9' ? { x: 9 } : undefined), put: async () => { throw new Error('plein'); } }, b);
  assert.deepEqual(await both.get('k9'), { x: 9 });
  await both.put('k10', { x: 10 });
  await b.flush();
  assert.equal(await (await openFolder(dir)).count(), 6);
});

test('association des fichiers par le numéro de prélèvement', () => {
  assert.equal(linkOf('AB123-03-001', 'msh2_ab123-03-001_30h_c-3-f'), 'complet');
  assert.equal(linkOf('AB123-03-001', 'msh2_ab123_30h_f'), 'début');
  assert.equal(linkOf('AB123-03-001', 'msh2_ab123-01-001_30h'), 'contraire');
  assert.equal(linkOf('AB123-03', 'ab123-03-001_f'), 'complet');
  assert.equal(linkOf('AB123-03', 'ab1234-03_f'), null);
  assert.equal(linkOf('AB123-03', 'xab123-03_f'), null);
  // Numéro à six caractères : le voisin ABC124 partage les cinq premiers, sans être le même.
  assert.equal(linkOf('ABC123-1', 'x1_abc123-1_f'), 'complet');
  assert.equal(linkOf('ABC123-1', 'x1_abc123-01_f'), 'complet');
  assert.equal(linkOf('ABC123-1', 'x1_abc124-1_f'), null);
  assert.equal(linkOf('ABC123-1', 'x1_abc12_f'), 'début');
  const match = (ids, names) => { const cs = casesOf(parseDelimited([HEAD, ...ids.map(i => `${i};X1;c.5del;Detecte`)].join('\n'))); const unused = matchFiles(cs, names.map(n => fake(n)), ['X2']); return [cs, unused]; };
  let [[a], unused] = match(['AB123-03'], ['X1_AB123_F.ab1', 'X1_AB123_R.ab1', 'X2_AB123_F.ab1', 'X1_AB999_F.ab1']);
  assert.deepEqual([a.reads.map(f => f.name), unused.length], [['X1_AB123_F.ab1', 'X1_AB123_R.ab1'], 2]);
  // Début commun à deux prélèvements, ou suite contradictoire : signalé, jamais deviné.
  let [two] = match(['AB123-01', 'AB123-02'], ['X1_AB123_F.ab1']);
  assert.ok(two.every(c => /distinguer/.test(c.error)));
  [two] = match(['AB123-01', 'AB123-02'], ['X1_AB123-01_F.ab1', 'X1_AB123-02_F.ab1']);
  assert.deepEqual(two.map(c => c.reads.map(f => f.name)), [['X1_AB123-01_F.ab1'], ['X1_AB123-02_F.ab1']]);
  // Numéro incomplet alors qu'un autre prélèvement de même début, absent du tableau, est dans le dossier.
  [[a]] = match(['AB123-03'], ['X1_AB123_F.ab1', 'X1_AB123-01_F.ab1']);
  assert.match(a.error, /numéro incomplet/);
  // Fichiers des deux prélèvements : seuls ceux du bon numéro sont pris.
  [[a]] = match(['AB123-03'], ['X1_AB123-03_F.ab1', 'X1_AB123-01_F.ab1', 'X1_AB123-01_R.ab1']);
  assert.deepEqual([a.error, a.reads.map(f => f.name)], [null, ['X1_AB123-03_F.ab1']]);
  [[a]] = match(['AB123-03'], ['X1_AB123-03-001_F.ab1', 'X1_AB123-03-002_R.ab1']);
  assert.match(a.warnings.join(), /AB123-03-001, AB123-03-002/);
  [[a]] = match(['AB123-03'], ['X1_AB123-01_F.ab1']);
  assert.match(a.error, /autre numéro/);
});

test('tableau : CSV cité, Windows-1252, classeur Excel', async () => {
  assert.deepEqual(parseDelimited('a;b\n"x;1";"dit ""y"""\r\n'), [['a', 'b'], ['x;1', 'dit "y"']]);
  const file = (name, buffer) => ({ name, arrayBuffer: async () => buffer.buffer.slice(buffer.byteOffset, buffer.byteOffset + buffer.length) });
  assert.deepEqual((await readTable(file('t.csv', Buffer.from('gène;c\n1;2', 'latin1'))))[0], ['gène', 'c']);
  const rows = await readTable(file('t.xlsx', readFileSync(at('tableau.xlsx'))));
  assert.deepEqual(rows[0], ['N° prelevement', 'Gene', 'Mutation', 'Statut detection']);
  assert.deepEqual(rows[1], ['AB123-01', 'X1 (NM_1.1)', 'c.5G>A & c.7del', 'Detecte']);
  assert.deepEqual(rows[3], ['42', '', '', 'NonDetecte'], 'ligne vide et cellules vides conservées');
});

test('intervalle de Wilson', () => {
  const w = wilson(48, 50); // valeurs de référence : 0,865 à 0,989
  assert.ok(Math.abs(w.lo - 0.8654) < 5e-4 && Math.abs(w.hi - 0.9890) < 5e-4);
  assert.equal(wilson(0, 0), null);
  assert.equal(wilson(10, 10).hi, 1);
});

test('lot fictif complet', async t => {
  const dir = mkdtempSync(join(tmpdir(), 'janus-lot-'));
  t.after(() => rmSync(dir, { recursive: true }));
  execFileSync(process.execPath, [at('../make-demo-lot.js'), dir]);
  const files = readdirSync(dir, { recursive: true }).filter(p => p.endsWith('.ab1'))
    .map(p => ({ name: basename(p), path: p, arrayBuffer: async () => { const b = readFileSync(join(dir, p)); return b.buffer.slice(b.byteOffset, b.byteOffset + b.length); } }));
  const csv = readFileSync(join(dir, 'tableau.csv'));
  const cases = casesOf(await readTable({ name: 'tableau.csv', arrayBuffer: async () => csv.buffer.slice(csv.byteOffset, csv.byteOffset + csv.length) }));
  const unused = matchFiles(cases, files);
  assert.deepEqual([...new Set(unused.map(f => f.name.slice(10, 15)))].sort(), ['CC304', 'CC308', 'ZZ999']);
  const getRef = referenceProvider([readFileSync(join(dir, 'NG_DEMO.gb'), 'utf8')]);
  for (const c of cases) await prepareCase(c, getRef);
  const by = id => cases.find(c => c.id === id);
  markDuplicates(cases);
  assert.equal(cases.at(-1).excluded, 'doublon de la ligne 2');
  assert.match(by('CC305-01').excluded, /réarrangement/);
  assert.match(by('CC306-01').excluded, /réarrangement/);
  assert.match(by('CC307-01').error, /dépasse la fin/);
  assert.match(by('CC308-01').error, /distinguer/);
  assert.match(by('CC309-01').error, /aucun fichier/);
  assert.equal(cases.filter(c => c.error || c.excluded).length, 8);

  const memory = new Map(), journal = { get: async k => memory.get(k), put: async (k, v) => { memory.set(k, JSON.parse(JSON.stringify(v))); } };
  // Interruption après 5 cas, puis reprise : mêmes résultats qu'une analyse d'une traite.
  let seen = 0;
  const partial = await evaluateLot(cases, { journal, stopped: () => seen++ === 5 });
  assert.deepEqual([partial.results.length, memory.size], [5, 5]);
  const { results, resumed } = await evaluateLot(cases, { journal });
  assert.equal(resumed, 5);
  const plainResult = ({ case: _, ...r }) => JSON.parse(JSON.stringify(r));
  assert.deepEqual(results.slice(0, 5).map(plainResult), partial.results.map(plainResult));
  assert.ok(![...memory.values()].some(v => /AA10|BB20|CC30|\.ab1/.test(JSON.stringify(v))), 'ni numéro ni nom de fichier mémorisés');
  // Comparaison avec d'autres fichiers : contenu identique reconnu, contenu différent sous le même nom signalé.
  const [f1, f2] = by('CC302-01').reads, other = by('AA101-01-001').reads[0];
  const report = (await compareFiles(by('CC302-01'), [f1, { ...other, name: f2.name }])).join('\n');
  assert.match(report, /choisi 1 \(contenu identique à évaluation 1\) : absent/);
  assert.match(report, /choisi 2 \(même nom .*contenu différent\)/);
  assert.doesNotMatch(report, /ab1|CC302|AA101/);
  // Dossier partagé déconnecté : signalé, non mémorisé.
  const lost = { ...cases[0], reads: [{ name: 'X.ab1', arrayBuffer: async () => { throw new Error('perdu'); } }] };
  await evaluateLot([lost], { journal });
  assert.match(lost.error, /inaccessible/);
  assert.equal(memory.size, results.length);
  const r = id => results.find(x => x.id === id);
  assert.equal(results.length, cases.length - 8);
  for (const x of results.filter(x => /^AA/.test(x.id))) assert.deepEqual([x.targeted, x.blind], ['VP', 'confirmé'], `${x.id} ${x.mutation} ${x.called} ${x.reason}`);
  for (const x of results.filter(x => /^BB/.test(x.id))) assert.equal(x.targeted, 'VN', x.id);
  assert.equal(r('BB208-01').blind, 'autre appel');
  assert.deepEqual([r('CC301-01').targeted, r('CC301-01').blind], ['VP', 'à confirmer']);
  assert.deepEqual([r('CC302-01').targeted, r('CC302-01').blind], ['FN', 'manqué']);
  assert.deepEqual([r('CC303-01').targeted, r('CC303-01').blind], ['NC', 'NC']);
  assert.deepEqual([r('CC310-01').targeted, r('CC310-01').blind], [null, 'sans appel']);
  assert.deepEqual(results.filter(x => conflicts(x).length).map(x => [x.id, conflicts(x)]), [['CC311-01', ['+']]]);
  const s = targetedScore(results);
  assert.deepEqual([s.vp, s.fn, s.vn, s.fp, s.ncPos], [16, 1, 8, 0, 1]);
  assert.deepEqual([blindScore(results).detection.k, blindScore(results).detection.n], [16, 17]);
  assert.ok(results.every(x => x.decoys.every(d => d.outcome !== 'trouvé')));
});
