import test from 'node:test';
import assert from 'node:assert/strict';
import { parseABIF } from '../src/abif.js';
import { normalize, transcriptMapper, describe } from '../src/hgvs.js';
import { parseGenBank, listTranscripts, cdsOfTranscript, parseLocation, buildReference, preferredTranscript } from '../src/reference.js';
import { alignStrings } from '../src/align.js';
import { simulate, writeABIF, rng, randomSeq } from './synth.js';

test('ABIF : écriture puis lecture', () => {
  const read = simulate([randomSeq(120, rng(3))], [1]);
  const parsed = parseABIF(writeABIF(read));
  assert.equal(parsed.bases, read.bases);
  assert.deepEqual(parsed.positions, read.positions);
  assert.deepEqual(Array.from(parsed.traces.T), Array.from(read.traces.T));
  assert.equal(parsed.sample, 'synthetique');
});

test('ABIF : fichier invalide refusé', () => {
  assert.throws(() => parseABIF(new ArrayBuffer(10)), /tronqué/);
  assert.throws(() => parseABIF(new TextEncoder().encode('X'.repeat(200)).buffer), /Signature/);
});

test('normalisation : décalage 3′ et duplication', () => {
  const seq = 'GGCAAAATG';
  // Insertion d'un A n'importe où dans le bloc AAAA → duplication du dernier A.
  assert.deepEqual(normalize(seq, { pos: 3, del: '', ins: 'A' }), { pos: 7, del: '', ins: 'A', type: 'dup' });
  // Délétion d'un A → dernier A du bloc.
  assert.equal(normalize(seq, { pos: 3, del: 'A', ins: '' }).pos, 6);
  // Délétion de CA dans CACACA → décalée au bout.
  const v = normalize('TCACACAG', { pos: 1, del: 'CA', ins: '' });
  assert.equal(v.pos, 5); assert.equal(v.del, 'CA');
  assert.equal(normalize(seq, { pos: 2, del: 'C', ins: 'T' }).type, 'snv');
});

test('coordonnées c. : exons, introns, UTR', () => {
  const m = transcriptMapper({ exons: [[101, 200], [301, 400], [501, 600]], cdsStart: 51, cdsEnd: 250 });
  assert.equal(m.c(151), '1');
  assert.equal(m.c(150), '-1');
  assert.equal(m.c(200), '50');
  assert.equal(m.c(201), '50+1');
  assert.equal(m.c(300), '51-1');
  assert.equal(m.c(250), '50+50');  // milieu de l'intron (100 nt) → rattaché à l'amont
  assert.equal(m.c(251), '51-50');
  assert.equal(m.c(550), '200');
  assert.equal(m.c(551), '*1');
  assert.equal(m.c(90), '-61');
  assert.equal(describe({ pos: 152, del: '', ins: 'G', type: 'dup' }, m.c), '2dup');
  assert.equal(describe({ pos: 160, del: 'AC', ins: '', type: 'del' }, m.c), '11_12del');
  assert.equal(describe({ pos: 160, del: '', ins: 'TT', type: 'ins' }, m.c), '10_11insTT');
});

test('GenBank : localisations et transcrits', () => {
  assert.deepEqual(parseLocation('join(10..20,<30..>40)').intervals, [[10, 20], [30, 40]]);
  assert.equal(parseLocation('complement(join(1..5,8..9))').complement, true);
  const gb = `LOCUS       NG_TEST.1               60 bp    DNA     linear   PRI 01-JAN-2020
DEFINITION  Test gene (TEST), RefSeqGene on chromosome 1.
ACCESSION   NG_TEST
VERSION     NG_TEST.1
FEATURES             Location/Qualifiers
     source          1..60
                     /organism="Homo sapiens"
     mRNA            join(5..20,
                     31..50)
                     /gene="TEST"
                     /product="test protein, transcript
                     variant 1"
                     /transcript_id="NM_TEST.1"
     CDS             join(10..20,31..40)
                     /protein_id="NP_TEST.1"
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt
//
`;
  const [rec] = parseGenBank(gb);
  assert.equal(rec.accession, 'NG_TEST.1');
  assert.equal(rec.seq.length, 60);
  const [t] = listTranscripts(rec);
  assert.equal(t.id, 'NM_TEST.1');
  assert.deepEqual(t.exons, [[5, 20], [31, 50]]);
  assert.equal(t.product, 'test protein, transcript variant 1');
  assert.deepEqual(cdsOfTranscript({ features: [{ key: 'CDS', intervals: [[229, 10485]], complement: false }] }), { cdsStart: 229, cdsEnd: 10485, proteinId: '' });
});

test('alignement : gap affine', () => {
  const a = alignStrings('ACGTACGTTTTGCATGCA', 'ACGTACGTTTGCATGCA');
  assert.equal(a.ops.filter(o => o.op === 'I').length, 1);
});

test('CDS déduit des annotations génomiques', async () => {
  const { cdsFromGenomic } = await import('../src/reference.js');
  const record = { features: [{ key: 'CDS', complement: false, intervals: [[10, 20], [31, 40]], qualifiers: {} }] };
  // Transcrit : exons 5–20 et 31–50 → CDS de la position 6 à 26 du transcrit.
  assert.deepEqual(cdsFromGenomic(record, { exons: [[5, 20], [31, 50]], strand: '+' }), { cdsStart: 6, cdsEnd: 26, proteinId: '' });
  assert.equal(cdsFromGenomic(record, { exons: [[5, 22], [31, 50]], strand: '+' }), null);
});

test('localisation exon / intron', async () => {
  const { variantLocation } = await import('../src/hgvs.js');
  const m = transcriptMapper({ exons: [[101, 200], [301, 400], [501, 600]], cdsStart: 51, cdsEnd: 250 });
  assert.equal(variantLocation({ pos: 150, del: 'A', ins: 'G' }, m), 'exon 1');
  assert.equal(variantLocation({ pos: 249, del: 'A', ins: 'G' }, m), 'intron 1');
  assert.equal(variantLocation({ pos: 520, del: '', ins: 'T' }, m), 'exon 3');
  // Délétion de l'intron 1 jusque dans l'exon 2 (type MSH2 c.212-25_239del).
  assert.equal(variantLocation({ pos: 280, del: 'A'.repeat(40), ins: '' }, m), 'intron 1 – exon 2');
  assert.equal(variantLocation({ pos: 50, del: 'A', ins: 'G' }, m), 'en amont du gène');
  assert.equal(variantLocation({ pos: 450, del: 'A', ins: 'G' }, null), null);
});

test('lecture d’une description c. tapée par l’utilisateur', async () => {
  const { parseVariantC, transcriptMapper: tm, describe: d } = await import('../src/hgvs.js');
  // Exons g.101–200 et g.301–400 ; CDS à partir du nt 51 du transcrit (c.1 = g.151).
  const seq = 'A'.repeat(100) + 'ACGTACGTAC'.repeat(10) + 'T'.repeat(100) + 'GGCCAATTGG'.repeat(10) + 'C'.repeat(100);
  const ref = { seq, mapper: tm({ exons: [[101, 200], [301, 400]], cdsStart: 51, cdsEnd: 150 }), accession: 'NG_X.1' };
  const name = t => { const { variant } = parseVariantC(t, ref); return d(variant, ref.mapper.c); };
  for (const g of [151, 150, 200, 201, 300, 260, 400, 401]) assert.equal(ref.mapper.g(ref.mapper.c(g)), g);
  assert.equal(name(`c.1${seq[150]}>T`), `1${seq[150]}>T`);
  assert.equal(name('NM_X.1:c.2_3del'), '2_3del');
  assert.equal(ref.mapper.g('50+3'), 203);
  assert.equal(name('c.50+3del'), '51-1del'); // dans un bloc de T : décalée au plus 3′ (règle HGVS)
  assert.equal(parseVariantC('c.3dup', ref).variant.type, 'dup');
  assert.equal(parseVariantC('c.5_6insGG', ref).variant.ins.length, 2);
  assert.throws(() => parseVariantC(`c.1${seq[150] === 'A' ? 'C' : 'A'}>T`, ref), /la référence porte/);
  assert.throws(() => parseVariantC('p.Arg12Ter', ref), /position c./);
  assert.throws(() => parseVariantC('c.5xyz', ref), /type de variant/);
});

test('numérotation usuelle des exons de BRCA1 (pas d’exon 4)', async () => {
  const { variantLocation } = await import('../src/hgvs.js');
  const exons = [[11, 20], [31, 40], [51, 60], [71, 80], [91, 100]];
  const seq = 'A'.repeat(120);
  const brca1 = buildReference({ accession: 'NG_B.1', seq, transcript: { id: 'NM_007294.4', gene: 'BRCA1', strand: '+', exons }, cds: { cdsStart: 1, cdsEnd: 30 } });
  assert.match(brca1.exonNumbering, /pas d’exon 4/);
  // Rangs 1..5 → exons 1, 2, 3, 5, 6 ; l'intron entre les exons 3 et 5 est l'intron 3.
  assert.equal(variantLocation({ pos: 55, del: 'A', ins: 'G' }, brca1.mapper), 'exon 3');
  assert.equal(variantLocation({ pos: 75, del: 'A', ins: 'G' }, brca1.mapper), 'exon 5');
  assert.equal(variantLocation({ pos: 95, del: 'A', ins: 'G' }, brca1.mapper), 'exon 6');
  assert.equal(variantLocation({ pos: 65, del: 'A', ins: 'G' }, brca1.mapper), 'intron 3');
  assert.deepEqual(brca1.mapper.region(66), { kind: 'intron', n: 3, next: 5, rank: 3 });
  // Autre transcrit de BRCA1, ou autre gène : numérotation par rang.
  const other = buildReference({ accession: 'NG_B.1', seq, transcript: { id: 'NM_007300.4', gene: 'BRCA1', strand: '+', exons }, cds: { cdsStart: 1, cdsEnd: 30 } });
  assert.equal(other.exonNumbering, undefined);
  assert.equal(variantLocation({ pos: 75, del: 'A', ins: 'G' }, other.mapper), 'exon 4');
});

test('événements voisins équivalents à une seule délétion : réunis (type BRCA2 c.6405C>A + c.6407_6411del = c.6405_6409del)', async () => {
  const { _joinNeighbours } = await import('../src/decompose.js');
  const { buildReference } = await import('../src/reference.js');
  const { normalize, variantKey, hgvsNames } = await import('../src/hgvs.js');
  const seq = 'GGGCCCGAATTTAAATTATCAAATAACTTAAATGTTGAAGGTGGTTCGGGCCC';
  const ref = buildReference({ accession: 'NG_X.1', seq });
  const p = seq.indexOf('CTTAAATG');
  const read = { name: 'F' };
  const entry = raw => {
    const v = normalize(seq, raw);
    return { ...v, key: variantKey(v), names: hgvsNames(v, ref), reads: [{ name: 'F', strand: '+', genotype: 'hétérozygote', result: read, flags: [] }], supportedBy: [], strands: new Set(['+']) };
  };
  const a = entry({ pos: p, del: 'C', ins: 'A' }), b = entry({ pos: p + 2, del: seq.slice(p + 2, p + 7), ins: '' });
  const merged = new Map([[a.key, a], [b.key, b]]);
  _joinNeighbours(merged, ref);
  assert.deepEqual([...merged.values()].map(m => m.names.g.split(':')[1]), [`g.${p + 1}_${p + 5}del`]);
  // Un SNP en cis à 2 nt d'une délétion, sans écriture simple commune, reste séparé.
  const c = entry({ pos: p, del: 'C', ins: 'G' });
  const m2 = new Map([[c.key, c], [b.key, b]]);
  _joinNeighbours(m2, ref);
  assert.equal(m2.size, 2);
});

test('variant recherché « c.X_Ydelins » sans séquence insérée : message clair et étendue conservée', async () => {
  const { parseVariantC } = await import('../src/hgvs.js');
  const seq = 'A'.repeat(50) + 'ATGGCCAAACGGTGGTTCAGCCGAAAAAAGGGCTGTTAA' + 'A'.repeat(50);
  const ref = buildReference({ accession: 'NG_Q.1', seq, transcript: { id: 'NM_Q.1', strand: '+', exons: [[51, 89]] }, cds: { cdsStart: 1, cdsEnd: 39 } });
  let err = null;
  try { parseVariantC('c.4_9delins', ref); } catch (e) { err = e; }
  assert.ok(err && /séquence insérée manque/.test(err.message), err?.message);
  assert.deepEqual(err.span, { from: 54, to: 59 });
});

test('variant recherché : « c. » facultatif', async () => {
  const { parseVariantC } = await import('../src/hgvs.js');
  const seq = 'A'.repeat(50) + 'ATGGCCAAACGGTGGTTCAGCCGAAAAAAGGGCTGTTAA' + 'A'.repeat(50);
  const ref = buildReference({ accession: 'NG_Q.1', seq, transcript: { id: 'NM_Q.1', strand: '+', exons: [[51, 89]] }, cds: { cdsStart: 1, cdsEnd: 39 } });
  for (const [with_, without] of [['c.4_9del', '4_9del'], ['c.10C>T', '10C>T'], ['NM_Q.1:c.4_9del', 'NM_Q.1:c.4_9del']]) {
    assert.deepEqual(parseVariantC(without, ref).variant, parseVariantC(with_, ref).variant);
  }
});

test('transcrit par défaut : celui du gène chargé, pas d’un gène voisin décrit avant lui', () => {
  const t = (id, gene, note = '') => ({ id, gene, strand: '+', exons: [[1, 9]], note });
  const list = [t('NM_1.1', 'VOISIN', 'MANE Select'), t('NM_2.1', 'GENE1'), t('NM_3.1', 'GENE1', 'MANE Select')];
  const record = { definition: 'Homo sapiens gene one (GENE1), RefSeqGene on chromosome 1', comment: '' };
  assert.equal(preferredTranscript(record, list).id, 'NM_3.1');
  assert.equal(preferredTranscript(record, list.slice(0, 2)).id, 'NM_2.1');
  assert.equal(preferredTranscript(record, list, 'voisin').id, 'NM_1.1');
  assert.equal(preferredTranscript({ definition: '', comment: '' }, list.slice(0, 2)).id, 'NM_1.1', 'gène inconnu : premier transcrit');
});
