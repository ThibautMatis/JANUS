import test from 'node:test';
import assert from 'node:assert/strict';
import { conclusion, CLASSES } from '../src/report.js';

const ref = { accession: 'NG_007110.2', transcript: { id: 'NM_000251.2', gene: 'MSH2' }, mapper: { c: g => String(g - 100) } };
const results = [{ refStart: 150, refEnd: 400, quality: { verdict: 'bonne' } }, { refStart: 200, refEnd: 450, quality: { verdict: 'illisible' } }];
const del = {
  names: { c: 'NM_000251.2:c.212-25_239del', g: 'NG_007110.2:g.10253_10305del' },
  protein: { short: 'p.?' }, genotype: 'hétérozygote', status: 'confirmé F/R',
};

test('conclusion : variant classé', () => {
  assert.equal(conclusion([{ variant: del, classId: '5' }], ref, results),
    'Détection à l’état hétérozygote du variant pathogène NM_000251.2:c.212-25_239del p.? dans le gène MSH2 (classe 5).\nPatient porteur.');
  assert.match(conclusion([{ variant: del, classId: '3' }], ref, results), /variant de signification incertaine \(VUS\) .* \(classe 3\)\.\nPatient porteur\.$/);
  assert.equal(CLASSES.length, 5);
});

test('conclusion : à classer, non confirmé, plusieurs variants', () => {
  const snv = { names: { c: 'NM_000251.2:c.356T>G', g: 'NG_007110.2:g.10422T>G' }, protein: { short: 'p.(Leu119Trp)' }, genotype: 'hétérozygote', status: 'une seule lecture' };
  const text = conclusion([{ variant: del, classId: '' }, { variant: snv, classId: '1' }], ref, results);
  const [a, b, c] = text.split('\n');
  assert.equal(c, 'Patient porteur.');
  assert.match(a, /\[classification à préciser\]/);
  assert.match(b, /variant bénin NM_000251.2:c.356T>G p.\(Leu119Trp\) .* \(classe 1\)\. Variant non confirmé sur les deux brins/);
});

test('conclusion : aucun variant retenu', () => {
  // Seule la lecture exploitable compte pour la région analysée (g.150–400 → c.50_300).
  assert.equal(conclusion([], ref, results), 'Absence de variant détecté dans la région analysée du gène MSH2 (NM_000251.2, c.50_300).\nPatient non porteur.');
});

test('conclusion : variant recherché non retrouvé', () => {
  const sought = { names: { c: 'NM_000059.4:c.1813dup', g: 'NG_012772.3:g.1dup' }, protein: { short: 'p.(Ile605Asnfs*11)' } };
  const brca = { ...ref, transcript: { id: 'NM_000059.4', gene: 'BRCA2' } };
  assert.equal(conclusion([], brca, results, { variant: sought, outcome: 'absent' }),
    'Absence du variant NM_000059.4:c.1813dup p.(Ile605Asnfs*11) recherché dans le gène BRCA2.\nPatient non porteur.');
  const text = conclusion([{ variant: del, classId: '1' }], brca, results, { variant: sought, outcome: 'absent' }).split('\n');
  assert.equal(text.length, 3);
  assert.match(text[1], /^Détection .* bénin /);
  assert.equal(text[2], 'Patient porteur.');
});

test('conclusion : position recherchée non lue, jamais « Patient non porteur »', () => {
  const variant = { names: { c: 'NM_000251.2:c.900del', g: 'NG_007110.2:g.1000del' }, protein: { short: 'p.?' } };
  const sought = { variant, outcome: 'non concluant', reason: 'position non couverte par les lectures' };
  assert.equal(conclusion([], ref, results, sought),
    'Recherche non concluante du variant NM_000251.2:c.900del p.? dans le gène MSH2 : position non couverte par les lectures.\nStatut de portage non déterminé.');
  const text = conclusion([{ variant: del, classId: '5' }], ref, results, sought);
  assert.match(text, /^Recherche non concluante .*\nDétection .*\nPatient porteur\.$/);
});

test('conclusion : absence lue sur un seul brin signalée', () => {
  const variant = { names: { c: 'NM_000251.2:c.200del' }, protein: null };
  assert.equal(conclusion([], ref, results, { variant, outcome: 'absent', singleStrand: true }),
    'Absence du variant NM_000251.2:c.200del recherché dans le gène MSH2. Position lue sur un seul brin : à vérifier.\nPatient non porteur.');
});

test('conclusion : aucune lecture exploitable, ou lectures disjointes', () => {
  assert.equal(conclusion([], ref, results.slice(1)), 'Analyse non concluante du gène MSH2 : aucune lecture exploitable.\nStatut de portage non déterminé.');
  const apart = [{ refStart: 150, refEnd: 400, quality: { verdict: 'bonne' } }, { refStart: 600, refEnd: 800, quality: { verdict: 'bonne' } }];
  assert.match(conclusion([], ref, apart), /c\.50_300 et c\.500_700\)/);
});

test('conclusion : variant non confirmé sur les deux brins, ni retenu ni écarté : à confirmer', () => {
  const pending = [{ names: { c: 'NM_000251.2:c.200del' }, protein: { short: 'p.?' }, status: 'une seule lecture' }];
  assert.equal(conclusion([], ref, results, null, pending),
    'Variant NM_000251.2:c.200del p.? détecté dans le gène MSH2, non confirmé sur les deux brins : à confirmer.\nStatut de portage non déterminé.');
  assert.match(conclusion([], ref, results, null, []), /^Absence de variant détecté .*\nPatient non porteur\.$/); // écarté
  assert.match(conclusion([{ variant: del, classId: '5' }], ref, results, null, pending), /Patient porteur\.$/);
});

test('conclusion : variant validé manuellement, toujours signalé comme tel', () => {
  const v = { ...del, manual: true, genotype: 'non déterminé', status: 'validé manuellement (Reverse)', strands: new Set(['-']), absentOn: 'Forward' };
  const sought = { variant: v, outcome: 'trouvé' };
  assert.equal(conclusion([{ variant: v, classId: '5' }], ref, results, sought),
    'Détection du variant pathogène NM_000251.2:c.212-25_239del p.? dans le gène MSH2 (classe 5). Signal compatible non appelé par JANUS, validé manuellement (Reverse). Signal non retrouvé sur au moins une lecture Forward. Variant non confirmé sur les deux brins : à vérifier.\nPatient porteur.');
  const both = { ...v, status: 'validé manuellement (Forward et Reverse)', strands: new Set(['+', '-']), absentOn: '' };
  assert.match(conclusion([{ variant: both, classId: '5' }], ref, results, sought), /validé manuellement \(Forward et Reverse\)\.\nPatient porteur\.$/);
});
