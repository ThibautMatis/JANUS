// Cadre rouge du rapport : l'altération est repérée sur l'allèle muté, sur les deux brins.
import test from 'node:test';
import assert from 'node:assert/strict';
import { analyzeRead, mergeCalls } from '../src/decompose.js';
import { mutantBox } from '../src/mutant.js';
import { parseVariantC } from '../src/hgvs.js';
import { buildReference } from '../src/reference.js';
import { revcomp } from '../src/sequence.js';
import { simulate, rng, randomSeq } from './synth.js';

// Contexte de BRCA1 c.5266dup (…AATCCCCAGGACAGAAAGG…) placé dans un amplicon aléatoire.
const base = randomSeq(6000, rng(2024));
const SEQ = base.slice(0, 2300) + 'AAAGCGAGCAAGAGAATCCCCAGGACAGAAAGGTAAAGCTCC' + base.slice(2342);
const REF = buildReference({ accession: 'NG_TEST.1', seq: SEQ, transcript: { id: 'NM_TEST.1', strand: '+', exons: [[201, 400], [1001, 1300], [2001, 2600], [3001, 3800]] }, cds: { cdsStart: 50, cdsEnd: 1200 } });
const LAST_C = SEQ.indexOf('AATCCCCAGG') + 7; // 1-based : dernier C de la série

/** Bases encadrées sur l'allèle muté, dans le sens du gène, avec leurs voisines : « ATC[C]AGG ». */
function boxed(result, v) {
  const box = mutantBox(result, v);
  if (!box) return null;
  const cols = result.cols.filter(c => c.q !== null), idx = c => result.profile[c.q].index;
  const hit = cols.map((c, i) => [idx(c), i]).filter(([k]) => k >= box.from && k <= box.to).map(([, i]) => i);
  const s = (a, b) => cols.slice(a, b).map(c => c[`a${box.rows.at(-1)}`]).join('');
  return { rows: box.rows, junction: box.junction, text: `${s(hit[0] - 5, hit[0])}[${s(hit[0], hit.at(-1) + 1)}]${s(hit.at(-1) + 1, hit.at(-1) + 6)}` };
}

function run(g, del, ins, fraction = 0.5) {
  const wt = SEQ.slice(1849, 2650), i = g - 1850, mut = wt.slice(0, i) + ins + wt.slice(i + del);
  const F = simulate([wt.slice(20), mut.slice(20)], [1 - fraction, fraction], { seed: 3, length: 700 });
  const R = simulate([revcomp(wt).slice(20), revcomp(mut).slice(20)], [1 - fraction, fraction], { seed: 103, length: 700 });
  F.name = 'F'; R.name = 'R';
  const results = [F, R].map(r => analyzeRead(r, REF));
  const merged = mergeCalls(results);
  assert.equal(merged.length, 1, merged.map(m => m.names.c).join(' '));
  assert.deepEqual(results.map(r => r.strand), ['+', '-']);
  // Séquence mutée attendue autour de l'altération (variant normalisé en 3′).
  const v = merged[0], up = SEQ.slice(0, v.pos), down = SEQ.slice(v.pos + v.del.length);
  const expected = v.ins ? `${up.slice(-5)}[${v.ins}]${down.slice(0, 5)}` : `${up.slice(-6, -1)}[${up.at(-1)}${down[0]}]${down.slice(1, 6)}`;
  return { v, results, expected };
}

const cases = [
  ['duplication (BRCA1 c.5266dup)', LAST_C + 1, 0, 'C', 'dup'],
  ['délétion d’une base', LAST_C, 1, '', 'del'],
  ['délétion de 12 bases', 2350, 12, '', 'del'],
  ['substitution', LAST_C + 1, 1, 'T', 'snv'],
  ['insertion', LAST_C + 3, 0, 'TTCT', 'ins'],
  ['délétion-insertion', 2350, 9, 'TCT', 'delins'],
];
for (const [name, g, del, ins, type] of cases) {
  for (const [zygosity, fraction, rows] of [['hétérozygote', 0.5, [2]], ['homozygote', 1, [1, 2]]]) {
    // Homozygote, cette délétion-insertion est décrite par deux variants : hors du sujet de ce test.
    if (type === 'delins' && fraction === 1) continue;
    test(`cadre sur l'allèle muté : ${name}, ${zygosity}`, () => {
      const { v, results, expected } = run(g, del, ins, fraction);
      if (type !== 'delins' && type !== 'ins') assert.equal(v.type, type);
      for (const r of results) assert.deepEqual(boxed(r, v), { rows, junction: !v.ins, text: expected }, `${r.name} ${v.names.c}`);
    });
  }
}

test('cadre : aucun allèle muté quand la lecture ne porte pas le variant', () => {
  const { results } = run(LAST_C + 1, 0, 'C');
  const { variant } = parseVariantC(`c.${REF.mapper.c(2200)}del`, REF);
  for (const r of results) assert.equal(mutantBox(r, variant), null);
});
