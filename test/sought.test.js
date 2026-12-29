// Variant recherché non trouvé : l'absence n'est affirmée que si la position a été lue.
import test from 'node:test';
import assert from 'node:assert/strict';
import { analyzeRead } from '../src/decompose.js';
import { manualCall, readEvidence, soughtOutcome } from '../src/sought.js';
import { buildReference } from '../src/reference.js';
import { variantKey } from '../src/hgvs.js';
import { revcomp } from '../src/sequence.js';
import { simulate, rng, randomSeq } from './synth.js';

const SEQ = randomSeq(6000, rng(2024));
const REF = buildReference({ accession: 'NG_TEST.1', seq: SEQ, transcript: { id: 'NM_TEST.1', strand: '+', exons: [[201, 400], [2001, 2600]] }, cds: { cdsStart: 50, cdsEnd: 700 } });
const wt = SEQ.slice(1849, 2650);
const read = (alleles, reverse, extra = {}) => {
  const seqs = alleles.map(a => (reverse ? revcomp(a) : a).slice(20));
  const r = simulate(seqs, seqs.map(() => 1 / seqs.length), { seed: reverse ? 22 : 21, length: 700, ...extra });
  r.name = reverse ? 'R' : 'F';
  return r;
};
const F = analyzeRead(read([wt], false), REF), R = analyzeRead(read([wt], true), REF);
/** Variants à la position génomique g (1-based). */
const snv = g => ({ type: 'snv', pos: g - 1, del: SEQ[g - 1], ins: SEQ[g - 1] === 'A' ? 'G' : 'A' });
const del = g => ({ type: 'del', pos: g - 1, del: SEQ[g - 1], ins: '' });
const dup = g => ({ type: 'dup', pos: g, del: '', ins: SEQ[g - 1] });
const judge = (v, reads) => {
  v.key = variantKey(v);
  const evidence = reads.map(r => ({ strand: r.strand, evidence: readEvidence(r, v, SEQ) }));
  return { ...soughtOutcome({ reads: evidence }), evidence: evidence.map(x => x.evidence) };
};

test('position lue sur les deux brins : absence', () => {
  for (const make of [snv, del, dup]) {
    const o = judge(make(2250), [F, R]);
    assert.deepEqual([o.outcome, o.singleStrand, ...o.evidence], ['absent', false, 'absent', 'absent'], make.name);
  }
});

test('position hors des lectures, avant ou après : non concluant', () => {
  const lo = Math.min(F.refStart, R.refStart), hi = Math.max(F.refEnd, R.refEnd);
  for (const g of [300, lo - 30, lo - 1, hi + 2, hi + 30, 4000]) {
    for (const make of [snv, del, dup]) {
      const o = judge(make(g), [F, R]);
      assert.equal(o.outcome, 'non concluant', `${make.name} g.${g} ${o.evidence}`);
      assert.match(o.reason, /non couverte/);
    }
  }
});

test('position lue par une seule lecture : absence signalée sur un seul brin', () => {
  const g = F.refStart + 10; // couverte par F seule
  assert.ok(g < R.refStart, 'position attendue hors de la lecture Reverse');
  const o = judge(snv(g), [F, R]);
  assert.deepEqual([o.outcome, o.singleStrand, ...o.evidence], ['absent', true, 'absent', 'non couverte']);
  assert.equal(judge(snv(2250), [F]).singleStrand, true);
});

test('position à l’extrémité d’une lecture : non concluant', () => {
  assert.deepEqual(judge(snv(F.refStart + 2), [F]).evidence, ['extrémité']);
  assert.equal(judge(del(F.refEnd - 10), [F]).outcome, 'non concluant'); // décalage trop court pour être vu
  assert.equal(judge(del(R.refStart + 10), [R]).outcome, 'non concluant');
});

test('zone localement illisible : non concluant à cet endroit seulement', () => {
  const noisy = read([wt], false), rand = rng(5);
  const [a, b] = [330, 390].map(i => noisy.positions[i]);
  for (const base of 'ACGT') for (let x = a; x < b; x++) noisy.traces[base][x] = 500 + Math.round(200 * rand());
  const r = analyzeRead(noisy, REF);
  assert.notEqual(r.quality.verdict, 'illisible');
  const o = judge(snv(r.refStart + 360), [r]);
  assert.equal(o.outcome, 'non concluant', String(o.evidence));
  assert.equal(judge(snv(r.refStart + 150), [r]).outcome, 'absent');
});

test('signal compatible, indel voisin, aucune lecture : non concluant', () => {
  assert.equal(soughtOutcome({ reads: [{ strand: '+', evidence: 'absent' }, { strand: '-', evidence: 'signal' }] }).outcome, 'non concluant');
  assert.equal(soughtOutcome({ near: {}, reads: [{ strand: '+', evidence: 'absent' }] }).outcome, 'non concluant');
  assert.match(soughtOutcome({ reads: [] }).reason, /aucune lecture exploitable/);
  assert.equal(soughtOutcome({ found: {}, reads: [] }).outcome, 'trouvé');
});

test('validation manuelle : seulement un signal compatible, lecture par lecture', () => {
  const v = snv(2250); v.key = variantKey(v);
  const reads = [{ result: F, strand: '+', evidence: 'signal', center: 380 }, { result: R, strand: '-', evidence: 'absent', center: 300 }];
  const one = manualCall(v, reads, new Set([F]));
  assert.equal(one.status, 'validé manuellement (Forward)');
  assert.deepEqual([one.manual, one.reads.length, one.reads[0].readBase, one.absentOn, one.missing], [true, 1, 381, 'Reverse', ['R']]);
  assert.equal(manualCall(v, reads, new Set([R])), null); // aucun signal : rien à valider
  assert.equal(manualCall(v, reads, new Set()), null);
  const both = manualCall(v, reads.map(x => ({ ...x, evidence: 'signal' })), new Set([F, R]));
  assert.deepEqual([both.status, both.absentOn, both.strands.size], ['validé manuellement (Forward et Reverse)', '', 2]);
});
