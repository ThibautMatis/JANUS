// Variant recherché : ce que chaque lecture permet d'affirmer à sa position, et bilan.
// Ne pas voir un variant ne prouve son absence que si sa position a été lue correctement.

import { modelSupport } from './decompose.js';

const median = a => a.slice().sort((x, y) => x - y)[Math.floor(a.length / 2)];

/** Bases de la référence touchées par le variant (0-based, borne haute exclue) ; point d'insertion compris. */
function span(v) {
  return { from: v.type === 'dup' ? v.pos - v.ins.length : v.pos, to: v.pos + Math.max(1, v.del.length) };
}

/**
 * La lecture permet-elle de juger cette position ? null si oui, sinon la raison :
 *  - 'non couverte'   : position hors de la partie alignée de la lecture ;
 *  - 'extrémité'      : trop près d'un bout (5 bases ; 20 bases en aval pour un indel, qui ne se voit
 *                       que par le décalage qui le suit dans le sens de lecture) ;
 *  - 'zone illisible' : signal local noyé dans le bruit, au même seuil que pour une lecture entière.
 */
export function unreadableReason(r, v) {
  const { from, to } = span(v);
  const start = r.refStart - 1, end = r.refEnd; // 0-based, borne haute exclue
  if (from < start || to > end) return 'non couverte';
  const indel = v.type !== 'snv';
  const left = indel && r.strand === '-' ? 20 : 5, right = indel && r.strand === '+' ? 20 : 5;
  if (from < start + left || to > end - right) return 'extrémité';
  // Dix bases de part et d'autre de chaque borne : les colonnes sans base lue ne comptent pas comme lues.
  for (const at of [from, to - 1]) {
    const near = r.cols.filter(c => c.t !== null && Math.abs(r.winStart + c.t - at) <= 10);
    const read = near.filter(c => c.q !== null).map(c => r.profile[c.q].h.slice().sort((a, b) => b - a));
    if (read.length < near.length / 2) return 'non couverte';
    if (median(read.map(h => h[0])) < 3 * median(read.map(h => h[2]))) return 'zone illisible';
  }
  return null;
}

/** Ce que dit une lecture : 'direct' ou 'modèle' (variant vu), 'signal' (compatible, non appelé), 'absent', ou une raison ci-dessus. */
export function readEvidence(r, v, seq, called = null) {
  if (called) return called;
  const reason = unreadableReason(r, v);
  if (reason) return reason;
  const gain = modelSupport(r, v, seq);
  if (gain === null) return 'extrémité';
  return gain >= (v.type === 'snv' ? 2 : 20) ? 'signal' : 'absent';
}

/**
 * Bilan : { outcome: 'trouvé' | 'absent' | 'non concluant', reason, singleStrand }.
 * `reads` : [{ strand, evidence }] des lectures exploitables ; `near` : indel de même taille appelé à côté.
 */
export function soughtOutcome({ found = null, near = null, reads = [] }) {
  if (found) return { outcome: 'trouvé' };
  if (near) return { outcome: 'non concluant', reason: 'un indel de même taille est appelé à proximité, à vérifier' };
  if (reads.some(x => x.evidence === 'signal')) return { outcome: 'non concluant', reason: 'signal compatible avec le variant, à vérifier sur le chromatogramme' };
  const absent = reads.filter(x => x.evidence === 'absent');
  if (absent.length) return { outcome: 'absent', singleStrand: new Set(absent.map(x => x.strand)).size < 2 };
  if (!reads.length) return { outcome: 'non concluant', reason: 'aucune lecture exploitable' };
  return { outcome: 'non concluant', reason: reads.every(x => x.evidence === 'non couverte') ? 'position non couverte par les lectures' : 'position non lisible sur les lectures' };
}

/**
 * Variant recherché validé à l'œil : sur les lectures `validated`, le signal est compatible mais JANUS ne
 * l'a pas appelé. Même forme qu'un variant appelé, avec `manual: true` ; génotype et fraction ne sont pas
 * mesurés. `reads` : [{ result, strand, evidence, center }] de toutes les lectures exploitables. Null si
 * aucune lecture ne peut être validée : seul un signal compatible peut l'être.
 */
export function manualCall(v, reads, validated) {
  const yes = reads.filter(x => x.evidence === 'signal' && x.center !== null && validated.has(x.result));
  if (!yes.length) return null;
  return {
    ...v, manual: true, genotype: 'non déterminé',
    status: `validé manuellement (${strandNames(yes)})`,
    reads: yes.map(x => ({ name: x.result.name, strand: x.strand, result: x.result, readBase: x.center + 1, genotype: null, alleleFraction: null, evidence: 'signal compatible, validé manuellement', flags: [] })),
    strands: new Set(yes.map(x => x.strand)), supportedBy: [],
    missing: reads.filter(x => x.evidence === 'absent').map(x => x.result.name),
    absentOn: strandNames(reads.filter(x => x.evidence === 'absent')),
  };
}
const strandNames = reads => [['+', 'Forward'], ['-', 'Reverse']].filter(([s]) => reads.some(x => x.strand === s)).map(([, n]) => n).join(' et ');
