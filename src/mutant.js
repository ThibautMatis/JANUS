// Repérage de l'altération sur l'allèle muté d'une lecture (cadre rouge des captures du rapport).
import { alignStrings } from './align.js';

const FLANK = 60; // bases de référence prises de part et d'autre du variant

/**
 * Bases de la lecture qui portent l'altération du variant normalisé `v`, sur la ou les lignes d'allèle mutées.
 * Après un indel hétérozygote, l'allèle muté est décalé par rapport à la ligne Génome : la base altérée n'est
 * pas sous la position de référence. On aligne donc chaque allèle séparé sur la séquence mutée attendue.
 *
 * Retourne { rows, from, to, junction } ou null si l'altération n'est pas localisable :
 *  - rows : lignes d'allèle concernées ([2] chez un hétérozygote, [1, 2] chez un homozygote) ;
 *  - from, to : indices de bases de la lecture (bornes incluses, sens de lecture) ;
 *  - junction : délétion sans base insérée ; from et to sont les deux bases qui encadrent la jonction.
 */
export function mutantBox(result, v) {
  const seq = result.refSeq, cols = result.cols.filter(c => c.q !== null);
  const lo = Math.max(0, v.pos - FLANK), end = v.pos + v.del.length;
  const wild = seq.slice(lo, end + FLANK);
  const mutant = seq.slice(lo, v.pos) + v.ins + seq.slice(end, end + FLANK);
  const junction = !v.ins.length;
  const first = v.pos - lo - (junction ? 1 : 0), last = junction ? first + 1 : first + v.ins.length - 1;

  const found = [];
  for (const row of [1, 2]) {
    const allele = cols.map(c => c[`a${row}`]).join('');
    const aln = alignStrings(allele, mutant);
    // Cet allèle ne porte le variant que s'il ressemble plus à la séquence mutée qu'à la référence.
    if (aln.score <= alignStrings(allele, wild).score) continue;
    const at = new Map(aln.ops.filter(o => o.op === 'M').map(o => [o.t, o.q]));
    const a = at.get(first), b = at.get(last);
    if (a === undefined || b === undefined || b - a !== last - first) continue;
    const ks = [result.profile[cols[a].q].index, result.profile[cols[b].q].index];
    found.push({ row, from: Math.min(...ks), to: Math.max(...ks) });
  }
  if (!found.length) return null;
  const { from, to } = found.at(-1);
  return { rows: found.filter(f => f.from === from && f.to === to).map(f => f.row), from, to, junction };
}
