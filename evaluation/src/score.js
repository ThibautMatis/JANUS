// Indicateurs de l'évaluation, à partir du verdict de chaque cas.

import { appLogic } from './app-logic.gen.js';

const { READ_VERDICT } = appLogic({});

/** Intervalle de confiance à 95 % d'une proportion (méthode de Wilson). */
export function wilson(k, n) {
  if (!n) return null;
  const z = 1.959964, p = k / n, d = 1 + z * z / n;
  const mid = (p + z * z / (2 * n)) / d, half = z * Math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d;
  return { k, n, p, lo: k === 0 ? 0 : mid - half, hi: k === n ? 1 : mid + half };
}

const count = (list, test) => list.filter(test).length;

/** Recherche ciblée : le verdict affiché par JANUS quand la mutation est saisie. */
export function targetedScore(results) {
  const n = v => count(results, r => r.targeted === v);
  const [vp, fn, vn, fp] = ['VP', 'FN', 'VN', 'FP'].map(n);
  const ncPos = count(results, r => r.targeted === 'NC' && r.expected === 'présent');
  const ncNeg = count(results, r => r.targeted === 'NC' && r.expected === 'absent');
  return { vp, fn, vn, fp, ncPos, ncNeg,
    sensitivity: wilson(vp, vp + fn), specificity: wilson(vn, vn + fp),
    // Lecture la plus sévère : tout cas porteur non conclu compte comme un échec.
    sensitivityAll: wilson(vp, vp + fn + ncPos),
    inconclusive: wilson(ncPos + ncNeg, vp + fn + vn + fp + ncPos + ncNeg) };
}

/** Sans indication : ce que JANUS trouve et nomme quand aucune mutation n'est saisie. */
export function blindScore(results) {
  const n = v => count(results, r => r.blind === v);
  const s = { confirmed: n('confirmé'), single: n('à confirmer'), renamed: n('autre nom'), missed: n('manqué'),
    clean: n('sans appel'), extra: n('appel en trop'), other: n('autre appel'),
    ncPos: count(results, r => r.blind === 'NC' && r.expected === 'présent'), ncNeg: count(results, r => r.blind === 'NC' && r.expected !== 'présent') };
  const readable = s.confirmed + s.single + s.renamed + s.missed;
  return { ...s, detection: wilson(s.confirmed + s.single, readable), confirmedRate: wilson(s.confirmed, readable), clean95: wilson(s.clean, s.clean + s.extra + s.other) };
}

export const TYPES = [
  ['Substitution', r => r.type === 'snv'],
  ['Délétion de 1 à 2 nt', r => r.type === 'del' && r.size <= 2],
  ['Délétion de 3 à 20 nt', r => r.type === 'del' && r.size > 2 && r.size <= 20],
  ['Délétion de plus de 20 nt', r => r.type === 'del' && r.size > 20],
  ['Duplication', r => r.type === 'dup'],
  ['Insertion', r => r.type === 'ins'],
  ['Délétion-insertion', r => r.type === 'delins'],
];

/** Mêmes indicateurs par type de variant (cas porteurs seulement). */
export function byType(results) {
  const carriers = results.filter(r => r.expected === 'présent');
  return TYPES.map(([label, test]) => { const list = carriers.filter(test); return { label, n: list.length, targeted: targetedScore(list), blind: blindScore(list) }; }).filter(x => x.n);
}

/** Contrôles croisés : mutations des autres cas, recherchées là où elles ne sont pas attendues. */
export function decoyScore(results) {
  const all = results.flatMap(r => r.decoys);
  const [absent, found, nc] = ['absent', 'trouvé', 'non concluant'].map(o => count(all, d => d.outcome === o));
  return { absent, found, nc, total: all.length };
}

/** Appels non attendus, regroupés : un variant revu chez plusieurs cas est souvent un polymorphisme. */
export function extraCalls(results) {
  const groups = new Map();
  for (const r of results) for (const x of r.extras) {
    const key = `${r.gene} ${x.name}`;
    if (!groups.has(key)) groups.set(key, { gene: r.gene, name: x.name, cases: [] });
    groups.get(key).cases.push({ id: r.id, line: r.line, status: x.status, genotype: x.genotype });
  }
  return [...groups.values()].sort((a, b) => b.cases.length - a.cases.length);
}

export const isDiscordant = r => ['FN', 'FP', 'NC'].includes(r.targeted) || ['autre nom', 'manqué', 'appel en trop', 'NC'].includes(r.blind);

/**
 * Brins dont deux lectures se contredisent sur la mutation recherchée : vue sur l'une, absente de l'autre alors
 * que la position y est lue. JANUS les réunit, comme si on les lui donnait ensemble : son verdict est gardé, mais
 * une lecture peut venir d'un autre prélèvement ou d'une PCR ratée.
 */
export function conflicts(r) {
  const seen = [READ_VERDICT.direct, READ_VERDICT.modèle];
  return ['+', '-'].filter(strand => {
    const list = r.reads.filter(x => x.strand === strand).map(x => x.evidence);
    return list.some(e => seen.includes(e)) && list.includes(READ_VERDICT.absent);
  });
}
