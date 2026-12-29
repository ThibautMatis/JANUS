// Rapport : classification des variants retenus et conclusion rédigée automatiquement.

import { NAME } from './version.js';

/** Classes ACMG/AMP (Richards et al. 2015), numérotées comme en pratique française. */
export const CLASSES = [
  { id: '1', label: 'bénin', long: 'Bénin (classe 1)' },
  { id: '2', label: 'probablement bénin', long: 'Probablement bénin (classe 2)' },
  { id: '3', label: 'de signification incertaine (VUS)', long: 'Variant de signification incertaine – VUS (classe 3)' },
  { id: '4', label: 'probablement pathogène', long: 'Probablement pathogène (classe 4)' },
  { id: '5', label: 'pathogène', long: 'Pathogène (classe 5)' },
];
export const classOf = id => CLASSES.find(c => c.id === id) || null;

/** Symbole du gène de la référence. */
export const geneOf = ref => ref.transcript?.gene || ref.definition?.match(/\(([A-Za-z0-9-]+)\)/)?.[1] || ref.accession;

/** Région analysée (lectures exploitables), en c. si le transcrit est connu. */
export function analysedRegion(ref, results) {
  const usable = results.filter(r => r.quality?.verdict !== 'illisible');
  if (!usable.length) return null;
  // Lectures disjointes : l'intervalle qui les sépare n'a pas été lu, il ne fait pas partie de la région.
  const parts = [];
  for (const { refStart, refEnd } of usable.slice().sort((a, b) => a.refStart - b.refStart)) {
    const last = parts.at(-1);
    if (last && refStart <= last[1] + 1) last[1] = Math.max(last[1], refEnd); else parts.push([refStart, refEnd]);
  }
  return parts.map(([a, b]) => (ref.mapper ? `c.${ref.mapper.c(a)}_${ref.mapper.c(b)}` : `g.${a}_${b}`)).join(' et ');
}

const UNDETERMINED = 'Statut de portage non déterminé.';

/**
 * Conclusion : résultat de la recherche si le variant recherché n'est pas trouvé (`sought` : { variant,
 * outcome, reason, singleStrand }, voir sought.js), puis une phrase par variant retenu,
 * {variant, classId}, et enfin « Patient porteur. » ou « Patient non porteur. ».
 * On n'écrit « Patient non porteur. » que si la position recherchée a été lue. Sans variant recherché ni
 * retenu : absence de variant dans la région analysée, à condition qu'une lecture soit exploitable et
 * qu'aucun variant ne reste à confirmer (`pending` : détectés sur un seul brin, ni retenus ni écartés).
 */
export function conclusion(selected, ref, results, sought = null, pending = []) {
  const gene = geneOf(ref);
  const transcript = ref.transcript?.id;
  if (sought && sought.outcome !== 'trouvé') {
    const v = sought.variant, name = `${v.names.c || v.names.g}${v.protein?.short ? ` ${v.protein.short}` : ''}`;
    const absent = sought.outcome === 'absent';
    const line = absent
      ? `Absence du variant ${name} recherché dans le gène ${gene}.${sought.singleStrand ? ' Position lue sur un seul brin : à vérifier.' : ''}`
      : `Recherche non concluante du variant ${name} dans le gène ${gene} : ${sought.reason}.`;
    const found = selected.length ? conclusion(selected, ref, results).split('\n').slice(0, -1) : [];
    return [line, ...found, selected.length ? 'Patient porteur.' : absent ? 'Patient non porteur.' : UNDETERMINED].join('\n');
  }
  if (!selected.length) {
    const region = analysedRegion(ref, results);
    if (!region) return `Analyse non concluante du gène ${gene} : aucune lecture exploitable.\n${UNDETERMINED}`;
    if (pending.length) {
      const names = pending.map(v => `${v.names.c || v.names.g}${v.protein?.short ? ` ${v.protein.short}` : ''}`);
      return [...names.map(n => `Variant ${n} détecté dans le gène ${gene}, non confirmé sur les deux brins : à confirmer.`), UNDETERMINED].join('\n');
    }
    return `Absence de variant détecté dans la région analysée du gène ${gene}${transcript ? ` (${transcript}` : ''}${transcript ? ', ' : ' ('}${region}).\nPatient non porteur.`;
  }
  return selected.map(({ variant: v, classId }) => {
    const cls = classOf(classId);
    const name = v.names.c || v.names.g;
    const p = v.protein?.short ? ` ${v.protein.short}` : '';
    const state = v.genotype === 'homozygote' ? 'à l’état homozygote' : v.genotype === 'hétérozygote' ? 'à l’état hétérozygote' : '';
    // Validé à l'œil : la phrase dit que JANUS ne l'a pas appelé, sur quels brins, et ce qui reste à vérifier.
    const confirm = v.manual
      ? ` Signal compatible non appelé par ${NAME}, ${v.status}.${v.absentOn ? ` Signal non retrouvé sur au moins une lecture ${v.absentOn}.` : ''}${v.strands.size < 2 ? ' Variant non confirmé sur les deux brins : à vérifier.' : ''}`
      : v.status === 'confirmé F/R' ? '' : ' Variant non confirmé sur les deux brins : à vérifier.';
    return `Détection${state ? ` ${state}` : ''} du variant ${cls ? cls.label : '[classification à préciser]'} ${name}${p} dans le gène ${gene}${cls ? ` (classe ${cls.id})` : ''}.${confirm}`;
  }).join('\n') + '\nPatient porteur.';
}
