// Lot à évaluer : lignes du tableau → cas, puis association des fichiers .ab1 à chaque cas.

const plain = s => String(s ?? '').normalize('NFD').replace(/[\u0300-\u036f]/g, '').toLowerCase().trim();

// Ordre important : « autres variants » avant « variant », « fichiers » avant « sequence ».
const COLUMNS = [
  ['known', /autre|polymorphisme|connu/],
  ['files', /fichier|file|^ab1$/],
  ['expected', /attendu|statut|resultat|portage|porteur/],
  ['transcript', /transcri|^nm/],
  ['gene', /gene/],
  ['mutation', /mutation|varia|hgvs/],
  ['id', /identifiant|^id\b|echantillon|sample|patient|prelevement|sequence|abi|numero|^n°/],
];
const NONE = /^(negatif|negative|neg|aucune?|aucune? mutation|aucun variant|sans mutation|wt|normal|sauvage)$/;
const PRESENT = /^(detectee?|presente?|positif|positive|porteur|porteuse|oui|mutee?|heterozygote|homozygote|1|\+)$/;
const ABSENT = /^(non[ -]?detectee?|absente?|negatif|negative|neg|non[ -]?porteu(r|se)|non|non[ -]?mutee?|0)$/;
const UNTESTED = /^(non[ -]?testee?|non[ -]?faite?|nt|na)$/;
// Mots en majuscules qui ne sont pas des symboles de gène dans la colonne Mutation (GEC : préfixe du laboratoire).
const NOT_GENE = /^(GEC|DEL|DUP|INS|DELINS|EXONS?|EX\d*|IVS\d*|CNV|HET|HOM|VUS)$/i;

/** « MSH6 (NM_000179.2) » → gène et transcrit. */
export function cleanGene(text) {
  const transcript = text.match(/N[MR]_\d+(?:\.\d+)?/i)?.[0].toUpperCase() ?? '';
  return { gene: text.replace(/\(.*$|N[MR]_.*$/i, '').trim().toUpperCase(), transcript };
}

/**
 * Colonne Mutation → { text, gene, transcript, protein, outOfScope } : seule la description c. est gardée.
 * « GEC c.123dupA p.(Val42Glyfs*6) » → c.123dupA ; gene : autre gène cité devant la description.
 */
export function cleanMutation(raw) {
  const s = String(raw).trim();
  const at = s.search(/(?<![A-Za-z])c\./i);
  const before = at < 0 ? s : s.slice(0, at);
  const out = {
    text: at < 0 ? '' : s.slice(at).split(/\s+(?=\(?[pr]\.)|[\s;,]*\(?[pr]\./)[0].replace(/\s+/g, ''),
    gene: (before.match(/(?<![A-Za-z0-9_])[A-Z][A-Z0-9]{2,9}(?![A-Za-z0-9_])/g) || []).find(x => !NOT_GENE.test(x)) ?? '',
    transcript: before.match(/N[MR]_\d+(?:\.\d+)?/i)?.[0].toUpperCase() ?? '',
    protein: s.match(/p\.\(?([A-Z][a-z]{2}\d+)/)?.[1] ?? '',
    outOfScope: '',
  };
  if (/\bex(on)?s?\s*\d/i.test(before) || out.text.includes('?')) out.outOfScope = 'réarrangement d’exons ou bornes inconnues, non recherché par JANUS';
  else if (at < 0 && /^[-*]?\d/.test(s)) out.text = 'c.' + s.split(/\s/)[0]; // « 1813dup » : c. sous-entendu
  return out;
}

/** Descriptions c. différentes citées dans une cellule (« c.71T>A p.(Leu24*);GEC c.99del » → 2). */
export function countMutations(raw) {
  return new Set([...String(raw).matchAll(/(?<![A-Za-z])c\.\s*([^\s;,()]+)/gi)].map(m => m[1].replace(/p\.$/i, '').toLowerCase())).size;
}

/**
 * Cas du tableau : { line, id, gene, transcript, mutation, expected, known, files, error, excluded }.
 * expected : 'présent' (mutation à retrouver), 'absent' (mutation recherchée que le patient ne porte pas),
 * ou 'aucun' (aucun variant attendu). excluded : ligne valide mais hors du calcul (non testée, hors champ) ;
 * error : ligne à corriger.
 */
export function casesOf(rows) {
  const h = rows.findIndex(r => r.filter(Boolean).length > 1);
  if (h < 0) throw new Error('tableau vide');
  const col = {};
  rows[h].forEach((title, i) => {
    const key = COLUMNS.find(([k, re]) => re.test(plain(title)) && !(k in col))?.[0];
    if (key) col[key] = i;
  });
  const missing = [['id', 'identifiant'], ['mutation', 'mutation']].filter(([k]) => !(k in col)).map(x => `« ${x[1]} »`);
  if (missing.length) throw new Error(`colonne ${missing.join(' et ')} introuvable (en-têtes lus : ${rows[h].filter(Boolean).join(', ')})`);
  const cases = [];
  rows.slice(h + 1).forEach((r, k) => {
    if (!r.some(Boolean)) return;
    const get = key => (key in col ? r[col[key]] ?? '' : '').trim();
    const raw = get('mutation'), status = plain(get('expected')).replace(/[.\s]+$/, ''), none = NONE.test(plain(raw));
    const g = cleanGene(get('gene')), m = none ? cleanMutation('') : cleanMutation(raw);
    const c = { line: h + k + 2, id: get('id'), raw, error: null, excluded: null,
      several: !none && countMutations(raw) > 1, gene: g.gene || m.gene, transcript: cleanGene(get('transcript')).transcript || g.transcript || m.transcript,
      mutation: m.text, protein: m.protein,
      known: get('known').split(/[;,|]/).map(x => cleanMutation(x).text).filter(Boolean),
      files: get('files').split(/[;,|]/).map(x => x.trim()).filter(Boolean) };
    c.expected = none ? 'aucun' : PRESENT.test(status) || !('expected' in col) ? 'présent' : ABSENT.test(status) ? 'absent' : null;
    // Seuls « détecté » et « non détecté » sont évalués ; tout autre statut écarte la ligne.
    // Un point-virgule non protégé dans une cellule (colonne Indications) décale toute la ligne.
    if (r.slice(rows[h].length).some(Boolean)) c.error = 'plus de cellules que de colonnes : séparateur présent dans une cellule, enregistrer le tableau en .xlsx';
    else if (!c.id) c.error = 'identifiant absent';
    else if (!c.expected) c.excluded = !status ? 'statut absent' : UNTESTED.test(status) ? 'non testé' : `statut « ${get('expected')} »`;
    // Le statut de la ligne peut porter sur l'une ou l'autre : rien ne permet de choisir.
    else if (c.several) c.excluded = 'plusieurs mutations dans la cellule';
    else if (m.outOfScope) c.excluded = m.outOfScope;
    else if (!raw) c.excluded = 'mutation non renseignée';
    else if (none && PRESENT.test(status)) c.error = 'contradiction : aucune mutation indiquée, mais résultat attendu « détecté »';
    else if (g.gene && m.gene && g.gene !== m.gene) c.error = `gène ${g.gene}, mais la mutation cite ${m.gene} : à corriger`;
    else if (!none && !m.text) c.error = 'aucune description c. dans la colonne mutation';
    cases.push(c);
  });
  if (!cases.length) throw new Error('aucun cas sous la ligne d’en-tête');
  return cases;
}

/**
 * Réunit plusieurs tableaux [{ name, rows }], chacun avec ses propres colonnes, en une seule liste de cas.
 * c.table = { rank, name } ; rank vaut 0 pour un tableau seul, sinon 1, 2… (« T1 », « T2 » à l'écran).
 */
export function casesOfTables(tables) {
  return tables.flatMap(({ name, rows }, i) => {
    try { return casesOf(rows).map(c => ({ ...c, table: { rank: tables.length > 1 ? i + 1 : 0, name } })); } catch (e) { throw new Error(tables.length > 1 ? `${name} : ${e.message}` : e.message); }
  });
}
const rankOf = c => c.table?.rank ?? 0;
/** Repère d'une ligne : « 12 », ou « T2:12 » s'il y a plusieurs tableaux. */
export const place = c => (rankOf(c) ? `T${rankOf(c)}:${c.line}` : String(c.line));
export const byPlace = (a, b) => rankOf(a) - rankOf(b) || a.line - b.line;

const filesKey = c => (c.reads || []).map(f => pathOf(f)).sort().join('\n');
/**
 * Cas ayant servi à mettre JANUS au point, donnés par numéro de ligne (« 12, 15-18 », ou « T2:12 » s'il y a
 * plusieurs tableaux) ou de prélèvement :
 * marque c.development et renvoie les entrées qui ne correspondent à aucune ligne.
 */
export function markDevelopment(cases, text) {
  const unknown = [], several = cases.some(rankOf);
  for (const entry of text.split(/[\s,;]+/).filter(Boolean)) {
    const range = entry.match(/^(?:T(\d+):)?(\d+)(?:-(\d+))?$/i);
    // Sans le tableau, un numéro de ligne désignerait une ligne différente dans chacun.
    if (range && several && !range[1]) throw new Error(`cas de mise au point « ${entry} » : plusieurs tableaux sont choisis, préciser lequel, par exemple T1:${entry}`);
    const hits = cases.filter(c => (range ? rankOf(c) === Number(range[1] ?? 0) && c.line >= Number(range[2]) && c.line <= Number(range[3] ?? range[2]) : plain(c.id) === plain(entry)));
    if (!hits.length) unknown.push(entry);
    for (const c of hits) c.development = true;
  }
  return unknown;
}

/**
 * Rapproche les lignes d'un même prélèvement. À appeler après prepareCase.
 *  - même variant une fois normalisé : compté une fois ; si les statuts se contredisent, aucune ligne n'est évaluée ;
 *  - une des lignes a servi à la mise au point (markDevelopment) : toutes celles de ce variant sont écartées ;
 *  - autre variant détecté : connu, à ne pas compter comme inattendu.
 */
export function markDuplicates(cases) {
  const keyOf = c => `${c.gene}|${c.variant ? `${c.variant.pos}:${c.variant.del}>${c.variant.ins}` : 'aucun'}`;
  const valid = cases.filter(c => !c.error && !c.excluded);
  // Lignes d'un même prélèvement, retrouvées par le numéro ou par les fichiers, si ce sont
  // exactement les mêmes (« AB123-01 » et « AB123-01-001 »).
  const index = new Map();
  const labels = c => [`n|${plain(c.id)}`, ...(filesKey(c) ? [`f|${filesKey(c)}`] : [])];
  for (const c of valid) for (const l of labels(c)) { if (!index.has(l)) index.set(l, []); index.get(l).push(c); }
  const siblings = new Map(valid.map(c => {
    const group = new Set([c]);
    for (const x of group) for (const l of labels(x)) for (const o of index.get(l)) group.add(o); // de proche en proche
    return [c, [...group].filter(o => o.gene === c.gene)];
  }));
  for (const c of valid) {
    const group = siblings.get(c), same = group.filter(o => keyOf(o) === keyOf(c)).sort(byPlace);
    c.known.push(...group.filter(o => o.expected === 'présent' && o.variant && keyOf(o) !== keyOf(c)).map(o => o.mutation));
    if (same.some(o => o.development)) c.excluded = 'a servi à la mise au point de JANUS';
    else if (new Set(same.map(o => o.expected)).size > 1) c.error = `statuts contradictoires pour la même mutation : lignes ${same.map(place).join(', ')}`;
    else if (same[0] !== c) c.excluded = `doublon de la ligne ${place(same[0])}`;
  }
}

const pathOf = f => f.path || f.webkitRelativePath || f.name;
const baseName = f => plain(f.name).replace(/\.(ab1|abi)$/, '');
const folderOf = f => plain(pathOf(f).split('/').slice(0, -1).join('/'));
const genePatterns = new Map();
const namesGene = (f, gene) => {
  if (!genePatterns.has(gene)) genePatterns.set(gene, new RegExp(`(?<![a-z0-9])${plain(gene)}(?![a-z0-9])`));
  return genePatterns.get(gene).test(baseName(f));
};

const SHORT = 5; // début du numéro de prélèvement, toujours présent dans le nom des fichiers
/** « AB123-03-001 » → ab123 et [3, 1] ; « ABC123-1 » → abc123 et [1]. */
const splitId = id => { const [stem, ...rest] = plain(id).split('-'); return { stem, numbers: rest.map(n => (/^\d+$/.test(n) ? Number(n) : n)) }; };
const prefixOf = id => splitId(id).stem.slice(0, SHORT);

/**
 * Lien entre un numéro de prélèvement et un texte (nom de fichier ou de dossier) :
 *  - 'complet'  : le numéro entier y figure (ou, si le texte en porte un plus court, tout ce qu'il porte) ;
 *  - 'début'    : seul le début y figure (avant le premier tiret, ou ses 5 premiers caractères) ;
 *  - 'contraire': même début, mais suite différente (AB123-01 au lieu de AB123-03) ;
 *  - null       : aucun lien. ABC124 n'est pas ABC123, même si leurs 5 premiers caractères sont communs.
 */
export function linkOf(id, text) {
  const { stem, numbers } = splitId(id), start = prefixOf(id);
  let best = null;
  for (let at = text.indexOf(start); start && at >= 0; at = text.indexOf(start, at + 1)) {
    if (/[a-z0-9]/.test(text[at - 1] ?? '')) continue;
    const whole = text.startsWith(stem, at), rest = text.slice(at + (whole ? stem : start).length);
    if (/^\d/.test(rest)) continue;
    if (!whole && /^[a-z]/.test(rest)) continue;
    const seen = (rest.match(/^(?:-\d+(?![a-z0-9]))+/)?.[0] ?? '').split('-').slice(1).map(Number);
    const link = !whole ? 'début' : !numbers.length ? 'complet' : !seen.length ? 'début'
      : seen.every((n, i) => numbers[i] === undefined || numbers[i] === n) ? 'complet' : 'contraire';
    if (link === 'complet') return link;
    best = best === 'début' ? best : link;
  }
  return best;
}

/** Numéro porté par un nom de fichier après le début de `id`, si sa suite est plus longue que celle du tableau. */
function numberIn(id, text) {
  const { stem, numbers } = splitId(id), rest = text.match(new RegExp(`(?<![a-z0-9])${stem}((?:-\\d+(?![a-z0-9]))+)`))?.[1];
  return rest && rest.split('-').length - 1 > numbers.length ? stem.toUpperCase() + rest : null;
}

/**
 * Remplit c.reads (fichiers du cas) et c.warnings ; renvoie les fichiers associés à aucun cas.
 * Une association douteuse n'est pas devinée : la ligne reçoit c.error et demande une colonne « Fichiers ».
 */
export function matchFiles(cases, files, otherGenes = []) {
  const genes = new Set([...otherGenes, ...cases.map(c => c.gene)].filter(Boolean));
  const ids = [...new Set(cases.map(c => c.id).filter(Boolean))];
  // Fichiers rangés par début de numéro, pour ne pas relire tout le partage à chaque ligne.
  const byPrefix = new Map(ids.map(id => [prefixOf(id), []]));
  const idsByPrefix = Map.groupBy(ids, prefixOf);
  const byName = new Map();
  for (const f of files) {
    // Chaque mot du chemin est cherché dans l'index : un seul passage par fichier, même sur un très grand lot.
    const words = new Set([...`${folderOf(f)}/${baseName(f)}`.matchAll(/(?<![a-z0-9])[a-z0-9]+/g)].map(m => m[0].slice(0, SHORT)));
    for (const w of words) byPrefix.get(w)?.push(f);
    if (!byName.has(baseName(f))) byName.set(baseName(f), []);
    byName.get(baseName(f)).push(f);
  }
  const used = new Set();
  for (const c of cases) {
    c.warnings = [];
    c.reads = [];
    if (c.error || c.excluded) continue;
    if (c.files.length) {
      for (const name of c.files) {
        const f = byName.get(baseName({ name })) ?? [];
        if (f.length === 1) c.reads.push(f[0]);
        else c.error = f.length ? `plusieurs fichiers nommés ${name}` : `fichier ${name} introuvable`;
      }
    } else {
      const links = byPrefix.get(prefixOf(c.id)).map(f => ({ f, link: linkOf(c.id, baseName(f)) ?? linkOf(c.id, folderOf(f)) })).filter(x => x.link)
        // Fichier nommant un autre gène que celui de la ligne : écarté.
        .filter(({ f }) => !c.gene || namesGene(f, c.gene) || ![...genes].some(g => g !== c.gene && namesGene(f, g)));
      const pick = k => links.filter(x => x.link === k).map(x => x.f);
      // Autres prélèvements auxquels un fichier au numéro incomplet pourrait aussi appartenir.
      const twins = idsByPrefix.get(prefixOf(c.id)).filter(id => id !== c.id && pick('début').some(f => linkOf(id, baseName(f)) ?? linkOf(id, folderOf(f))));
      c.reads = pick('complet');
      if (!c.reads.length && pick('début').length) {
        if (twins.length) c.error = `le nom des fichiers ne permet pas de distinguer ${[c.id, ...twins].join(' et ')} : préciser la colonne « Fichiers »`;
        // D'autres numéros de même début existent dans le dossier, même absents du tableau.
        else if (pick('contraire').length) c.error = `fichiers au numéro incomplet, alors que d’autres prélèvements « ${splitId(c.id).stem.toUpperCase()} » existent dans le dossier : préciser la colonne « Fichiers »`;
        else c.reads = pick('début');
      } else if (!c.reads.length && pick('contraire').length) c.error = `fichiers d’un autre numéro (${pick('contraire').slice(0, 4).map(f => f.name).join(', ')}) : préciser la colonne « Fichiers » s’il s’agit du même prélèvement`;
      else if (pick('début').length && c.reads.length) c.warnings.push(`fichier(s) au numéro incomplet non pris en compte : ${pick('début').slice(0, 4).map(f => f.name).join(', ')}`);
    }
    // « AB123-03 » dans le tableau, « AB123-03-001 » et « AB123-03-002 » dans le dossier.
    const numbers = new Set(c.files.length ? [] : c.reads.map(f => numberIn(c.id, baseName(f))).filter(Boolean));
    if (numbers.size > 1) c.warnings.push(`fichiers de plusieurs prélèvements réunis : ${[...numbers].join(', ')}`);
    if (!c.gene) {
      const found = [...genes].filter(g => c.reads.some(f => namesGene(f, g)));
      if (found.length === 1) c.gene = found[0];
    }
    c.reads.forEach(f => used.add(f));
    if (!c.error && !c.reads.length) c.error = `aucun fichier .ab1 ne porte « ${splitId(c.id).stem.toUpperCase()} »${c.gene ? ` pour ${c.gene}` : ''}`;
    if (!c.error && !c.gene) c.error = 'gène inconnu : remplir la colonne « Gene »';
    if (c.reads.length === 1) c.warnings.push('une seule lecture');
    if (c.reads.length > 2) c.warnings.push(`${c.reads.length} fichiers : vérifier l’association`);
  }
  return files.filter(f => !used.has(f));
}
