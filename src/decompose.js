// Déconvolution d'un chromatogramme Sanger en deux allèles guidée par la référence,
// puis appel des variants de chaque allèle (approche inspirée de Tracy, Rausch et al. 2020).
//
// 1. Profil de pics par base (primaire / secondaire / rapport).
// 2. Localisation et orientation de la lecture sur la référence génomique (k-mers).
// 3. Alignement du profil : une base de référence est « expliquée » si elle est le pic primaire
//    ou un pic secondaire significatif. L'allèle de référence étant présent tout du long chez un
//    hétérozygote, l'alignement le suit même après un indel.
// 4. Séparation : à chaque position, allèle 1 = base de référence si présente, allèle 2 = l'autre pic.
// 5. Alignement indépendant de chaque allèle sur la référence → SNV et indels exacts.

import { alignLocal, alignStrings, kmerIndex, locate, locateAmbiguous } from './align.js';
import { DNA, revcomp, complement } from './sequence.js';
import { peakProfile, reverseProfile, trimRange } from './peaks.js';
import { normalize, variantKey, hgvsNames } from './hgvs.js';

export const DEFAULTS = {
  ratio: 0.25,        // rapport secondaire/primaire minimal pour un pic mixte
  pad: 250,           // marge autour de la région localisée (nt)
  minVotes: 6,        // k-mers concordants minimaux pour localiser la lecture
  flank: 25,          // contexte (bases) pour juger un indel hétérozygote
  minMixedGain: 0.2,  // excès de positions mixtes après un indel hétérozygote
  edge: 15,           // pas d'appel à moins de `edge` bases d'une extrémité de l'alignement
  snrMin: 4,          // pic secondaire d'un SNV ≥ snrMin × bruit de fond local
  minSignal: 0.08,    // signal minimal (fraction du pic primaire) pour corriger l'allèle 2
  // Ouverture de gap de l'alignement du profil : élevée pour que l'alignement reste sur l'allèle de
  // référence au point de rupture d'un indel hétérozygote (sinon, s'il suit l'allèle muté, l'indel
  // est nommé à l'envers : duplication au lieu de délétion). Un indel homozygote, qui décale toute
  // la suite de la lecture, paie largement ce coût.
  profileGapOpen: -40,
  repairMirror: true, // réaligner quand l'alignement bascule sur l'allèle muté (désactivable pour les tests)
  maxDeletion: 120,   // taille maximale des délétions recherchées au point de rupture (nt)
  maxInsertion: 40,   // taille maximale des insertions recherchées (nt)
  scanMinGain: 20,    // gain d'ajustement minimal pour retenir un indel trouvé par recherche du décalage
  scanMinConcordance: 0.6, // part des pics mixtes expliqués par la séquence décalée
  delinsMaxInsert: 12, // bases insérées maximales testées pour une délétion-insertion
  delinsMinGain: 2,   // gain d'ajustement minimal d'une délétion-insertion sur l'indel simple de même bilan
};

const h = (x, base) => x.h[DNA.indexOf(base)] ?? 0;

function referenceIndex(ref) {
  if (!ref._kmers) ref._kmers = kmerIndex(ref.seq, 12);
  return ref._kmers;
}

/** Analyse complète d'une lecture. */
export function analyzeRead(read, ref, options = {}) {
  const opt = { ...DEFAULTS, ...options };
  const fullProfile = peakProfile(read);
  const [t0, t1] = trimRange(fullProfile);
  const trimmed = fullProfile.slice(t0, t1);
  if (trimmed.length < 50) throw new Error(`${read.name} : moins de 50 bases exploitables`);

  // Orientation et localisation.
  const fwd = trimmed.map(x => x.primary).join('');
  const index = referenceIndex(ref);
  const hitF = locate(fwd, index), hitR = locate(revcomp(fwd), index);
  let reverse = (hitR?.votes || 0) > (hitF?.votes || 0);
  let hit = reverse ? hitR : hitF;
  if (!hit || hit.votes < opt.minVotes) {
    // Lecture mixte dès le début : les bases primaires alternent entre les deux allèles.
    if (!ref._kmers10) ref._kmers10 = kmerIndex(ref.seq, 10);
    const choices = trimmed.map(x => (x.ratio >= opt.ratio ? x.primary + x.secondary : x.primary));
    const rc = choices.slice().reverse().map(c => [...c].map(b => complement(b)).join(''));
    const aF = locateAmbiguous(choices, ref._kmers10), aR = locateAmbiguous(rc, ref._kmers10);
    reverse = (aR?.votes || 0) > (aF?.votes || 0);
    hit = reverse ? aR : aF;
  }
  if (!hit || hit.votes < opt.minVotes) throw new Error(`${read.name} : lecture non localisée sur ${ref.accession} (mauvaise référence ou qualité insuffisante)`);
  const prof = reverse ? reverseProfile(trimmed) : trimmed;
  const winStart = Math.max(0, hit.diagonal - opt.pad);
  const winEnd = Math.min(ref.seq.length, hit.diagonal + prof.length + opt.pad);
  const win = ref.seq.slice(winStart, winEnd);

  // Alignement du profil sur la référence, puis séparation des allèles.
  const profileScore = (i, j) => {
    const r = win[j], x = prof[i];
    if (r === 'N' || x.primary === 'N') return 0;
    // Toute base de référence visible compte autant que le pic primaire : chez un hétérozygote, les deux
    // allèles sont alors « parfaits » et l'alignement sans gap (allèle de référence) l'emporte, au lieu de
    // sauter vers l'allèle muté là où ses pics dominent.
    if (x.primary === r || h(x, r) >= opt.minSignal * Math.max(...x.h)) return 3;
    return -4;
  };
  const separate = aln => {
    const out = [];
    for (const o of aln.ops) {
      if (o.op === 'D') { out.push({ q: null, t: o.t, ref: win[o.t], a1: '-', a2: '-' }); continue; }
      const x = prof[o.q], r = o.op === 'M' ? win[o.t] : '-';
      const mixed = x.ratio >= opt.ratio;
      let a1 = x.primary, a2 = x.primary;
      if (r !== '-' && x.primary !== r && h(x, r) >= opt.minSignal * Math.max(...x.h)) {
        a1 = r; // référence présente, même faiblement : l'allèle 2 porte le pic dominant
      } else if (mixed) {
        if (x.secondary === r) { a1 = x.secondary; a2 = x.primary; } else { a1 = x.primary; a2 = x.secondary; }
      }
      out.push({ q: o.q, t: o.op === 'M' ? o.t : null, gapT: o.op === 'I' ? o.t : null, ref: r, a1, a2, mixed, ratio: x.ratio });
    }
    return out;
  };
  // Un gap juste avant une zone de doubles pics (sens de lecture) signifie que l'alignement a quitté
  // l'allèle de référence pour suivre l'allèle muté : l'indel serait nommé à l'envers. On réaligne alors
  // en interdisant le gap à cet endroit, jusqu'à ce que l'alignement reste sur l'allèle de référence.
  const banned = new Set();
  let profAln, cols;
  for (let pass = 0; pass < 4; pass++) {
    profAln = alignLocal(prof.length, win.length, profileScore,
      { gapOpen: opt.profileGapOpen, gapExtend: -2, noGapAt: banned.size ? t => banned.has(t) : null });
    cols = separate(profAln);
    const suspects = mirrorGaps(cols, reverse);
    const fresh = suspects.filter(t => !banned.has(t));
    if (!fresh.length || !opt.repairMirror) break;
    // Interdit sur toute la zone décalée qui suit (sens de lecture) : sinon le gap se reforme plus loin.
    for (const t of fresh) for (let d = -12; d <= 150; d++) banned.add(reverse ? t - d : t + d);
  }
  const seqCols = cols.filter(c => c.q !== null);
  const allele1 = seqCols.map(c => c.a1).join('');
  // Après un indel hétérozygote, les pics de l'allèle minoritaire peuvent tomber sous le seuil :
  // on corrige l'allèle 2 vers la base attendue de son propre alignement si un signal la soutient.
  const allele2 = refineAllele(seqCols.map(c => c.a2).join(''), allele1, win, seqCols, prof, opt.minSignal);
  seqCols.forEach((c, i) => { c.a2 = allele2[i]; });

  const calls = new Map();
  for (const [which, allele] of [[1, allele1], [2, allele2]]) {
    for (const ev of alleleEvents(allele, win, opt.edge)) {
      const v = normalize(ref.seq, { pos: ev.pos + winStart, del: ev.del, ins: ev.ins });
      const key = variantKey(v);
      const call = calls.get(key) || { ...v, key, alleles: [], cols: [] };
      call.alleles.push(which);
      call.cols.push(...ev.q.map(i => seqCols[i]));
      call.qFirst = Math.min(call.qFirst ?? Infinity, ev.q[0] ?? Infinity);
      call.qLast = Math.max(call.qLast ?? -Infinity, ev.q.at(-1) ?? ev.qAfter);
      call.qAfter = Math.max(call.qAfter ?? -Infinity, ev.qAfter);
      calls.set(key, call);
    }
  }

  const model = makeModel({ ref, winStart, winEnd, seqCols, prof, reverse });
  const partial = refitIndels(calls, { ref, winStart, seqCols, prof, reverse, opt, model });

  const variants = [];
  for (const call of calls.values()) {
    // Point de rupture visible (sens de lecture) : c'est là qu'on juge un indel, pas à sa position HGVS.
    // Dans une répétition lue en Reverse, les deux ne coïncident pas (ex. délétion de A en fin de série).
    if (call.type !== 'snv') {
      const bp = breakpointColumn(call, model, seqCols, winStart, reverse, ref.seq);
      call.bpIndex = bp ? seqCols.indexOf(bp) : null;
    }
    const v = assess(call, seqCols, prof, opt, reverse);
    if (!v) continue;
    // Base de la lecture d'origine (1-based) pour la navigation : point de rupture visible, c'est-à-dire
    // la première base où les deux allèles diffèrent dans le sens de lecture. Pour un indel dans une
    // répétition ou lu en Reverse, ce n'est pas la position HGVS (décalée en 3′ sur la référence).
    const col = breakpointColumn(v, model, seqCols, winStart, reverse, ref.seq);
    const qi = col ? col.q : Math.min(Math.max(0, call.qFirst === Infinity ? call.qAfter : call.qFirst), prof.length - 1);
    v.readBase = prof[qi].index + 1;
    v.names = hgvsNames(v, ref);
    variants.push(v);
  }
  // Une substitution déjà comprise dans une délétion-insertion retenue de même longueur n'est pas répétée.
  const inside = v => v.type === 'snv' && variants.some(d => d.type === 'delins' && d.del.length === d.ins.length
    && d.pos <= v.pos && v.pos < d.pos + d.del.length && d.ins[v.pos - d.pos] === v.ins);
  for (const v of variants.filter(inside)) variants.splice(variants.indexOf(v), 1);
  variants.sort((a, b) => a.pos - b.pos);

  const alignedRef = profAln.ops.filter(o => o.op !== 'I');
  const quality = readQuality({ read, fullProfile, prof, t0, t1, alignedBases: profAln.ops.filter(o => o.op !== 'D').length, seqCols, partial, variants });
  return {
    name: read.name,
    read,
    strand: reverse ? '-' : '+',
    trim: [t0, t1],
    refStart: winStart + (alignedRef[0]?.t ?? 0) + 1,
    refEnd: winStart + (alignedRef.at(-1)?.t ?? 0) + 1,
    alignedBases: profAln.ops.filter(o => o.op !== 'D').length,
    quality,
    usableBases: prof.length,
    mixedFraction: seqCols.filter(c => c.mixed).length / Math.max(1, seqCols.length),
    winStart,
    refSeq: ref.seq,
    cols,
    profile: prof,
    variants,
    // Indel dont le point de rupture précède le début de la lecture : taille connue, position non.
    partial: partial ? { ...partial, names: hgvsNames(partial, ref) } : null,
    /** Score d'ajustement de la lecture sous l'hypothèse d'un allèle 2 portant `vars`. */
    explain: vars => model.fit(vars, model.A, model.B),
    /** Gain d'une substitution jugée sur ses seuls pics, en zone propre (null sinon). */
    isolatedGain: v => model.isolatedGain(v),
    /** Même score, restreint à [lo, hi) de la référence (évaluation locale, plus rapide). */
    explainAt: (vars, lo, hi) => model.fit(vars, lo, hi),
    reference: ref,
  };
}

/** Colonne (dans le sens de lecture) où l'allèle portant `v` commence à différer de la référence. */
function breakpointColumn(v, model, seqCols, winStart, reverse, seq) {
  const at = model.predict([v]);
  const cols = seqCols.filter(c => c.t !== null);
  if (reverse) cols.reverse();
  return cols.find(c => { const alt = at(winStart + c.t); return alt !== null && alt !== seq[winStart + c.t]; }) || null;
}

/**
 * Gaps de l'alignement du profil suivis (dans le sens de lecture) d'une zone de doubles pics, après une
 * zone propre : positions (fenêtre de référence) où l'alignement a basculé sur l'allèle muté.
 */
function mirrorGaps(cols, reverse) {
  const seq = reverse ? cols.slice().reverse() : cols;
  const isGap = c => c.q === null || c.t === null;
  // Seuil bas (second pic ≥ 12 % du premier) : quand l'allèle muté domine (80/20), l'allèle de référence
  // donne rarement un « double pic » au seuil habituel, mais reste visible.
  const mixed = cs => (cs.length ? cs.filter(c => c.ratio >= 0.12).length / cs.length : 0);
  const out = [];
  for (let i = 0; i < seq.length; i++) {
    if (!isGap(seq[i])) continue;
    let j = i;
    while (j < seq.length && isGap(seq[j])) j++;
    const before = seq.slice(Math.max(0, i - 20), i).filter(c => c.q !== null);
    const after = seq.slice(j, j + 20).filter(c => c.q !== null);
    if (after.length >= 10 && mixed(after) >= 0.4 && mixed(before) < 0.25) {
      for (const c of seq.slice(i, j)) out.push(c.t ?? c.gapT);
    }
    i = j;
  }
  return out;
}

const median = a => { const b = a.slice().sort((x, y) => x - y); return b.length ? b[Math.floor(b.length / 2)] : 0; };

/**
 * Lisibilité d'une lecture : longueur exploitable, part alignée sur la référence, rapport signal / bruit
 * (pic primaire / 3e canal, insensible aux doubles pics d'un hétérozygote) et qualité du basecaller.
 * Les pics mixtes expliqués par un indel hétérozygote ne pénalisent pas la lecture.
 */
function readQuality({ read, fullProfile, prof, t0, t1, alignedBases, seqCols, partial, variants }) {
  const usable = t1 - t0;
  const alignedFraction = alignedBases / Math.max(1, prof.length);
  const snr = median(prof.map(x => x.h.slice().sort((a, b) => b - a)[0])) / Math.max(1, median(prof.map(x => x.h.slice().sort((a, b) => b - a)[2])));
  const q = read.quality?.length ? read.quality.slice(t0, t1) : [];
  const meanQ = q.length ? q.reduce((a, b) => a + b, 0) / q.length : null;
  const mixed = seqCols.filter(c => c.mixed).length / Math.max(1, seqCols.length);
  const explained = Boolean(partial) || variants.some(v => v.type !== 'snv' && v.genotype === 'hétérozygote');
  const reasons = [];
  let verdict = 'bonne';
  const worse = (level, why) => { reasons.push(why); if (level === 'illisible' || verdict === 'bonne') verdict = level; };
  if (alignedFraction < 0.5) worse('illisible', `${Math.round(100 * alignedFraction)} % des bases alignées sur la référence`);
  else if (alignedFraction < 0.85) worse('médiocre', `${Math.round(100 * alignedFraction)} % des bases alignées`);
  if (snr < 3) worse('illisible', `signal noyé dans le bruit (signal/bruit ${snr.toFixed(1)})`);
  else if (snr < 10) worse('médiocre', `signal/bruit faible (${snr.toFixed(1)})`);
  if (usable < 100) worse('médiocre', `seulement ${usable} bases exploitables`);
  if (mixed > 0.35 && !explained) worse('médiocre', `${Math.round(100 * mixed)} % de pics mixtes sans indel pour les expliquer (bruit, contamination ou mélange d'amplicons ?)`);
  if (meanQ !== null && meanQ < 15 && !explained) worse('médiocre', `qualité moyenne du basecaller Q${Math.round(meanQ)}`);
  return { verdict, reasons, usable, total: fullProfile.length, alignedFraction, snr, meanQ, mixed };
}

const ALLELE_SCORES = { match: 3, mismatch: -4, gapOpen: -8, gapExtend: -2 };

/**
 * Remplace, dans l'allèle 2, les bases discordantes avec son alignement quand la base attendue
 * a un signal mesurable et n'est pas déjà portée par l'allèle 1 (sinon on effacerait un SNV vrai).
 */
function refineAllele(allele2, allele1, win, seqCols, prof, minSignal) {
  const supported = (q, r) => {
    const x = prof[seqCols[q].q];
    return r !== allele1[q] && h(x, r) >= minSignal * Math.max(...x.h);
  };
  // Alignement « profil » de l'allèle 2 : une base faiblement soutenue compte presque comme un appariement.
  const aln = alignLocal(allele2.length, win.length, (q, t) => {
    const r = win[t];
    if (r === 'N' || allele2[q] === 'N') return 0;
    if (allele2[q] === r) return ALLELE_SCORES.match;
    return supported(q, r) ? 2 : ALLELE_SCORES.mismatch;
  }, ALLELE_SCORES);
  const out = allele2.split('');
  for (const o of aln.ops) {
    if (o.op !== 'M') continue;
    const r = win[o.t];
    if (r !== 'N' && out[o.q] !== r && supported(o.q, r)) out[o.q] = r;
  }
  return out.join('');
}

/** Événements (SNV, indels) d'un allèle aligné sur la fenêtre de référence. */
function alleleEvents(allele, win, edge) {
  const aln = alignStrings(allele, win, ALLELE_SCORES);
  const events = [];
  let ev = null, matchesSinceStart = 0;
  const ops = aln.ops;
  for (let k = 0; k < ops.length; k++) {
    const o = ops[k];
    const isMatch = o.op === 'M' && allele[o.q] === win[o.t];
    if (isMatch) {
      if (ev) { ev.qAfter = o.q; events.push(ev); ev = null; }
      matchesSinceStart++;
      continue;
    }
    if (o.op === 'M' && (allele[o.q] === 'N' || win[o.t] === 'N')) continue;
    if (!ev) ev = { pos: o.t, del: '', ins: '', q: [], startIndex: matchesSinceStart };
    if (o.op !== 'I') ev.del += win[o.t];
    if (o.op !== 'D') { ev.ins += allele[o.q]; ev.q.push(o.q); }
  }
  // Un événement non refermé par un appariement est en bout d'alignement : ignoré.
  const matchesTotal = matchesSinceStart;
  return events.filter(e => e.startIndex >= edge && matchesTotal - e.startIndex >= edge && !/N/.test(e.ins));
}

/** Séquence de la région [A, B) de `seq` après application de variants non chevauchants, ou null. */
function applyVariants(seq, vars, A, B) {
  let out = '', cur = A;
  for (const v of [...vars].sort((a, b) => a.pos - b.pos)) {
    if (v.pos < cur || v.pos + v.del.length > B) return null;
    out += seq.slice(cur, v.pos) + v.ins;
    cur = v.pos + v.del.length;
  }
  return out + seq.slice(cur, B);
}

/**
 * Modèle de mélange d'une lecture : l'allèle 1 suit la référence, l'allèle 2 porte des variants.
 * fit(vars, lo, hi) mesure (score négatif) l'écart entre les profils de pics observés et le mélange
 * attendu sur [lo, hi) de la référence. Les deux allèles partagent l'amorce : la k-ième base lue
 * de l'allèle 2 se compte depuis l'extrémité de la fenêtre située du côté de l'amorce.
 */
function makeModel({ ref, winStart, winEnd, seqCols, prof, reverse }) {
  const seq = ref.seq;
  const colOf = new Map();
  seqCols.forEach((c, i) => { if (c.t !== null) colOf.set(winStart + c.t, i); });
  const A = winStart, B = winEnd;
  // Fraction de l'allèle 2, estimée sur les positions où les deux allèles diffèrent.
  const ratios = seqCols.filter(c => c.a1 !== c.a2).map(c => {
    const x = prof[c.q], a = h(x, c.a2), b = h(x, c.a1);
    return a / Math.max(1, a + b);
  }).sort((a, b) => a - b);
  const f = ratios.length ? Math.min(0.9, Math.max(0.1, ratios[Math.floor(ratios.length / 2)])) : 0.5;

  const fit = (vars, lo, hi, share = f) => {
    const alt = applyVariants(seq, vars, A, B);
    if (alt === null) return -Infinity;
    let score = 0;
    for (let t = Math.max(A, lo); t < Math.min(B, hi); t++) {
      const i = colOf.get(t);
      if (i === undefined) continue;
      const k = reverse ? alt.length - (B - t) : t - A;
      if (k < 0 || k >= alt.length) continue;
      const x = prof[seqCols[i].q], total = x.h.reduce((u, v) => u + v, 0) || 1;
      for (let c = 0; c < 4; c++) {
        const e = (DNA[c] === seq[t] ? 1 - share : 0) + (DNA[c] === alt[k] ? share : 0);
        // Écart logarithmique : un pic net mais plus petit qu'attendu pèse plus qu'en écart quadratique.
        score -= Math.abs(Math.log((x.h[c] / total + 0.05) / (e + 0.05)));
      }
    }
    return score;
  };
  /** Base prédite de l'allèle 2 en face de la position de référence t (0-based), ou null. */
  const predict = vars => {
    const alt = applyVariants(seq, vars, A, B);
    return t => {
      if (alt === null) return null;
      const k = reverse ? alt.length - (B - t) : t - A;
      return k >= 0 && k < alt.length ? alt[k] : null;
    };
  };
  /**
   * Gain d'ajustement d'une substitution lue dans une zone propre, jugée sur ses seuls pics, ou null si la
   * zone ne l'est pas. Rien n'y est décalé : ni les autres variants de la lecture, ni la part de l'allèle 2
   * estimée sur toute la lecture (que des pics parasites en début de lecture suffisent à fausser) ne doivent
   * intervenir. Un hétérozygote y est attendu à parts égales.
   */
  const isolatedGain = v => {
    if (v.type !== 'snv' || isolated(seqCols, prof, colOf.get(v.pos)) === null) return null;
    return fit([v], v.pos, v.pos + 1, 0.5) - fit([], v.pos, v.pos + 1, 0.5);
  };
  // Double pic net en zone propre ; s'il y a d'autres doubles pics autour (bruit), il doit être presque à
  // parts égales pour s'en distinguer. Si un indel déjà retenu prédit cette base à cet endroit, le double
  // pic vient du décalage (allèle muté faible) et non d'une substitution.
  const isolatedSnv = (v, kept = []) => {
    const indels = kept.filter(k => k.del.length !== k.ins.length);
    if (indels.length && predict(indels)(v.pos) === v.ins) return false;
    const gain = isolatedGain(v);
    return gain !== null && gain >= (isolated(seqCols, prof, colOf.get(v.pos)) ? 2.5 : 1);
  };
  return { fit, isolatedGain, isolatedSnv, predict, colOf, f, A, B };
}

/**
 * La colonne i est-elle entourée d'une zone propre ? Dix bases lues de chaque côté, sans gap, dont le pic
 * principal est partout la référence, avec au plus deux doubles pics (bruit sous un petit pic). Après un
 * indel hétérozygote, au contraire, la plupart des bases sont doubles. Retourne le nombre de doubles pics
 * voisins, ou null si la zone n'est pas propre.
 */
function isolated(seqCols, prof, i, side = 10) {
  if (i === undefined || i < side || i + side >= seqCols.length || seqCols[i].t === null) return null;
  let double = 0;
  for (let j = i - side; j <= i + side; j++) {
    const c = seqCols[j];
    if (c.t !== seqCols[i].t + j - i) return null;
    if (j === i) continue;
    if (prof[c.q].primary !== c.ref) return null;
    if (c.mixed) double++;
  }
  return double <= 2 ? double : null;
}

/**
 * Recherche directe du décalage : aux points où le signal devient mixte (ou dès le début de la
 * lecture), on teste toutes les délétions et insertions jusqu'à maxDeletion / maxInsertion nt et
 * l'on garde celle qui explique le mieux les profils en aval. Indispensable pour les grands indels,
 * que la séparation base par base fragmente en plusieurs petits appels.
 */
function scanShift({ ref, winStart, seqCols, prof, reverse, opt, model, inferInsert }) {
  const seq = ref.seq;
  const cols = seqCols.filter(c => c.t !== null);
  if (reverse) cols.reverse(); // sens de lecture
  const n = cols.length;
  if (n < 60) return null;
  const sums = [0];
  for (const c of cols) sums.push(sums.at(-1) + (c.mixed ? 1 : 0));
  const mean = (a, b) => { a = Math.max(0, a); b = Math.min(n, b); return b > a ? (sums[b] - sums[a]) / (b - a) : 0; };

  // Points de rupture candidats : saut de la proportion de pics mixtes (au plus 3, espacés).
  const W = 25, jumps = [];
  for (let j = 0; j + W <= n; j++) {
    const post = mean(j, j + W), pre = j >= 10 ? mean(j - W, j) : 0;
    // Le signal doit être propre avant la rupture : dans une zone déjà décalée, le gain d'un second
    // indel serait mesuré contre un modèle faux (sans le premier).
    if (post >= 0.35 && pre <= 0.3 && post - pre >= 0.25) jumps.push({ j, jump: post - pre, atStart: j < 10 });
  }
  jumps.sort((a, b) => b.jump - a.jump);
  const points = [];
  for (const p of jumps) {
    if (points.every(q => Math.abs(q.j - p.j) > 20)) points.push(p);
    if (points.length === 3) break;
  }

  let best = null;
  for (const point of points) {
    const g = winStart + cols[point.atStart ? 0 : point.j].t; // première position mixte (référence)
    const [lo, hi] = reverse ? [g - 130, g + 21] : [g - 20, g + 131];
    const base = model.fit([], lo, hi);
    const tried = new Set();
    const consider = v => {
      if (!v || v.ins === null || v.pos < model.A + 1 || v.pos + v.del.length > model.B - 1 || /N/.test(v.ins)) return;
      const nv = normalize(seq, v);
      const key = variantKey(nv);
      if (tried.has(key)) return;
      tried.add(key);
      const gain = model.fit([nv], lo, hi) - base;
      if (!best || gain > best.gain) best = { variant: nv, gain, point, g, lo, hi };
    };
    for (let d = 1; d <= opt.maxDeletion; d++) {
      // Lecture Forward : la rupture est au début de la délétion ; Reverse : à sa fin.
      const start = reverse ? g - d + 1 : g;
      for (let p = start - 8; p <= start + 8; p++) consider({ pos: p, del: seq.slice(p, p + d), ins: '' });
      // Rupture avant la première base lue : la délétion peut chevaucher le début de la lecture.
      // L'alignement a pu suivre l'un ou l'autre allèle (aucune zone propre pour trancher) : on teste
      // aussi le cas symétrique, où l'allèle de référence apparaît comme une duplication de d nt.
      if (point.atStart) {
        for (let k = -8; k <= d; k++) {
          const p = reverse ? g - d + 1 + k : g - k;
          consider({ pos: p, del: seq.slice(p, p + d), ins: '' });
        }
        for (let p = (reverse ? g + d : g) - 8; p <= (reverse ? g + d : g) + 8; p++) consider({ pos: p, del: '', ins: seq.slice(p - d, p) });
      }
    }
    for (let d = 1; d <= opt.maxInsertion; d++) {
      for (let p = g - 8; p <= g + 8; p++) {
        consider({ pos: p, del: '', ins: seq.slice(p - d, p) });
        const ins = inferInsert(p, d);
        if (ins) consider({ pos: p, del: '', ins });
      }
    }
  }
  if (!best || best.gain < opt.scanMinGain) return null;
  // Concordance : là où l'indel rend les deux allèles différents et où le signal est mixte, les deux
  // premiers pics doivent être la base de référence et la base décalée prédite. Une contamination ou
  // un mélange d'amplicons donne aussi des pics mixtes, mais sans cette correspondance.
  const at = model.predict([best.variant]);
  let agree = 0, informative = 0;
  for (const c of cols) {
    const t = winStart + c.t, alt = at(t);
    // Sur toute la lecture (pas seulement la zone d'ajustement) : un vrai décalage explique les pics
    // mixtes jusqu'au bout, une contamination seulement par endroits, au gré du meilleur candidat.
    if (!c.mixed || !alt || alt === seq[t]) continue;
    const x = prof[c.q];
    informative++;
    if (x.primary === alt || x.secondary === alt) agree++;
  }
  best.concordance = informative ? agree / informative : 0;
  if (informative < 20 || best.concordance < opt.scanMinConcordance) return null;
  // Rupture non observée : l'indel commence avant la première base lue (taille sûre, position non).
  const v = best.variant, first = winStart + cols[0].t;
  best.partial = best.point.atStart && (reverse ? v.pos + v.del.length >= first - 2 : v.pos <= first + 2);
  return best;
}

/**
 * Ré-ajustement des indels hétérozygotes de l'allèle 2. Près du point de rupture, la séparation
 * base par base peut décaler l'indel de quelques nucléotides, le fragmenter (indel + SNV voisins)
 * ou créer de petits couples délétion/insertion parasites en aval. On commence par la recherche
 * directe du décalage (grands indels), puis, pour chaque groupe d'appels restant, dans le sens de
 * lecture, on teste : le groupe tel quel, son absence et tous les placements d'un indel unique de
 * même bilan ; on garde l'allèle 2 prédit qui reproduit le mieux les profils de pics mesurés.
 * Retourne l'indel « partiel » éventuel (rupture avant le début de la lecture).
 */
function refitIndels(calls, { ref, winStart, seqCols, prof, reverse, opt, model }) {
  const { fit, colOf, A, B } = model;
  const nearestCol = g => {
    for (let d = 0; d < 30; d++) {
      if (colOf.has(g + d)) return colOf.get(g + d);
      if (colOf.has(g - d)) return colOf.get(g - d);
    }
    return 0;
  };
  const seq = ref.seq;
  // Bases d'une insertion non dupliquée de longueur L en p, lues dans le signal.
  const inferInsert = (p, L) => inferBases(p, L, L);
  // Bases de l'allèle 2 lues dans le signal pour k bases insérées en p, le bilan de longueur de
  // l'événement étant delta (une lecture Reverse aligne la fin de l'allèle 2 sur celle de la référence).
  const inferBases = (p, L, delta) => {
    let s = '';
    for (let i = 0; i < L; i++) {
      const col = colOf.get(reverse ? p + i - delta : p + i);
      if (col === undefined) return null;
      const x = prof[seqCols[col].q], a1 = seqCols[col].a1, top = Math.max(...x.h);
      let best = a1;
      for (const b of DNA) if (b !== a1 && h(x, b) > (best === a1 ? opt.minSignal * top : h(x, best))) best = b;
      s += best;
    }
    return s;
  };
  const addCall = v => {
    const key = variantKey(v);
    // Une substitution doit garder sa colonne (profil de pics) pour être évaluée ensuite.
    const colAt = g => seqCols.find(c => c.t !== null && c.t + winStart === g);
    const cols = v.type === 'snv' ? seqCols.filter(c => c.t !== null && c.t + winStart === v.pos)
      : v.del.length === v.ins.length ? [...v.del].map((_, i) => colAt(v.pos + i)) : [];
    const call = { ...v, key, alleles: [2], cols, refit: true, qFirst: nearestCol(v.pos), qAfter: nearestCol(v.pos + v.del.length) };
    calls.set(key, call);
    return call;
  };

  /**
   * Meilleure délétion-insertion de bilan `delta` autour de [lo, hi) : k bases (1 à delinsMaxInsert) lues dans le
   * signal de l'allèle 2 remplacent k − delta bases de la référence. Ex. BRCA1 c.1885_1893delinsTCT
   * (9 nt remplacés par 3), qui ressemble à une délétion de 6 nt suivie d'une substitution, mais dont
   * seules les bases TCT expliquent l'allèle 2.
   */
  const delinsSearch = (lo, hi, delta, others, from, to) => {
    let best = null;
    for (let p = Math.max(A + 1, lo - 8); p <= Math.min(B - 1, hi + 8); p++) {
      for (let k = 1; k <= opt.delinsMaxInsert; k++) {
        const d = k - delta; // bases supprimées
        if (d < 1 || p + d > B) continue;
        const ins = inferBases(p, k, delta);
        if (!ins || ins.includes('N')) continue;
        const v = normalize(seq, { pos: p, del: seq.slice(p, p + d), ins });
        if (v.type !== 'delins') continue;
        const score = fit([...others, v], from, to);
        if (!best || score > best.score) best = { v, score };
      }
    }
    return best;
  };

  const kept = [];
  let partial = null;
  const scan = scanShift({ ref, winStart, seqCols, prof, reverse, opt, model, inferInsert });
  if (scan) {
    let v = scan.variant;
    // L'indel trouvé peut n'être que l'approximation d'une délétion-insertion de même bilan : on la
    // retient si elle explique nettement mieux le signal.
    if (!scan.partial) {
      const from = v.pos - 60, to = v.pos + v.del.length + 60;
      const lo = v.pos, hi = v.pos + v.del.length, delta = v.ins.length - v.del.length;
      // Référence : le meilleur indel simple de même bilan dans la zone (l'indel trouvé ou un autre placement).
      let simple = fit([v], from, to);
      for (let p = Math.max(A + 1, lo - 8); p <= Math.min(B - 1, hi + 8); p++) {
        const cands = delta < 0 ? [{ pos: p, del: seq.slice(p, p - delta), ins: '' }]
          : [{ pos: p, del: '', ins: seq.slice(p - delta, p) }, { pos: p, del: '', ins: inferInsert(p, delta) }];
        for (const c of cands) if (c.ins !== null && !c.ins.includes('N')) simple = Math.max(simple, fit([normalize(seq, c)], from, to));
      }
      const di = delinsSearch(lo, hi, delta, [], from, to);
      if (di && di.score > simple + opt.delinsMinGain) v = di.v;
    }
    // Les appels de l'allèle 2 qui chevauchent l'indel trouvé en sont des fragments.
    for (const c of [...calls.values()]) {
      if (c.alleles.includes(1)) continue;
      if (c.pos <= v.pos + v.del.length + 3 && c.pos + c.del.length >= v.pos - 3) calls.delete(c.key);
    }
    if (scan.partial) {
      partial = { ...v, gain: scan.gain };
      // Toute la lecture est décalée : les autres appels de l'allèle 2 ne sont pas interprétables.
      for (const c of [...calls.values()]) if (!c.alleles.includes(1)) calls.delete(c.key);
      kept.push(v);
    } else {
      kept.push(addCall(v));
    }
  }

  const het = [...calls.values()].filter(c => !c.alleles.includes(1) && !kept.includes(c)).sort((a, b) => (reverse ? b.pos - a.pos : a.pos - b.pos));
  let pending = het.slice();
  while (pending.length) {
    const seed = pending.find(c => c.type !== 'snv');
    if (!seed) break;
    const cluster = pending.filter(c => c.pos >= seed.pos - 15 && c.pos <= seed.pos + seed.del.length + 15);
    pending = pending.filter(c => !cluster.includes(c));
    // Les groupes déjà traités (en amont dans le sens de lecture) sont fixés ; les suivants, pas encore
    // jugés, sont ignorés et la zone évaluée s'arrête avant eux.
    const others = kept;
    const lo = Math.min(...cluster.map(c => c.pos)), hi = Math.max(...cluster.map(c => c.pos + c.del.length));
    const delta = cluster.reduce((sum, c) => sum + c.ins.length - c.del.length, 0);
    let from = lo - 60, to = hi + 60;
    for (const c of pending) {
      if (c.type === 'snv') continue; // souvent des artefacts en aval de l'indel : ne bornent pas la zone
      if (!reverse && c.pos >= hi) to = Math.max(hi + 20, Math.min(to, c.pos));
      if (reverse && c.pos + c.del.length <= lo) from = Math.min(lo - 20, Math.max(from, c.pos + c.del.length));
    }

    let best = { vars: cluster, score: fit([...others, ...cluster], from, to), original: true };
    const tryVars = (vars, simpler) => {
      const score = fit([...others, ...vars], from, to);
      if (score > best.score + 1e-9 || (simpler && best.original && score >= best.score - 1e-9)) best = { vars, score };
    };
    const tryCandidate = v => {
      if (!v || (v.ins && v.ins.includes('N'))) return;
      tryVars([normalize(seq, v)], cluster.length > 1);
    };
    tryVars([], true); // le groupe peut n'être que du bruit
    // Un groupe « délétion-insertion » peut réunir une substitution et un indel voisin sur le même allèle
    // (ex. c.942+3A>T suivi d'une série de A plus courte) : si l'indel est déjà expliqué ailleurs, il
    // ne doit pas emporter la substitution. On teste donc les substitutions qu'il contient, alignées à
    // gauche puis à droite.
    for (const c of cluster) {
      if (!c.del.length || !c.ins.length) continue;
      for (const right of [false, true]) {
        const snvs = [];
        for (let i = 0; i < Math.min(c.del.length, c.ins.length); i++) {
          const di = right ? c.del.length - 1 - i : i, ii = right ? c.ins.length - 1 - i : i;
          if (c.del[di] !== c.ins[ii]) snvs.push(normalize(seq, { pos: c.pos + di, del: c.del[di], ins: c.ins[ii] }));
        }
        if (snvs.length && snvs.length <= 3) tryVars(snvs, true);
      }
    }
    for (let p = Math.max(A + 1, lo - 8); p <= Math.min(B - 1, hi + 8); p++) {
      if (delta < 0) tryCandidate({ pos: p, del: seq.slice(p, p - delta), ins: '' });
      else if (delta > 0) {
        tryCandidate({ pos: p, del: '', ins: seq.slice(p - delta, p) });
        const ins = inferInsert(p, delta);
        if (ins) tryCandidate({ pos: p, del: '', ins });
      }
    }
    const di = delinsSearch(lo, hi, delta, others, from, to);
    if (di && di.score > best.score + opt.delinsMinGain) best = { vars: [di.v], score: di.score };
    if (best.original) { kept.push(...cluster); continue; }
    for (const c of cluster) calls.delete(c.key);
    for (const v of best.vars) kept.push(addCall(v));
  }

  // Double pic isolé dans une zone propre : c'est une substitution, même si une étape précédente l'a perdue
  // (allèle 2 mal aligné près d'une extrémité brouillée, appels effacés par un faux décalage).
  // Sauf si toute la lecture est décalée : l'allèle muté, faible, y laisse des doubles pics épars.
  seqCols.forEach((c, i) => {
    if (partial || !c.mixed || i < opt.edge || i + opt.edge >= seqCols.length) return;
    const x = prof[c.q];
    if (c.ref !== x.primary && c.ref !== x.secondary) return;
    const v = normalize(seq, { pos: winStart + c.t, del: c.ref, ins: c.ref === x.primary ? x.secondary : x.primary });
    if (!calls.has(variantKey(v)) && model.isolatedSnv(v, kept)) addCall(v);
  });

  // SNV de l'allèle 2 : conservés seulement s'ils améliorent l'ajustement, compte tenu des indels
  // retenus (en aval d'un indel, les discordances de séparation imitent des SNV).
  for (const c of [...calls.values()]) {
    if (c.type !== 'snv' || c.alleles.includes(1)) continue;
    const others = kept.filter(k => k !== c);
    const gain = fit([...others, c], c.pos - 10, c.pos + 11) - fit(others, c.pos - 10, c.pos + 11);
    if (gain < 1 && !model.isolatedSnv(c, others)) calls.delete(c.key);
  }

  return partial;
}

/** Génotype, fraction allélique et contrôles de cohérence d'un appel. */
function assess(call, seqCols, prof, opt, reverse) {
  const both = call.alleles.includes(1) && call.alleles.includes(2);
  // L'allèle 1 suit la référence dès qu'elle est visible : un indel propre à l'allèle 1 est un artefact
  // de séparation (les indels hétérozygotes composites ne sont pas résolus par cette approche).
  if (!both && !call.alleles.includes(2) && call.type !== 'snv') return null;
  const genotype = both ? 'homozygote' : 'hétérozygote';
  const out = {
    pos: call.pos, del: call.del, ins: call.ins, type: call.type, key: call.key,
    genotype, alleleFraction: null, evidence: '', flags: [],
  };

  if (call.type === 'snv') {
    const col = call.cols[0];
    if (!col) return null;
    const x = prof[col.q];
    const alt = h(x, call.ins), wt = h(x, call.del);
    if (both) {
      if (col.mixed) out.flags.push('pic secondaire présent');
      out.alleleFraction = alt / Math.max(1, alt + wt);
    } else {
      // Un SNV hétérozygote doit correspondre à un vrai double pic, nettement au-dessus du bruit de fond
      // local (estimé par le 3e canal des positions voisines).
      if (!col.mixed) {
        // Référence à peine visible sous un pic alternatif dominant, dans une région non mixte
        // (hors zone décalée par un indel hétérozygote) : homozygote probable.
        if (x.primary !== call.ins) return null;
        const i = seqCols.indexOf(col);
        const around = seqCols.slice(Math.max(0, i - 10), i + 11);
        if (around.filter(c => c.mixed).length > 0.2 * around.length) return null;
        out.genotype = 'homozygote';
        out.flags.push('signal résiduel de la référence');
        out.alleleFraction = alt / Math.max(1, alt + wt);
        out.evidence = `rapport des pics ${x.ratio.toFixed(2)}`;
        return out;
      }
      const near = prof.slice(Math.max(0, col.q - 10), col.q + 11).map(y => y.h.slice().sort((a, b) => b - a)[2]).sort((a, b) => a - b);
      const background = near[Math.floor(near.length / 2)] || 0;
      if (Math.min(alt, wt) < opt.snrMin * background) return null;
      out.alleleFraction = alt / Math.max(1, alt + wt);
      if (!call.alleles.includes(2)) out.flags.push('aucun allèle de référence');
      // Pic secondaire de la même base que le voisin : possible traînée du pic adjacent.
      const i = seqCols.indexOf(col);
      if ([seqCols[i - 1], seqCols[i + 1]].some(c => c?.a1 === call.ins) && x.ratio < 0.6) out.flags.push('même base que le pic voisin (traînée possible)');
    }
    out.evidence = `rapport des pics ${x.ratio.toFixed(2)}`;
    return out;
  }

  // Délétion-insertion de même longueur (substitutions contiguës) : rien n'est décalé, chaque base
  // changée se juge comme une substitution (double pic net au-dessus du bruit de fond).
  if (call.type === 'delins' && call.del.length === call.ins.length) {
    const fr = [];
    for (let i = 0; i < call.del.length; i++) {
      if (call.del[i] === call.ins[i]) continue;
      const col = call.cols[i];
      if (!col) return null;
      const x = prof[col.q], alt = h(x, call.ins[i]), wt = h(x, call.del[i]);
      if (!both) {
        if (!col.mixed) return null;
        const near = prof.slice(Math.max(0, col.q - 10), col.q + 11).map(y => y.h.slice().sort((a, b) => b - a)[2]).sort((a, b) => a - b);
        if (Math.min(alt, wt) < opt.snrMin * (near[Math.floor(near.length / 2)] || 0)) return null;
      }
      fr.push(alt / Math.max(1, alt + wt));
    }
    if (!fr.length) return null;
    out.alleleFraction = fr.reduce((a, b) => a + b, 0) / fr.length;
    out.evidence = `${fr.length} double(s) pic(s) contigu(s)`;
    return out;
  }

  // Indels et délétions-insertions.
  const anchor = call.qFirst === Infinity ? call.qAfter : call.qFirst;
  const window = (a, b) => {
    const cs = seqCols.slice(Math.max(0, a), Math.max(0, b));
    return cs.length ? cs.filter(c => c.mixed).length / cs.length : 0;
  };
  const span = (a, b) => Math.max(0, Math.min(seqCols.length, b) - Math.max(0, a));
  // « Avant » / « après » dans le sens de lecture : une lecture Reverse parcourt la référence à l'envers.
  const up = [anchor - opt.flank, anchor - 2], down = [call.qAfter + 2, call.qAfter + 2 + opt.flank];
  let [pre, post] = reverse ? [down, up] : [up, down];
  const bp = call.bpIndex;
  if (Number.isInteger(bp) && bp >= 0) {
    // Fenêtres de part et d'autre du point de rupture visible, dans le sens de lecture.
    [pre, post] = reverse ? [[bp + 1, bp + 1 + opt.flank], [bp - opt.flank + 1, bp + 1]] : [[bp - opt.flank, bp], [bp, bp + opt.flank]];
  }
  const before = window(...pre);
  const after = window(...post);
  out.mixedBefore = before;
  out.mixedAfter = after;
  if (both) {
    out.evidence = `lecture homogène (${Math.round(100 * after)} % de pics mixtes après)`;
    if (after > 0.3) out.flags.push('signal mixte inattendu après le variant');
    return out;
  }
  // Un indel hétérozygote décale un allèle : le signal devient mixte en aval, sur une longueur suffisante.
  if (span(...post) < 0.8 * opt.flank) return null;
  if (after - before < opt.minMixedGain || after < 0.3) return null;
  const frac = [];
  for (const c of seqCols.slice(Math.max(0, post[0]), Math.max(0, post[1]))) {
    if (c.a1 === c.a2) continue;
    const x = prof[c.q], a = h(x, c.a2), b = h(x, c.a1);
    frac.push(a / Math.max(1, a + b));
  }
  out.alleleFraction = frac.length ? frac.reduce((s, v) => s + v, 0) / frac.length : null;
  out.evidence = `pics mixtes : ${Math.round(100 * before)} % avant → ${Math.round(100 * after)} % après (sens de lecture)`;
  return out;
}

/**
 * Forme « miroir » d'une délétion ou d'une duplication : quand une lecture commence dans la zone
 * décalée, son alignement peut suivre l'allèle muté ; l'allèle de référence y apparaît alors comme
 * l'indel inverse (une délétion de X se lit comme une duplication de X, et réciproquement).
 */
function mirrorOf(v, seq) {
  if (v.type === 'del') return normalize(seq, { pos: v.pos + v.del.length, del: '', ins: v.del });
  if (v.type === 'dup') return normalize(seq, { pos: v.pos - v.ins.length, del: v.ins, ins: '' });
  return null;
}

/**
 * Le signal d'une lecture qui n'a pas appelé le variant est-il mieux expliqué avec lui ?
 * Retourne le gain d'ajustement (forme directe ou miroir), ou null si la lecture n'est pas informative.
 */
export function modelSupport(r, v, seq) {
  const end = v.pos + v.del.length;
  if (v.type === 'snv') {
    if (r.refStart + 5 > v.pos + 1 || r.refEnd - 5 < v.pos + 1) return null;
  } else if (r.strand === '+' ? r.refEnd < end + 20 : r.refStart > v.pos - 20) {
    return null; // un indel ne se voit qu'en aval, dans le sens de lecture
  }
  // Modèle de la lecture : ses propres variants hétérozygotes. Pour tester une substitution, on garde
  // aussi les indels voisins (ex. substitution en tête d'une série de A raccourcie) : sans eux, la
  // lecture est mal décalée autour de la substitution. On écarte seulement ce qui occupe la même base.
  const own = r.variants.filter(x => x.genotype === 'hétérozygote' && (v.type === 'snv'
    ? !(x.pos <= v.pos && v.pos < x.pos + Math.max(1, x.del.length)) && x.key !== v.key
    : x.pos + x.del.length < v.pos - 3 || x.pos > end + 3));
  if (r.partial && v.type === 'snv') own.push(r.partial); // lecture entièrement décalée : le décalage fait partie du modèle
  const base = r.explain(own);
  const gains = [v, mirrorOf(v, seq)].filter(Boolean).map(x => r.explain([...own, x]) - base);
  const alone = v.type === 'snv' ? r.isolatedGain?.(v) ?? null : null;
  if (alone !== null) gains.push(alone);
  return Math.max(...gains);
}

/**
 * Regroupe les appels de plusieurs lectures (ex. Forward + Reverse).
 * Un variant est « confirmé F/R » s'il est appelé sur les deux brins, ou si l'autre brin, sans
 * l'avoir appelé (lecture commençant dans la zone décalée, signal faible), est nettement mieux
 * expliqué avec lui.
 */
export function mergeCalls(results, ref = null) {
  const merged = new Map();
  for (const r of results) {
    // Substitutions contiguës réunies par une lecture : comparées base par base à l'autre lecture, puis
    // réunies à nouveau par joinNeighbours si les lectures concordent.
    const split = v => (r.reference && v.genotype === 'hétérozygote' && v.type === 'delins' && v.del.length === v.ins.length
      && [...v.del].every((b, i) => b !== v.ins[i])
      ? [...v.del].map((b, i) => {
        const x = { ...v, pos: v.pos + i, del: b, ins: v.ins[i], type: 'snv' };
        return { ...x, key: variantKey(x), names: hgvsNames(x, r.reference) };
      }) : [v]);
    for (const v of r.variants.flatMap(split)) {
      const m = merged.get(v.key) || { ...v, reads: [], strands: new Set(), supportedBy: [] };
      m.reads.push({ name: r.name, strand: r.strand, genotype: v.genotype, alleleFraction: v.alleleFraction, evidence: v.evidence, flags: v.flags, readBase: v.readBase, result: r });
      m.strands.add(r.strand);
      merged.set(v.key, m);
    }
  }
  ref = ref ?? results[0]?.reference ?? null;
  const seq = ref?.seq ?? results[0]?.refSeq;

  // Placements concurrents d'un même indel (même bilan de longueur, à moins de 10 nt) : on garde celui
  // qui explique le mieux l'ensemble des lectures informatives.
  const net = v => v.ins.length - v.del.length;
  const indels = [...merged.values()].filter(m => m.type !== 'snv');
  // Les lectures qui avaient choisi l'autre placement soutiennent le placement retenu.
  const absorb = (winner, v) => {
    for (const x of v.reads) {
      if (!winner.reads.some(w => w.result === x.result)) {
        winner.reads.push({ ...x, flags: [...x.flags, `placement initial ${x.result.variants.find(y => y.key === v.key)?.names.g.split(':')[1] ?? ''}`] });
        winner.strands.add(x.strand);
      }
    }
    merged.delete(v.key);
  };
  if (seq) preferSimpleIndels(merged, indels, absorb);
  for (const a of indels) {
    if (!merged.has(a.key)) continue;
    const rivals = indels.filter(b => merged.has(b.key) && net(b) === net(a) && Math.abs(b.pos - a.pos) <= 10);
    if (rivals.length < 2 || !seq) continue;
    const total = v => results.reduce((sum, r) => {
      if (!r.explain || modelSupport(r, v, seq) === null) return sum;
      const own = r.variants.filter(x => x.genotype === 'hétérozygote' && !rivals.some(rv => rv.key === x.key));
      return sum + Math.max(...[v, mirrorOf(v, seq)].filter(Boolean).map(x => r.explain([...own, x])));
    }, 0);
    const scored = rivals.map(v => ({ v, score: total(v) })).sort((x, y) => y.score - x.score);
    const winner = scored[0].v;
    for (const { v } of scored.slice(1)) absorb(winner, v);
  }

  // Un indel et sa forme miroir (délétion de X / duplication de X au même endroit) expliquent le même
  // signal : on garde celui appelé par une lecture dont l'alignement n'a pas de gap à cet endroit
  // (un gap y signale un alignement qui a suivi l'allèle muté).
  if (seq) {
    const gapNear = (r, v) => r.cols.some(c => (c.q === null || c.t === null) && Math.abs(r.winStart + (c.t ?? c.gapT) - v.pos) <= 15);
    for (const a of [...merged.values()]) {
      const mirror = mirrorOf(a, seq);
      const b = mirror && merged.get(variantKey(mirror));
      if (!b || !merged.has(a.key)) continue;
      const doubtful = v => v.reads.filter(x => gapNear(x.result, v)).length - v.reads.filter(x => !gapNear(x.result, v)).length;
      const [keep, drop] = doubtful(a) <= doubtful(b) ? [a, b] : [b, a];
      for (const x of drop.reads) if (!keep.reads.some(w => w.result === x.result)) {
        keep.reads.push({ ...x, flags: [...x.flags, `forme miroir ${drop.names.g.split(':')[1]} écartée`] });
        keep.strands.add(x.strand);
      }
      merged.delete(drop.key);
    }
  }

  if (ref) resolveRepeatRegions(merged, results, ref);
  if (ref) joinNeighbours(merged, ref, results);
  if (ref) splitNeighbours(merged, results, ref);

  const out = [];
  for (const m of merged.values()) {
    const missing = [];
    for (const r of results) {
      if (m.reads.some(x => x.result === r) || m.resolvedBy?.has(r)) continue;
      const gain = seq && r.explain ? modelSupport(r, m, seq) : null;
      if (gain === null) continue;
      const strong = m.type === 'snv' ? 2 : 20;
      if (gain >= strong) { m.supportedBy.push({ name: r.name, strand: r.strand, gain }); m.strands.add(r.strand); }
      else if (gain <= -strong / 2 || m.type !== 'snv') missing.push(r);
    }
    const genotypes = new Set(m.reads.map(x => x.genotype));
    out.push({
      ...m,
      genotype: genotypes.size === 1 ? [...genotypes][0] : 'discordant',
      status: m.strands.size === 2 ? 'confirmé F/R' : missing.length ? 'non retrouvé sur l’autre lecture' : 'une seule lecture',
      missing: missing.map(r => r.name),
    });
  }
  return out.sort((a, b) => a.pos - b.pos);
}

/**
 * Délétion-insertion appelée par une lecture, indel simple de même bilan appelé par l'autre, au même
 * endroit : autour d'une rupture, le séquenceur peut ajouter ou oublier un pic ; la lecture concernée est
 * alors décalée sur quelques bases et son indel, simple, s'écrit à tort en délétion-insertion (ex. BRCA2
 * c.1929del, net sur la Reverse, lu c.1934_1944delinsAGAAGCTGTT sur la Forward). L'ajustement de cette
 * lecture ne peut pas servir d'arbitre : c'est elle qui est décalée. On suit donc la lecture la plus
 * fidèle à son propre appel ; l'indel simple l'emporte s'il s'agit de celle qui l'a appelé.
 */
function preferSimpleIndels(merged, indels, absorb) {
  const net = v => v.ins.length - v.del.length, end = v => v.pos + v.del.length;
  // « Indel + une substitution » (splitSnvFromIndel) : jugé à part, substitution comprise, par splitNeighbours.
  for (const d of indels.filter(m => m.type === 'delins' && net(m) !== 0 && !splitSnvFromIndel(m))) {
    const near = indels.filter(s => s.type !== 'delins' && merged.has(s.key) && net(s) === net(d)
      && s.pos <= end(d) + 10 && end(s) >= d.pos - 10);
    for (const s of near) {
      const lo = Math.min(d.pos, s.pos) - 30, hi = Math.max(end(d), end(s)) + 30;
      const fit = (x, v) => {
        const own = x.result.variants.filter(y => y.genotype === 'hétérozygote' && (end(y) < lo + 20 || y.pos > hi - 20));
        return x.result.explainAt([...own, v], lo, hi);
      };
      const simple = s.reads.filter(x => x.result.explainAt && !d.reads.some(y => y.result === x.result));
      const complex = d.reads.filter(x => x.result.explainAt);
      if (!simple.length || !complex.length) continue;
      const best = Math.max(...simple.map(x => fit(x, s)));
      if (simple.every(x => fit(x, s) > fit(x, d)) && best >= Math.max(...complex.map(x => fit(x, d)))) { absorb(s, d); break; }
    }
  }
}

/**
 * Événements hétérozygotes voisins du même allèle, décrits ensemble quand c'est plus juste : contigus
 * (aucune base intacte entre eux) → une délétion-insertion (HGVS ; ex. c.100A>T + c.101C>G →
 * c.100_101delinsTG) ; ou équivalents à un seul variant simple → ce variant. Des événements séparés par
 * au moins une base intacte et sans écriture simple commune restent décrits séparément (ex. un
 * polymorphisme en cis à 2 nt d'une délétion : splitNeighbours).
 * Des substitutions contiguës ne sont réunies que si les lectures concordent : quand une lecture montre
 * l'une et contredit l'autre, elles ne sont pas sur le même allèle (l'une est souvent la traînée d'un pic
 * voisin). Ex. BRCA2 c.7977-7C>G, vraie sur les deux brins, ne doit pas absorber deux faux doubles pics de
 * la Forward en c.7977-9_7977-7delinsACG « confirmé F/R ».
 */
function joinNeighbours(merged, ref, results = []) {
  const seq = ref.seq;
  // Une substitution contredite par une lecture : même seuil que « non retrouvé sur l'autre lecture ».
  const shows = (r, m) => m.reads.some(x => x.result === r);
  const contradicts = (r, m) => {
    if (shows(r, m) || !r.explain) return false;
    const gain = modelSupport(r, m, seq);
    return gain !== null && gain <= -1;
  };
  const concordant = g => g.some(m => m.type !== 'snv')
    || !results.some(r => g.some(m => shows(r, m)) && g.some(m => contradicts(r, m)));
  const het = m => m.reads.every(x => x.genotype === 'hétérozygote') && (m.reads.length || m.supportedBy.length);
  const end = m => m.pos + m.del.length;
  const list = [...merged.values()].filter(het).sort((a, b) => a.pos - b.pos);
  // Écriture combinée d'un groupe d'événements (même allèle) : variant normalisé, ou null.
  const combine = g => {
    const from = g[0].pos, to = Math.max(...g.map(end));
    const hap = applyVariants(seq, g, from, to);
    if (hap === null) return null;
    const v = normalize(seq, { pos: from, del: seq.slice(from, to), ins: hap });
    return v.del.length || v.ins.length ? v : null;
  };
  // Groupes d'événements voisins (au plus 10 nt entre eux). Un groupe est réuni s'il est contigu (→
  // délétion-insertion, HGVS), ou si, ensemble, ses événements ne sont qu'UN variant simple — substitution,
  // délétion, insertion ou duplication : la description la plus simple de l'allèle l'emporte (ex. BRCA2
  // c.6405C>A + c.6407_6411del = c.6405_6409del). Sinon, chacun reste décrit séparément.
  const near = [];
  for (const m of list) {
    const g = near.at(-1);
    if (g && m.pos >= Math.max(...g.map(end)) && m.pos - Math.max(...g.map(end)) <= 10) g.push(m);
    else near.push([m]);
  }
  const groups = [];
  for (const g of near) {
    let i = 0;
    while (i < g.length) {
      // Plus long groupe à partir de i qui se réunit ; à défaut, l'événement reste seul.
      let taken = 1, v = null;
      for (let j = g.length; j > i + 1; j--) {
        const sub = g.slice(i, j), c = combine(sub);
        const contiguous = sub.every((m, k) => k === 0 || m.pos === end(sub[k - 1]));
        if (c && (contiguous || c.type !== 'delins') && concordant(sub)) { taken = j - i; v = c; break; }
      }
      if (v) groups.push({ g: g.slice(i, i + taken), v });
      i += taken;
    }
  }
  for (const { g, v } of groups) {
    const template = g.find(m => m.type !== 'snv') || g[0];
    const key = variantKey(v);
    const entry = {
      ...template, ...v, key, names: hgvsNames(v, ref),
      reads: [], strands: new Set(), supportedBy: [], resolvedBy: new Set(),
    };
    for (const m of g) {
      for (const x of m.reads) if (!entry.reads.some(w => w.result === x.result)) entry.reads.push({ ...x, flags: [...(x.flags || []), `réunit ${g.map(y => y.names.g.split(':')[1]).join(' + ')}`] });
      for (const x of m.supportedBy) if (!entry.supportedBy.some(w => w.name === x.name)) entry.supportedBy.push(x);
      for (const s of m.strands) entry.strands.add(s);
      for (const r of m.resolvedBy || []) entry.resolvedBy.add(r);
      merged.delete(m.key);
    }
    // Une lecture qui appelle l'ensemble ne le « soutient » pas en plus.
    entry.supportedBy = entry.supportedBy.filter(x => !entry.reads.some(w => w.name === x.name));
    merged.set(key, entry);
  }
}

/**
 * Délétion-insertion qui s'écrit exactement comme UN indel simple + UNE substitution séparés par au
 * moins une base intacte (ex. MSH6 c.3968_3980delinsGTG = c.3968T>G + c.3971_3980del) : décrite par
 * ces deux événements, en cis. La substitution est souvent un polymorphisme connu, et l'indel doit
 * garder le nom sous lequel il figure dans les bases de données et la littérature.
 */
function splitSnvFromIndel(v) {
  const seg = v.del, alt = v.ins, d = seg.length, k = alt.length, L = Math.abs(d - k);
  if (!L || !d) return null;
  for (let i = 0; i < d; i++) {
    for (const b of DNA) {
      if (b === seg[i]) continue;
      const s2 = seg.slice(0, i) + b + seg.slice(i + 1);
      if (d > k) {
        for (let j = 0; j + L <= d; j++) {
          if ((i < j ? j - i - 1 : i - (j + L)) < 1) continue; // au moins une base intacte entre les deux
          if (s2.slice(0, j) + s2.slice(j + L) === alt) {
            return [{ pos: v.pos + i, del: seg[i], ins: b }, { pos: v.pos + j, del: seg.slice(j, j + L), ins: '' }];
          }
        }
      } else {
        for (let j = 0; j <= d; j++) {
          if ((i < j ? j - 1 - i : i - j) < 1) continue;
          if (alt.slice(0, j) === s2.slice(0, j) && alt.slice(j + L) === s2.slice(j)) {
            return [{ pos: v.pos + i, del: seg[i], ins: b }, { pos: v.pos + j, del: '', ins: alt.slice(j, j + L) }];
          }
        }
      }
    }
  }
  return null;
}

function splitNeighbours(merged, results, ref) {
  const seq = ref.seq;
  const usable = results.filter(r => r.explain && r.quality?.verdict !== 'illisible');
  for (const m of [...merged.values()]) {
    if (m.type !== 'delins') continue;
    const parts = splitSnvFromIndel(m);
    if (!parts) continue;
    const vs = parts.map(x => normalize(seq, x));
    if (vs.some(x => !x.del.length && !x.ins.length)) continue;
    const snv = vs.find(x => x.type === 'snv'), indel = vs.find(x => x !== snv);
    if (!snv || !indel) continue;
    merged.delete(m.key);
    // La substitution n'est pas prise sur parole : elle doit se voir sur une lecture où sa position est
    // « propre », c'est-à-dire lue AVANT l'indel dans le sens de lecture (Forward : en amont ; Reverse : en
    // aval). Après l'indel, les deux allèles sont décalés et superposés : un léger écart de hauteur de pic
    // peut y faire préférer à tort « indel + une base changée » (cas MSH6 : c.3968T>G inventé sur la Reverse,
    // alors que la Forward montre un T seul).
    const before = r => (r.strand === '+' ? snv.pos < indel.pos : snv.pos >= indel.pos + indel.del.length);
    const covering = usable.filter(r => r.refStart + 5 <= snv.pos + 1 && r.refEnd - 5 >= snv.pos + 1);
    // Gain de la substitution sur chaque lecture, l'indel étant dans le modèle (sans lui, la lecture serait
    // mal décalée et la substitution jugée à tort) ; les autres variants de la lecture hors de la zone aussi.
    const lo = m.pos, hi = m.pos + m.del.length;
    const gainOf = r => {
      const own = r.variants.filter(x => x.genotype === 'hétérozygote' && (x.pos + Math.max(1, x.del.length) <= lo - 3 || x.pos >= hi + 3));
      return r.explain([...own, indel, snv]) - r.explain([...own, indel]);
    };
    const gains = new Map(covering.map(r => [r, gainOf(r)]));
    const clean = covering.filter(before);
    // Contredite = le modèle s'ajuste nettement moins bien avec elle (gain < −1) sur toutes les lectures où
    // elle devrait se voir ; un vrai SNP y donne un gain positif, même faible (une seule colonne en jeu).
    const contradicted = clean.length > 0 && clean.every(r => gains.get(r) < -1);
    const names = { snv: hgvsNames(snv, ref), indel: hgvsNames(indel, ref) };
    const sg = names.snv.g.split(':')[1], ig = names.indel.g.split(':')[1];
    const copy = (x, extra) => ({
      ...m, ...x, key: variantKey(x), names: x === snv ? names.snv : names.indel,
      reads: m.reads.map(r => ({ ...r, flags: [...(r.flags || []), extra] })),
      strands: new Set(m.strands), supportedBy: [...m.supportedBy], resolvedBy: new Set(m.resolvedBy || []),
    });
    if (contradicted) {
      // Contredite là où elle devrait se voir nettement : écartée, l'indel reste seul.
      const why = clean.map(r => r.name).join(', ');
      merged.set(variantKey(indel), copy(indel, `écriture ${m.names.g.split(':')[1]} écartée : ${sg} absent sur ${why}, où cette position est lue avant l'indel`));
      continue;
    }
    merged.set(variantKey(indel), { ...copy(indel, `en cis (même allèle) avec ${sg}`), cis: sg });
    // La substitution n'est « appelée » que par les lectures qui la montrent ; les autres sont réévaluées
    // ensuite comme pour tout variant (soutien par modélisation, ou non retrouvé).
    const e = copy(snv, `en cis (même allèle) avec ${ig}`);
    if (covering.length) {
      const shows = covering.filter(r => gains.get(r) > 0);
      e.reads = e.reads.filter(x => shows.includes(x.result));
      e.supportedBy = shows.filter(r => !e.reads.some(x => x.result === r)).map(r => ({ name: r.name, strand: r.strand, gain: gains.get(r) }));
      e.strands = new Set([...e.reads.map(x => x.strand), ...e.supportedBy.map(x => x.strand)]);
      e.resolvedBy = new Set(covering); // déjà jugée sur chaque lecture qui la couvre
    }
    e.cis = ig;
    merged.set(e.key, e);
  }
}

/**
 * Indels dans une répétition (série d'une même base) : résolution conjointe guidée par la référence.
 * Dans une série, une substitution voisine et l'indel peuvent s'écrire de plusieurs façons, et chaque
 * lecture peut en retenir une différente (ou perdre la substitution). La référence donne les bornes de
 * la série ; on énumère les allèles mutés possibles — l'indel seul, l'indel + une substitution sur la
 * série ou ses bords, une insertion d'une autre base aux bords — et l'on garde celui qui explique le
 * mieux toutes les lectures ensemble. Les écritures donnant la même séquence ne sont testées qu'une fois
 * (la première rencontrée, indel au plus 3′, suit la convention HGVS).
 */
function resolveRepeatRegions(merged, results, ref) {
  const seq = ref.seq;
  const usable = results.filter(r => r.explainAt && r.quality?.verdict !== 'illisible');
  const done = new Set();
  const net = v => v.ins.length - v.del.length;
  // Seuls les indels simples (délétion, insertion, duplication) : une délétion-insertion n'est pas un
  // changement de longueur d'une série, et ses bases insérées ne figurent pas parmi les écritures testées.
  for (const seed of [...merged.values()].filter(m => m.type !== 'snv' && m.type !== 'delins' && m.genotype !== 'homozygote')) {
    if (!merged.has(seed.key) || done.has(seed.key)) continue;
    const d = net(seed);
    if (!d || Math.abs(d) > 10) continue;
    // Série de la base concernée autour de chaque indel (au moins ±3 nt de contexte) ; la zone réunit
    // les séries voisines portant un appel (ex. substitution à la jonction d'une série de G et de C).
    const runOf = v => {
      const b = (v.del || v.ins)[0];
      let l = v.pos, r = v.pos + v.del.length;
      while (l > 0 && seq[l - 1] === b) l--;
      while (r < seq.length && seq[r] === b) r++;
      return [l, r];
    };
    let [left, right] = runOf(seed);
    if (right - left < 3) continue; // pas de répétition : rien d'ambigu
    for (const m of merged.values()) {
      if (m === seed || m.pos < left - 30 || m.pos > right + 30) continue;
      const [l, r] = m.type === 'snv' ? [m.pos, m.pos + 1] : runOf(m);
      left = Math.min(left, l); right = Math.max(right, r);
    }
    const base = (seed.del || seed.ins)[0];
    const lo = left - 3, hi = right + 3, L = lo - 60, H = hi + 60, A = lo - 40, B = hi + 40;
    const inRegion = m => m.pos + Math.max(1, m.del.length) > lo && m.pos < hi;
    const region = [...merged.values()].filter(inRegion);
    const covering = usable.filter(r => r.refStart <= lo && r.refEnd >= hi);
    if (!covering.length) continue;
    const own = r => r.variants.filter(x => x.genotype === 'hétérozygote' && !inRegion(x));
    const score = vars => covering.reduce((sum, r) => sum + r.explainAt([...own(r), ...vars], L, H), 0);
    const hapOf = vars => { try { return applyVariants(seq, vars, A, B); } catch { return null; } };

    const seen = new Set();
    let best = null;
    const consider = vars => {
      const hap = hapOf(vars);
      if (hap === null || seen.has(hap)) return;
      seen.add(hap);
      const sc = score(vars);
      if (!best || sc > best.score) best = { vars, score: sc };
    };
    const indelAt = p => (d < 0 ? { pos: p, del: seq.slice(p, p - d), ins: '' } : { pos: p, del: '', ins: seq.slice(p - d, p) });
    const sorted = vars => vars.sort((x, y) => x.pos - y.pos);
    // Indel au plus 3′ d'abord : parmi des écritures équivalentes, c'est la convention HGVS.
    for (let p = right - Math.max(0, -d); p >= left; p--) {
      const ind = indelAt(p);
      consider([ind]);
      for (let q = lo; q < hi; q++) {
        if (ind.del.length && q >= p && q < p + ind.del.length) continue;
        for (const b of DNA) if (b !== seq[q]) consider(sorted([ind, { pos: q, del: seq[q], ins: b }]));
      }
    }
    // Insertion d'une autre base (ou de plusieurs) aux bords de la série.
    if (d > 0) for (let p = left; p <= right; p++) if (p === left || p === right || seq[p] !== seq[p - 1]) for (const b of DNA) if (b !== base) consider([{ pos: p, del: '', ins: b.repeat(d) }]);
    if (!best) continue;

    // Remplacement des appels de la zone par l'allèle retenu, si celui-ci explique au moins aussi bien.
    const reads = region.flatMap(m => m.reads);
    const template = region.find(m => m.type !== 'snv') || seed;
    for (const m of region) { merged.delete(m.key); done.add(m.key); }
    for (const raw of best.vars) {
      const v = normalize(seq, raw);
      const key = variantKey(v);
      done.add(key);
      const entry = {
        ...template, ...v, key, names: hgvsNames(v, ref), genotype: 'hétérozygote',
        reads: [], strands: new Set(), supportedBy: [], resolvedBy: new Set(),
        evidence: template.evidence, flags: [],
      };
      // Lectures : celles qui avaient appelé un événement de la zone, et celles que l'allèle retenu
      // explique nettement mieux que l'absence de variant.
      for (const r of covering) {
        const gain = r.explainAt([...own(r), ...best.vars], L, H) - r.explainAt(own(r), L, H);
        const called = reads.find(x => x.result === r);
        if (called) {
          entry.reads.push({ ...called, flags: [...(called.flags || []), 'zone répétée : résolu avec les deux lectures'], readBase: called.readBase });
          entry.strands.add(r.strand);
          entry.resolvedBy.add(r);
        } else if (gain >= (v.type === 'snv' ? 2 : 20)) {
          entry.supportedBy.push({ name: r.name, strand: r.strand, gain });
          entry.strands.add(r.strand);
          entry.resolvedBy.add(r);
        }
      }
      if (!entry.reads.length && !entry.supportedBy.length) continue;
      merged.set(key, entry);
    }
  }
}
export { joinNeighbours as _joinNeighbours }; // pour les tests
