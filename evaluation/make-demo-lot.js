// Lot fictif pour essayer l'outil (gène, patients et chromatogrammes inventés) :
//   node evaluation/make-demo-lot.js <dossier de sortie>
import { mkdirSync, writeFileSync, readFileSync } from 'node:fs';
import { join } from 'node:path';
import { simulate, writeABIF } from '../test/synth.js';
import { revcomp } from '../src/sequence.js';
import { referenceFromGenBank } from '../src/reference.js';
import { normalize, hgvsNames } from '../src/hgvs.js';

const out = process.argv[2];
if (!out) throw new Error('indiquer le dossier de sortie');
const gb = readFileSync(new URL('../demo/NG_DEMO.gb', import.meta.url), 'utf8');
const ref = referenceFromGenBank(gb, 'NM_DEMO.1');
const seq = ref.seq, A = 1849, B = 2650; // amplicon de l'exon 3
const other = b => 'CGTA'['ACGT'.indexOf(b)];

/** Variant à la position génomique g : [bases supprimées, bases insérées]. */
const V = (g, del, ins = '') => normalize(seq, { pos: g - 1, del: seq.slice(g - 1, g - 1 + del), ins });
const snv = g => V(g, 1, other(seq[g - 1])), dup = (g, n) => normalize(seq, { pos: g - 1 + n, del: '', ins: seq.slice(g - 1, g - 1 + n) });
const wt = seq.slice(A, B);
const mutant = v => (v ? seq.slice(A, v.pos) + v.ins + seq.slice(v.pos + v.del.length, B) : wt);
const name = v => hgvsNames(v, ref).c.split(':')[1];

const HEAD = ['N° prelevement', 'Gene', 'Mutation', 'Statut detection'];
const GENE = 'DEMO1 (NM_DEMO.1)';
const rows = [HEAD];
let seed = 100;
function reads(folder, stem, v, { fraction = 0.5, strands = 'FR', noise = 8 } = {}) {
  mkdirSync(join(out, folder), { recursive: true });
  for (const s of strands) {
    const pair = [wt, mutant(v)].map(a => (s === 'R' ? revcomp(a) : a).slice(20));
    const r = simulate(pair, [1 - fraction, fraction], { seed: seed++, length: 700, noise });
    writeFileSync(join(out, folder, `DEMO1_Ex3_${stem}_30A_${s}.ab1`), Buffer.from(writeABIF({ ...r, sample: stem })));
  }
}
const row = (id, mutation, status, gene = GENE) => rows.push([id, gene, mutation, status]);

mkdirSync(out, { recursive: true });
writeFileSync(join(out, 'NG_DEMO.gb'), gb);
const carriers = [snv(2150), snv(2210), snv(2295), snv(2333), V(2180, 1), V(2240, 2), V(2310, 4), V(2275, 13), V(2260, 35), dup(2200, 1), dup(2320, 4), dup(2255, 8),
  V(2230, 0, 'GATTC'), V(2290, 3, 'CAGTT')];
carriers.forEach((v, i) => { const id = `AA${101 + i}-01-001`; row(id, `GEC ${name(v)}`, 'Detecte'); reads(i % 2 ? 'plaque_1' : 'plaque_2/reprises', i % 3 ? id : id.slice(0, 5), v); });
// Apparentés non porteurs de la mutation familiale.
carriers.slice(0, 8).forEach((v, i) => { const id = `BB${201 + i}-01`; row(id, `GEC ${name(v)}`, 'NonDetecte'); reads('plaque_3', id, i === 7 ? snv(2400) : null); });
// Cas particuliers.
row('CC301-01', `GEC ${name(snv(2300))}`, 'Detecte'); reads('plaque_4', 'CC301-01', snv(2300), { strands: 'F' });
row('CC302-01', `GEC ${name(snv(2260))}`, 'Detecte'); reads('plaque_4', 'CC302-01', null); // erreur volontaire : mutation absente du signal
row('CC303-01', 'GEC c.100del', 'Detecte'); reads('plaque_4', 'CC303-01', null); // position hors de l'amplicon
row('CC304-01', `GEC ${name(snv(2222))}`, 'NonTeste'); reads('plaque_4', 'CC304-01', null);
row('CC305-01', 'GEC DEMO2 Del ex2-3 c.20-?_90+?del p.?', 'Detecte');
row('CC306-01', 'GEC Del ex2-3 c.20-?_90+?del p.?', 'Detecte');
row('CC307-01', 'GEC c.7001_7002delAA p.(Asn2334Hisfs*2)', 'Detecte'); reads('plaque_4', 'CC307-01', null);
row('CC308-01', `GEC ${name(snv(2150))}`, 'Detecte'); row('CC308-02', `GEC ${name(snv(2210))}`, 'NonDetecte'); reads('plaque_4', 'CC308', snv(2150)); // numéro ambigu
row('CC309-01', `GEC ${name(snv(2150))}`, 'Detecte'); // aucun fichier
row('CC310-01', 'négatif', ''); reads('plaque_4', 'CC310-01', null);
row('CC311-01', `GEC ${name(snv(2300))}`, 'Detecte'); reads('plaque_4', 'CC311-01', snv(2300)); reads('plaque_5', 'CC311-01', null, { strands: 'F' }); // deux Forward contradictoires
rows.push(rows[1]); // doublon exact
reads('plaque_4', 'ZZ999-01', null); // fichier sans ligne
writeFileSync(join(out, 'tableau.csv'), Buffer.from(rows.map(r => r.join(';')).join('\r\n'), 'latin1'));
console.log(`${rows.length - 1} lignes dans ${join(out, 'tableau.csv')}`);
