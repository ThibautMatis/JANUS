// Résultats mémorisés dans le navigateur au fil de l'analyse, pour reprendre un long lot interrompu.
// Aucun numéro de prélèvement ni nom de fichier n'y figure : un cas est désigné par une empreinte SHA-256, et
// ces champs sont remis à partir du tableau à la relecture.

import { VERSION } from '../../src/version.js';

const DB = 'janus-evaluation', STORE = 'resultats', FORMAT = 1;

const request = r => new Promise((resolve, reject) => { r.onsuccess = () => resolve(r.result); r.onerror = () => reject(r.error); });

/** Empreinte de tout ce dont dépend le résultat : version de JANUS, cas, fichiers, mutations des contrôles croisés. */
export async function caseKey(c, others) {
  const parts = [FORMAT, VERSION, c.id, c.gene, c.ref.accession, c.ref.transcript.id, c.expected, c.mutation, [...c.known].sort(),
    c.reads.map(f => f.path || f.webkitRelativePath || f.name), others.map(o => o.name)];
  const hash = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(JSON.stringify(parts)));
  return [...new Uint8Array(hash)].map(b => b.toString(16).padStart(2, '0')).join('');
}

/** Résultat sans identifiant : fichiers désignés par leur rang, champs du tableau retirés. */
export function strip(r, c) {
  const { case: _, id, line, ...rest } = r;
  const rank = list => list.map(({ name, ...x }) => ({ ...x, file: c.reads.findIndex(f => f.name === name) }));
  return { ...rest, reads: rank(r.reads), failed: rank(r.failed) };
}
export function restore(stored, c) {
  const named = list => list.map(({ file, ...x }) => ({ name: c.reads[file].name, ...x }));
  return { ...stored, id: c.id, line: c.line, case: c, reads: named(stored.reads), failed: named(stored.failed) };
}

/** Journal { get, put, clear }, ou null si le navigateur refuse le stockage (navigation privée). */
export async function openJournal() {
  try {
    const open = indexedDB.open(DB, 1);
    open.onupgradeneeded = () => open.result.createObjectStore(STORE);
    const db = await request(open);
    const store = mode => db.transaction(STORE, mode).objectStore(STORE);
    return {
      get: key => request(store('readonly').get(key)),
      put: (key, value) => request(store('readwrite').put(value, key)),
      clear: () => request(store('readwrite').clear()),
      count: () => request(store('readonly').count()),
    };
  } catch { return null; }
}
