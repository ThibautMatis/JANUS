// Enregistrement au fil de l'analyse dans un dossier choisi par l'utilisateur : la mémoire du navigateur peut être
// effacée à l'extinction d'un poste de bureau. Les résultats sont écrits par petits lots, un nouveau fichier à
// chaque fois : une coupure ne peut abîmer que le dernier, et aucun fichier déjà écrit n'est modifié.
// Comme dans journal.js, ces fichiers de reprise ne contiennent ni numéro de prélèvement ni nom de fichier .ab1.

const FOLDER = 'reprise_janus', BATCH = /^resultats_.*\.jsonl$/;

export async function writeFile(dir, name, text) {
  const out = await (await dir.getFileHandle(name, { create: true })).createWritable();
  await out.write(text);
  await out.close(); // le fichier n'apparaît complet qu'ici
}

/**
 * Journal { get, put, count, flush, error } dans le sous-dossier « reprise_janus » de `dir`. Un lot est écrit au plus
 * toutes les `every` ms ; en cas d'échec (partage déconnecté), il est gardé et retenté avec le suivant.
 */
export async function openFolder(dir, { every = 10000, now = () => Date.now() } = {}) {
  const sub = await dir.getDirectoryHandle(FOLDER, { create: true });
  const known = new Map();
  for await (const entry of sub.values()) {
    if (entry.kind !== 'file' || !BATCH.test(entry.name)) continue;
    for (const line of (await (await entry.getFile()).text()).split('\n')) {
      try { const [key, value] = JSON.parse(line); known.set(key, value); } catch { /* ligne vide ou coupée : cas refait */ }
    }
  }
  const run = `${new Date(now()).toISOString().slice(0, 19).replace(/\D/g, '')}_${Math.random().toString(36).slice(2, 6)}`;
  let pending = [], last = now(), n = 0;
  const journal = {
    error: null,
    get: async key => known.get(key),
    count: async () => known.size,
    async put(key, value) {
      known.set(key, value);
      pending.push(JSON.stringify([key, value]));
      if (now() - last >= every) await journal.flush();
    },
    async flush() {
      last = now();
      if (!pending.length) return;
      try {
        await writeFile(sub, `resultats_${run}_${String(n + 1).padStart(5, '0')}.jsonl`, pending.join('\n') + '\n');
        n++;
        pending = [];
        journal.error = null;
      } catch (e) { journal.error = e.message; }
    },
  };
  return journal;
}

/**
 * Réunit la mémoire du navigateur et celle du dossier (l'une ou l'autre peut être null) : un résultat présent d'un
 * seul côté est recopié de l'autre. Un échec de mémorisation n'empêche jamais l'analyse de continuer.
 */
export function bothJournals(browser, folder) {
  const tryOr = async (f, fallback) => { try { return await f(); } catch { return fallback; } };
  return {
    async get(key) {
      const saved = await folder?.get(key);
      if (saved) return saved;
      const value = browser ? await tryOr(() => browser.get(key)) : undefined;
      if (value) await folder?.put(key, value);
      return value;
    },
    async put(key, value) {
      if (browser) await tryOr(() => browser.put(key, value));
      await folder?.put(key, value);
    },
  };
}
