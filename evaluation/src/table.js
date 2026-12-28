// Lecture du tableau des cas : CSV / TSV (UTF-8 ou Windows-1252, comme les exports d'Excel en français)
// ou classeur .xlsx (première feuille). Sans dépendance : rien n'est chargé depuis Internet.

/** Lignes d'un texte délimité ; séparateur deviné sur la première ligne. */
export function parseDelimited(text) {
  text = text.replace(/^\uFEFF/, '');
  const first = text.split(/\r?\n/, 1)[0];
  const sep = [';', '\t', ','].map(s => [s, first.split(s).length]).sort((a, b) => b[1] - a[1])[0][0];
  const rows = [];
  let row = [], cell = '', quoted = false;
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    if (quoted) {
      if (c !== '"') cell += c;
      else if (text[i + 1] === '"') { cell += '"'; i++; } else quoted = false;
    } else if (c === '"' && cell === '') quoted = true;
    else if (c === sep) { row.push(cell); cell = ''; }
    else if (c === '\n') { row.push(cell); rows.push(row); row = []; cell = ''; }
    else if (c !== '\r') cell += c;
  }
  if (cell !== '' || row.length) { row.push(cell); rows.push(row); }
  return rows.map(r => r.map(x => x.trim()));
}

export function decodeText(buffer) {
  try { return new TextDecoder('utf-8', { fatal: true }).decode(buffer); } catch { return new TextDecoder('windows-1252').decode(buffer); }
}

/** Fichiers d'une archive zip : nom → contenu texte (décompressé à la demande). */
function unzip(buffer) {
  const v = new DataView(buffer), files = new Map();
  let end = buffer.byteLength - 22;
  while (end >= 0 && v.getUint32(end, true) !== 0x06054b50) end--;
  if (end < 0) throw new Error('classeur Excel illisible');
  let p = v.getUint32(end + 16, true);
  for (let n = v.getUint16(end + 10, true); n > 0; n--) {
    const method = v.getUint16(p + 10, true), size = v.getUint32(p + 20, true), nameLen = v.getUint16(p + 28, true);
    const at = v.getUint32(p + 42, true);
    const name = new TextDecoder().decode(new Uint8Array(buffer, p + 46, nameLen));
    files.set(name, async () => {
      const start = at + 30 + v.getUint16(at + 26, true) + v.getUint16(at + 28, true);
      const data = new Blob([new Uint8Array(buffer, start, size)]);
      return new Response(method === 0 ? data : data.stream().pipeThrough(new DecompressionStream('deflate-raw'))).text();
    });
    p += 46 + nameLen + v.getUint16(p + 30, true) + v.getUint16(p + 32, true);
  }
  return async name => (files.has(name) ? files.get(name)() : null);
}

const ENTITIES = { lt: '<', gt: '>', amp: '&', quot: '"', apos: "'" };
const unescapeXml = s => s.replace(/&(#x[0-9a-f]+|#\d+|\w+);/gi, (m, e) => (e[0] !== '#' ? ENTITIES[e] ?? m
  : String.fromCodePoint(/^#x/i.test(e) ? parseInt(e.slice(2), 16) : Number(e.slice(1)))));
/** Texte des balises <t> (les annotations phonétiques <rPh> sont ignorées). */
const textOf = xml => [...xml.replace(/<rPh\b[\s\S]*?<\/rPh>/g, '').matchAll(/<t(?:\s[^>]*)?>([\s\S]*?)<\/t>/g)].map(m => unescapeXml(m[1])).join('');

export async function parseXlsx(buffer) {
  const file = unzip(buffer);
  const book = await file('xl/workbook.xml'), rels = await file('xl/_rels/workbook.xml.rels');
  const id = book?.match(/<sheet\s[^>]*r:id="([^"]+)"/)?.[1];
  const rel = [...(rels || '').matchAll(/<Relationship\s[^>]*>/g)].map(m => m[0]).find(x => x.includes(`Id="${id}"`));
  const target = rel?.match(/Target="([^"]+)"/)?.[1];
  const sheet = target && await file(target.startsWith('/') ? target.slice(1) : 'xl/' + target);
  if (!sheet) throw new Error('première feuille du classeur introuvable');
  const shared = [...((await file('xl/sharedStrings.xml')) || '').matchAll(/<si>([\s\S]*?)<\/si>/g)].map(m => textOf(m[1]));
  const rows = [];
  for (const r of sheet.matchAll(/<row\b([^>]*?)(?:\/>|>([\s\S]*?)<\/row>)/g)) {
    const row = [];
    for (const c of (r[2] || '').matchAll(/<c\b([^>]*?)(?:\/>|>([\s\S]*?)<\/c>)/g)) {
      const letters = c[1].match(/\br="([A-Z]+)/)?.[1], type = c[1].match(/\bt="(\w+)"/)?.[1];
      const col = letters ? [...letters].reduce((n, l) => n * 26 + l.charCodeAt(0) - 64, 0) - 1 : row.length;
      const value = (c[2] || '').match(/<v[^>]*>([\s\S]*?)<\/v>/)?.[1] ?? '';
      while (row.length < col) row.push('');
      row[col] = (type === 's' ? shared[Number(value)] ?? '' : type === 'inlineStr' ? textOf(c[2] || '') : unescapeXml(value)).trim();
    }
    const n = Number(r[1].match(/\br="(\d+)"/)?.[1] ?? rows.length + 1);
    while (rows.length < n - 1) rows.push([]); // lignes vides : les numéros de ligne restent ceux d'Excel
    rows.push(row);
  }
  return rows;
}

export async function readTable(file) {
  const buffer = await file.arrayBuffer();
  if (/\.xlsx$/i.test(file.name)) return parseXlsx(buffer);
  if (/\.xls$/i.test(file.name)) throw new Error('ancien format .xls : enregistrez le tableau en .xlsx ou en .csv');
  return parseDelimited(decodeText(buffer));
}
