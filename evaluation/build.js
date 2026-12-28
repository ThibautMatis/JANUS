// Assemble l'outil en une seule page, à ouvrir par double-clic : node evaluation/build.js
// (esbuild est téléchargé par npx, et n'est utilisé que pour assembler les modules).
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { execFileSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { fileURLToPath } from 'node:url';
import { appLogicSource } from './extract.js';

const at = p => fileURLToPath(new URL(p, import.meta.url));
const read = p => readFileSync(at(p), 'utf8');

writeFileSync(at('src/app-logic.gen.js'), appLogicSource(read('../src/app.js')));
const js = execFileSync('npx', ['--yes', 'esbuild@0.28.2', at('src/ui.js'), '--bundle', '--format=iife', '--target=es2022', '--charset=utf8'], { encoding: 'utf8', maxBuffer: 1e8 })
  .replace(/<\/script/gi, '<\\/script');
const font = readFileSync(at('../fonts/exo2-latin.woff2')).toString('base64');
const css = read('../style.css').replace('fonts/exo2-latin.woff2', `data:font/woff2;base64,${font}`) + read('page.css');
// Seul NCBI est joignable, et seul le script assemblé ici peut s'exécuter : la page ne peut rien envoyer d'autre.
const hash = createHash('sha256').update(js).digest('base64');
const csp = `<meta http-equiv="Content-Security-Policy" content="default-src 'none'; connect-src https://eutils.ncbi.nlm.nih.gov; img-src data:; font-src data:; style-src 'unsafe-inline'; script-src 'sha256-${hash}'; base-uri 'none'; form-action 'none'">`;
const html = read('page.html').replace('<!--CSP-->', () => csp).replace('/*STYLE*/', () => css).replace('/*SCRIPT*/', () => js);
mkdirSync(at('dist'), { recursive: true });
writeFileSync(at('dist/evaluation-janus.html'), html);
console.log(`dist/evaluation-janus.html : ${Math.round(html.length / 1024)} Ko`);
