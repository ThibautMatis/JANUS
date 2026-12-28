// Reprend telles quelles, depuis src/app.js, les fonctions de JANUS qui rendent le verdict du variant
// recherché et dessinent les captures. app.js est lié à sa page : on extrait donc le texte des fonctions
// plutôt que de les recopier à la main, pour évaluer exactement le code de la version en ligne.

const FUNCTIONS = ['centerFor', 'equivalentCalls', 'evaluateSought', 'annotationsOf', 'contextFor', 'alteredSpan', 'variantCenter', 'variantCaptures', 'soughtCapture'];
const CONSTANTS = ['READ_VERDICT', 'isRead'];

function cut(source, start, end) {
  const from = source.indexOf(start);
  const to = from < 0 ? -1 : source.indexOf(end, from);
  if (to < 0) throw new Error(`« ${start} » introuvable dans src/app.js : adapter evaluation/extract.js`);
  return source.slice(from, to + end.length).trimEnd();
}

/** Texte du module src/app-logic.gen.js, à partir du texte de src/app.js. */
export function appLogicSource(app) {
  const parts = [
    ...CONSTANTS.map(n => cut(app, `\nconst ${n} = `, ';\n').trimStart()),
    ...FUNCTIONS.map(n => cut(app, `\nfunction ${n}(`, '\n}\n').trimStart()),
  ];
  return `// FICHIER GÉNÉRÉ par evaluation/build.js à partir de src/app.js : ne pas modifier.
import { complement } from '../../src/sequence.js';
import { readEvidence, soughtOutcome } from '../../src/sought.js';
import { snapshot } from '../../src/trace-view.js';
import { mutantBox } from '../../src/mutant.js';
import { proteinName, translate, THREE } from '../../src/protein.js';
import { variantLocation, parseVariantC, variantKey, hgvsNames } from '../../src/hgvs.js';

/** Fonctions de l'interface de JANUS, appliquées à \`state\` au lieu de la page. */
export function appLogic(state) {
  const report = { images: new Map() };
  let soughtText = '';
  const $ = id => (id === 'sought' ? { value: soughtText } : {});
  const renderSought = () => {}, renderVariants = () => {};
  const renderSoughtError = message => { throw new Error(message); };

${parts.join('\n\n')}

  /** Équivaut à saisir \`text\` dans le champ « Variant recherché » ; lève une erreur s'il est invalide. */
  const seek = text => { soughtText = text; evaluateSought(); return state.sought; };
  return { seek, isRead, READ_VERDICT, variantCaptures, soughtCapture };
}
`;
}
