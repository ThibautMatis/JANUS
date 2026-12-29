# Évaluation de JANUS

Outil d'évaluation sur des lots de fichiers `.ab1`, séparé de JANUS. **Cette branche ne doit pas être fusionnée dans `main`** : la version en ligne ne contient pas cet outil.

Ne jamais déposer ici de tableau ou de séquence de patients. Les exemples et le lot d'essai sont fictifs.

## Utilisation

Ouvrir `evaluation-janus.html` dans Chrome ou Edge (double-clic), choisir le dossier des `.ab1`, puis le tableau, vérifier le lot et lancer l'évaluation. La page lit les fichiers sur place ; sa politique de sécurité n'autorise que NCBI, auquel elle demande les références (nom du gène et transcrit).

| Colonne | Contenu |
|---|---|
| N° prelevement | son début (`AB123` pour `AB123-03-001`) figure dans le nom des fichiers ou de leur dossier |
| Gene | `BRCA2 (NM_000059.3)` |
| Mutation | seule la description `c.` est lue |
| Statut detection | `Detecte` ou `NonDetecte` ; tout autre statut écarte la ligne |
| Fichiers (facultatif) | noms exacts des `.ab1`, si le numéro ne suffit pas |
| Autres variants (facultatif) | variants connus, à ne pas compter comme inattendus |

## Règles

- **Même moteur** : `build.js` assemble les modules de `src/` et extrait de `src/app.js` le code du verdict. Un test échoue si ce code n'est plus à jour.
- **Lignes à corriger** (non évaluées) : gène et mutation incohérents, base ou acide aminé de référence différents, fichiers introuvables ou ambigus, statuts contradictoires.
- **Lignes écartées** : statut autre que détecté ou non détecté, événement de plusieurs exons, plusieurs mutations dans la même cellule (la page en donne la liste), indel plus grand que ce que JANUS recherche, doublon, cas ayant servi à la mise au point (numéros saisis dans la page).
- **Plusieurs tableaux** : choisis ensemble, ils forment une seule évaluation. Chacun garde ses colonnes et ses numéros de ligne, notés `T1:12`, `T2:12` ; l'export indique le nom du tableau.
- **Doublons**, y compris d'un tableau à l'autre : même variant pour le même numéro de prélèvement, ou pour des numéros différents associés aux mêmes fichiers.
- **Noms de fichiers** : absents de l'export CSV et de l'impression, car ils peuvent contenir un nom de patient.
- **Lectures contradictoires** : signalées si, sur un même brin, une lecture montre la mutation et une autre non. Le verdict n'est pas modifié.
- **Verdict contesté** : dans le détail d’un cas discordant ou non concluant, on peut choisir les `.ab1` ouverts dans JANUS. La page les compare par leur contenu à ceux de l’évaluation, analyse chaque fichier seul puis réuni aux autres, et affiche le signal mesuré à la position. Le texte obtenu ne contient aucun nom de fichier. Le verdict n’est pas modifié.
- **Reprise** : les résultats sont mémorisés dans le navigateur (`src/journal.js`) et, si un dossier d'enregistrement est choisi, dans son sous-dossier `reprise_janus` (`src/save.js`), sans numéro ni nom de fichier. Le tableau des résultats y est aussi écrit, toutes les 5 minutes puis à la fin ; il contient les numéros de prélèvement. Un cas est refait si la version de JANUS, la ligne, ses fichiers ou les mutations du lot pour ce gène changent.
- **Mutation recherchée** : sensibilité et spécificité sur les cas conclus ; les non concluants sont comptés à part.
- **Sans indiquer la mutation** : part des mutations trouvées et nommées exactement. L'appel des variants est le même dans les deux cas : saisir la mutation ne change que la conclusion quand elle n'est pas trouvée.
- **Contrôles croisés** : mutations des autres prélèvements du même gène, là où la position est lue. Indicatif.
- Intervalles de confiance à 95 % de Wilson.

## Développement

```
node evaluation/build.js                    # dist/evaluation-janus.html
node evaluation/make-demo-lot.js <dossier>  # lot fictif
node --test evaluation/test/*.test.js
```
