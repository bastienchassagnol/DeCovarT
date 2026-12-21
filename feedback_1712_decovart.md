**Objet : DeCovarT, suites de la réunion du 17 décembre**

Bonjour à tous,

Voici mes retours après notre réunion. Ils complètent ceux de Marielle et mon rétroplanning. J'ai vérifié chaque point sur les sources et intégré le détail au manuscrit (`article/decovart.tex`) et à un nouveau fichier de supplementary information (`article/decovart-appendix.tex`). Ce fichier contient une annexe par figure (A à D) et une annexe E sur les limites et perspectives.

**1. Nom de l'algorithme**

Contrainte retenue : un vrai acronyme, dont chaque lettre est l'initiale d'un mot, qui forme un mot anglais (orthographe britannique) évoquant la séparation, et qui fait apparaître la covariance et la vraisemblance. J'ai vérifié les collisions sur CRAN, Bioconductor, PyPI et PubMed le 20 décembre.

- **PARCEL**, *Proportion Analysis of RNA with Covariance-aware Expression Likelihood*. « To parcel out » signifie répartir en parts. Le nom est libre sur CRAN et Bioconductor et ne correspond à aucun outil dans PubMed. Sur PyPI, il est pris par un outil Python sans rapport.
- **CLEAVE**, *Covariance and Likelihood for Estimating the Apportioning of Variable Expression*. « To cleave » signifie fendre. Le nom est libre sur CRAN et Bioconductor, mais « cleave » désigne aussi le clivage de l'ARN (ribozymes, DNAzymes), source de confusion dans notre domaine.
- **Écartés :**
  - DECANT : déjà pris par un outil single-cell de 2026 (« DECANT: decoupling mechanism from context in single-cell drug perturbation representation »).
  - CLARET : c'est le nom d'un gène de drosophile.
  - TEASE : la vraisemblance n'apparaît pas dans les initiales.
  - CLEFT : il évoque en anglais la fente labiale (« bec-de-lièvre » en français), comme l'a noté Anaïs.

Ma préférence va à PARCEL.

**2. Profil de vraisemblance et théorème de l'enveloppe**

L'affirmation est à préciser.

- Maximiser conjointement sur (c, φ, p) ou maximiser le profil donne le même estimateur. C'est une simple maximisation itérée, sans théorème particulier.
- Le théorème de l'enveloppe (Milgrom et Segal 2002) apporte deux résultats :
  - la dérivée du profil égale la dérivée partielle de la log-vraisemblance en (ĉ, φ̂), puisque ∂ℓ/∂η = 0 en ce point ;
  - la courbure du profil est le complément de Schur de la hessienne. Les intervalles paient donc le prix de l'estimation des deux facteurs d'échelle.

  Ces deux identités sont vérifiées symboliquement sur notre vraisemblance (ledger V65h).
- Il ne justifie pas la reparamétrisation ILR. Celle-ci repose sur l'invariance du maximum de vraisemblance par une bijection (Zehna 1966) et sur la dérivation en chaîne. La contrainte du simplexe est respectée parce que la transformation ILR inverse envoie tout ρ sur des proportions positives de somme 1.
- **Plug-in.** Le package le propose déjà : les arguments `mean_scale` et `variance_scale` déclenchent un ajustement `"fixed_scales"`. Les intervalles sont alors plus étroits, mais une valeur fausse biaise l'estimation, et une valeur estimée ailleurs apporte une incertitude ignorée (voir le point 5). Connaître seulement le nombre de cellules fixerait φ = c²/n ; ce plug-in partiel n'est pas implémenté.

**3. Covariance en grande dimension (G ≥ C_j)**

- **Pseudo-inverse de Moore–Penrose (suggestion d'Elias).** Je confirme ton refus, avec trois arguments plus précis (Masmoudi et Masmoudi 2019, p. 4754–4755) :
  - la densité d'une gaussienne singulière n'existe que sur un sous-espace affine, donc un profil bulk hors de ce sous-espace a une densité nulle ;
  - le rang doit être choisi, et les vraisemblances de rangs différents sont des densités par rapport à des mesures différentes, donc non comparables ;
  - Σ⁺ est discontinue là où le rang chute.

  Tronquer aux C_j − 1 plus grandes valeurs propres change bien le modèle, comme tu le dis.
- **Covariance bulk.** Ton argument (b) est exact : l'image de Σ p_j Σ_j est la somme des images (ledger V65i). La covariance bulk peut donc être inversible alors que chaque covariance par type est singulière. Il faut toutefois Σ_j (C_j − 1) ≥ G, et cela échoue sur chaque face du simplexe.
- **Shrinkage cible D (Schäfer et Strimmer).**
  - Rétrécir la matrice de corrélation vers l'identité (cible A sur gènes standardisés) puis remultiplier par les variances revient exactement à la cible D (ledger V65g). Seuls les termes hors diagonale sont rétrécis, d'un même facteur 1 − λ quelle que soit l'échelle de chaque gène. Ce point est en note de bas de page dans le manuscrit.
  - **Correction :** la définie positivité est garantie dès que λ > 0, et non « dès que λ < 1 », à condition que chaque variance soit positive. Le package impose un plancher aux variances nulles. λ = 1 reste défini positif.

**4. Pourquoi le shrinkage, et pourquoi une grille plutôt que le λ analytique**

- **Paradoxe de Stein** (Schäfer et Strimmer, p. 5) : en grande dimension, le maximum de vraisemblance, asymptotiquement efficace, peut être nettement amélioré. L'erreur quadratique se décompose en biais² + variance (éq. 2) ; un estimateur sans biais ne peut s'améliorer qu'en réduisant sa variance.
- **Équation 3** : λT + (1 − λ)U combine une cible compacte (biais fort, variance faible) avec l'estimateur libre à G(G+1)/2 paramètres.
- **Correction sur l'invariance.** L'argument « invariant par translation mais pas par l'échelle φ » ne tient pas.
  - Le λ analytique se calcule sur les cellules de référence, où φ n'intervient pas.
  - Il est invariant par translation. Pour la cible D, qui travaille sur les corrélations, il est aussi invariant par toute remise à l'échelle gène par gène.
  - Seules les cibles à échelle fixe (cible A) en dépendent (p. 9 et 13 ; ledger V65g).
- **Les bonnes raisons de la grille sur la vraisemblance bulk :**
  - le λ analytique minimise un risque de Frobenius, alors que la vraisemblance bulk utilise l'inverse et le log-déterminant, gouvernés par les petites valeurs propres ;
  - les cellules de référence viennent d'une autre plateforme et d'une autre profondeur ;
  - choisir λ par la vraisemblance des données est la voie empirical Bayes que Schäfer et Strimmer citent eux-mêmes (p. 7).
- Le bootstrap sur les bulks n'a pas de sens avec 3 réplicats par bras : il ne prend que 10 valeurs distinctes.

**5. Intervalles de confiance trop optimistes : pourquoi**

- **(i) Le shrinkage déplace l'estimation.**
  - J'ai vérifié la formule du score attendu de la note de méthodes, E[s_r] = m_rᵀWb + ½ tr[W C_r W(C₀ + bbᵀ − C)] : elle est exacte (V65d).
  - Le biais en fonction de λ est bien non monotone (V65k, 10 configurations à deux gènes) :
    - il est nul en λ = 0 (covariance correcte) ;
    - il est nul en λ = 1, quelles que soient les variances : la covariance de travail vaut alors la diagonale de la vraie, et une erreur purement hors diagonale ne déplace pas le score ;
    - il est positif entre les deux et pousse vers le type le plus corrélé, avec un maximum unique.
  - **Nuance :** ce maximum se situe entre λ = 0,55 et 0,75 selon les signatures moyennes, et pas exactement à 0,5. Il va de 0,02 quand les moyennes sont éloignées à 0,45 quand elles sont proches.
- **(ii) La déconvolution est une estimation en deux temps,** car les profils de référence sont mesurés et non observés. Avec Murphy et Topel (1985) :
  - **Théorème 1** (échantillons indépendants, second temps par moindres carrés) : la correction est semi-définie positive. Les IC naïfs sont toujours trop étroits.
  - **Section 5.1** (deux temps par maximum de vraisemblance, éq. 33–34) : avec des échantillons différents, R₄ = 0 et la correction est à nouveau semi-définie positive. C'est notre cas, car les cellules de référence et les bulks sont des échantillons distincts.
  - **Théorème 2** (même échantillon pour les deux temps, éq. 23–24) : la correction peut être **négative** (V65b). Dire que « la différence est toujours définie positive » n'est donc vrai que pour des échantillons indépendants. Que les deux sources soient les mêmes est une hypothèse du théorème 2 qui ne nous concerne pas, sauf design apparié.
  - **Nouveau point important** (V65c, modèle jouet) :
    - le terme de référence décroît en 1/C_j (nombre de cellules de référence) et le terme bulk en 1/n_i (nombre de cellules du bulk) ;
    - dès que n_i(p₁²/C₁ + p₂²/C₂) > 1, l'incertitude de la référence domine ;
    - c'est probable dès qu'un bulk contient plus de cellules qu'un type n'en a dans la référence, mais je ne l'ai pas encore mesuré sur Suppinger.
  - **Régime asymptotique :** les IC par échantillon sont asymptotiques en cellules et en gènes. La comparaison des bras (3 bulks par bras) n'est couverte par aucun argument asymptotique.
  - **FIML :** coûteux (argument de Blanchard 1983, cité par Murphy et Topel p. 88), et il exige une loi jointe des profils et des erreurs des deux étapes, plus difficile encore entre plateformes. Ce point est en note de bas de page.
- **(iii) Errors-in-variables.** La non-identifiabilité de Reiersøl (cas tout gaussien) suppose des variances d'erreur inconnues. Ici, les cellules de la référence estiment la variance d'erreur des moyennes (Σ_j / C_j), comme dans la correction de MEAD (p. 9), donc le modèle reste identifiable.
- **Le vrai problème est le couplage moyenne–variance des comptages.**
  - Avec une capture poissonnienne, Var Y = aE[X] + a²Var[X] (V65j) : la partie technique varie comme a, la partie biologique comme a².
  - Un seul φ ne peut absorber les deux que si les taux de capture de la référence et du bulk sont égaux. Les séparer exige des spike-ins, de l'ARN ambiant ou des gènes poissonniens (Fang et Pachter).
  - Le modèle est alors mal spécifié : l'estimateur converge vers la projection de Kullback–Leibler, la variance devient un sandwich, et le rapport de vraisemblance suit une somme pondérée de χ² (White 1982 ; Kent 1982).
  - MEAD fait la même hypothèse d'indépendance des bruits (Hypothèses 1 et 3, p. 6 et 8).
- **Tableau récapitulatif.** Les sources de variabilité prises en compte par DeCovarT, MEAD et DECALS sont comparées dans le tableau S3 (annexe E). Avec une seule référence Suppinger, la variabilité inter-gastruloïdes des profils par type ne peut être propagée par aucune méthode.

**6. SimBu et Rectangle**

Rectangle (Eder et al., bioRxiv 2026) se compare à huit méthodes dans le cadre omnideconv, sur des pseudo-bulks SimBu (scénario `mirror_db`), sans facteur d'échelle d'ARNm déclaré pour la simulation. Je propose de remplacer la figure 3 par un benchmark SimBu (Dietrich et al., Bioinformatics 2022), avec des facteurs d'échelle propres à chaque type cellulaire entre single-cell et bulk (`scaling_factor`) et des compositions variables : cela montrerait la généralisation de DeCovarT face aux autres méthodes dans un simulateur standard.

**7. Tâches annexes**

- **Reviewers (5 à suggérer) :**
  - Vera Pancaldi, pour l'application biologique ;
  - Mark Robinson et Julien Chiquet, pour les méthodes statistiques en grande dimension appliquées au transcriptome ;
  - Rafael Irizarry, pour la déconvolution en transcriptomique spatiale, sans risque de concurrence directe ;
  - Magali Richard, pour les simulations de déconvolution et le challenge HADACA3 sur l'intégration multi-omique.
- **Taille cellulaire.** L'explication du gain du shrinkage par la taille cellulaire est retirée du papier : c'est un effet indirect qui inviterait à proposer un autre modèle (poissonnien, ou à facteurs latents avec la taille en premier axe). La vignette 3.2 garde l'analyse complète.

**Ce qui a changé dans le manuscrit**

- Note sur l'équivalence des cibles A et D.
- Note sur les zéros compositionnels : remplacement, modèles hurdle, seuil de détection binomial (1 − p)ⁿ, censure façon CAFT.
- Paragraphe « Two-step inference » dans la Discussion.
- Limites réécrites.
- Comparaison DECALS/MEAD déplacée en annexe.
- Toutes les vérifications symboliques (V65a–l) passent.

Bonne journée,

Bastien
