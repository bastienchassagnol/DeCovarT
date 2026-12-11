Bonjour à tous, 

Je reviens (enfin) vers vous avec les 4 figures en PJ (et vous pouvez faire vos retorus dans ce document partagé, comprenant déjà les légéende: https://docs.google.com/document/d/1VPRgzpFJ2cnKulz5QiGJqMMLGGGlJxfd4RkR4xdTUHU/edit?tab=t.ummwtf2k2kzk). 

Pour la suite, un programme rétrospectif: 
- pour fin de semaine rpo, un draft du corps principal pour Bioinformatics
- et la semaine d'après le supplemetnary amterial
  - bien que 'ai déjà plus qui'l ne faut de matériaux, quelles autres simulations envosageriez-vous? (si je devais en ajouter deux à celles existantes, une étude de l'impact de la sélection d egènes + anayse de sensibilité avec scDseign, disitbrutions amrginales en negative binomiale et structure de covariance/depndéndean de copules avec la amtrice de covariance apprise et réguliarsée -> on pourrat faire joeur dans ctete simualtion pour rejoidnr ele propsoal d'elais al taillee t rpofndeur de dséuençage du bulk pour voire l'imapct avec des disbtrutions non gaussiennes et que la disitbruton en loin des grands nomrbes nje tient plus). 
- pendant que vosu ferez vos retours, je forerai (et trovuerai un auntre nom) decovart, pour garder unqiueemnt els fonctions minimales utiles pour le gran dpublic, en tirmmant les fonctions ou pistes d'epxloraiton qui ne sont aps révlée sutiles, poruf aicltier son adaoption (et déploieemtn cran, ca rpour le moment,due à sa taille, ils bloqent mon dpéloieent) -> en gros, rendr ele apkcage user-firnedly

Mardi matin, on fai tun retour sur els figures avec Anais et Marielle, amsia près, avant els vancances, je serai chaud de disucter de ces résultats avec toi, @elias 

## Peu de cellules, et les spots

> On parlait des spots spatiaux comme d’une perspective, mais en y réfléchissant un peu plus, il me semble que c’est précisément là que ta méthode devrait être la plus efficace, en tout cas dès qu’on déconvolue un « bulk » fait de peu de cellules. Avec beaucoup de cellules, les fluctuations se moyennent et la covariance n’aide plus guère au-delà de la pondération des gènes. Avec quelques cellules par spot, elles ne se moyennent pas. En contrepartie, l’approximation gaussienne et le bruit de mesure deviennent discutables. À mentionner en perspective, et éventuellement à tester plus tard, avec une courbe de l’apport selon le nombre de cellules.

Oui sur le fond. Plus le bulk contient de cellules, plus la moyenne domine et moins la covariance intra-type joue un rôle informatif dans l'estimation. L’intérêt de DeCovarT est donc plus net quand le bulk est petit, ou quand un type est rare dans ce bulk. C’est exactement le compromis que la simulation hiérarchique illustre déjà : le gain se concentre sur un contraste, et il se referme quand le nombre de cellules augmente.

[Part de la covariance selon le nombre de cellules](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.html#sec-mc-share)

En revanche, un spot spatial n’est pas seulement un petit bulk. Avec quelques cellules, on ne peut plus traiter les comptes comme une gaussienne, et le bruit de la capture, proche de celui du single-cell, devient le terme principal. RCTD est la méthode la plus proche de ce que tu décris, et elle part des comptes. DeCovarT, dans sa version actuelle, reste un compromis : la loi marginale d’un Poisson ou d’une négative binomiale collerait mieux aux comptes, mais il n’existe pas de version multivariée simple de ces lois, alors que le modèle en a besoin. C’est une perspective, et le bon terrain d’un prochain papier, sur les données spatiales qui vont arriver (avec le modèle Poisson log Normal multivarié de l'équipe de Julien Chiquet pour commencer)

## Régularisation de la covariance

Je ne peux pas utiliser le seuil quantile universel (QUT). Mon estimateur n’est pas un Lasso : il ne force pas certaines covariances à zéro. C’est le rétrécissement de Schäfer et Strimmer, qui pénalise tous les termes hors diagonale de la même façon.

[Rétrécissement linéaire](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-shrinkage)

QUT serait en revanche naturel pour choisir le nombre de dimensions d’une version à facteurs latents, à la place de la grille actuelle. Si je développe ce modèle, dans un autre papier, je partirai plutôt d’un modèle de comptes entiers, dans l’esprit de GLM-PCA, pour retirer les effets techniques et notamment la taille des cellules.

 Si mon approche est relativement naive, peut-être devineras-tu à partir de la matrice de clsutering suivante comaprant la corrélation de Pearson des profils moyens, tau de Kendall de ces profils, et corrélation de Pearson des résidus d’une régression négative binomiale pourquoi elle amrche assez bien en pratique. 

[Les trois regroupements](https://github.com/bastienchassagnol/DeCovarT/blob/main/article/figs/fig04_suppinger/profile_correlation_three_ways.pdf)

[Lecture de cette figure dans la vignette](https://bastienchassagnol.github.io/DeCovarT/articles/03-2-covariance-network-estimation.html#sec-cov-ridge-rank)

## Entropie et gènes marqueurs

L’idée de résumer chaque gène par une entropie, ou mieux par l’information mutuelle avec le type cellulaire, éclaire le choix d’écarter les marqueurs parfaits. (Anaïs shouahite garder cela sous le coude pour les relecteurs, pas dans le texte principal, ce auquel j'adhère.)

En bref : l’entropie du profil moyen repère les marqueurs parfaits, pas les gènes retenus par le test de Welch. L’information mutuelle fait l’inverse : elle sépare un peu les gènes retenus des gènes rejetés, et les marqueurs parfaits y scorent bas, faute de cellules. La distance de Wasserstein, elle, classe les gènes presque comme le test de Welch ; les marqueurs parfaits n’y figurent pas, parce qu’ils ne passent pas le filtre de présence.

[Sélection des gènes](https://bastienchassagnol.github.io/DeCovarT_reproducibility/docs/02-feature-selection.html)

## Figure 3

> Pour la figure 3, la simulation est en cours pour illustrer le gain réel de DeCovarT comparé aux autres méthodes sur un exemple plus réaliste qu’à deux gènes.

C'est bien le cas mais je reviens partiellement au plan d’origine : quatre populations, deux lignées. À cause de la contrainte de somme un, les quatre proportions ne sont pas libres, donc je ne compare pas les proportions une à une. Je compare trois contrastes.

- Le contraste entre les deux lignées parentes est visible par n’importe quelle méthode : ce sont les moyennes qui les séparent.
- Le contraste entre les deux filles d’une lignée (CT1 contre CT2) apparaît dès qu’on tient compte de la covariance entre gènes, sans hypothèse gaussienne. Une méthode de moindres carrés généralisés y fait aussi bien.
- Le dernier contraste (CT3 contre CT4), quand le bulk contient peu de cellules, n’est bien vu que par DeCovarT, qui suppose une loi gaussienne.
- Autour de cette structure, je fais varier le nombre de gènes et le nombre de cellules du bulk.

[Le scénario et l’échelle des méthodes](https://bastienchassagnol.github.io/DeCovarT/articles/R2-matched-core.html#sec-mc-ladder)

## Omission et spill-over

> Je vais ajouter une petite expérience d’omission pour voir si l’omission, dans la référence single-cell appariée de Suppinger, de l’expression associée au profil d’ectopic pluripotency, absent de l’atlas de Pijuan-Sala, induit un biais similaire (autrement dit, quantifier le spill-over).

C’est effectivement du matériel supplémentaire. Plus précisément, en se cocnentrant sur les six profils de bulks à 96 h, on part de la référence Suppinger complète, puis on retire des populations qui y sont annotées. D’abord les plus rares, dans l’ordre : le front de différenciation somitique, puis l’ectopic pluripotency, puis le gut. À part, on retire le mésoderme caudal, qui pèse beaucoup plus. À chaque référence réduite, on redéconvolue les mêmes bulks et on regarde deux choses : l’erreur sur les proportions, et où part la masse du type retiré (quels types restants la récupèrent). C’est ça, le spill-over : un transfert de composition, pas seulement une hausse d’erreur.

Pour ne pas mélanger deux causes, il y a deux bras. Dans l’un, la liste de gènes est recalculée après chaque retrait. Dans l’autre, on garde la liste de gènes de la référence complète. Avec la liste fixe, retirer les types rares ne dégrade presque pas DeCovarT : l’erreur venait surtout du changement de liste de gènes. Le retrait du mésoderme caudal, lui, déplace la même masse quelle que soit la liste (et ça fait de jolis plots de redistribution de masses, inférrés par transport optimal :-)

[Analyses de sensibilité](https://bastienchassagnol.github.io/DeCovarT_reproducibility/docs/07-sensitivity-misspecification.html)

## Deux questions, pour plus tard

Comment aligner les pas de temps de l’atlas sur ceux de Suppinger ? Pour l’instant, de façon guidée par la biologie : on apparie les stades, puis on moyenne les cellules de chaque créneau.

Comment corriger un effet de batch ? Une correction probabiliste du type ComBat-Ref, ou une méthode d’intégration déjà éprouvée, et sur les comptes bruts ou dans un espace latent ? Pour le moment, je laisse cela de côté : avec l’alignement biologique simple, les résultats ne sont pas mauvais.

Bastien
