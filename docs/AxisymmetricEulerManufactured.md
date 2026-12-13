# Vérification spatiale Euler axisymétrique par solution manufacturée

## Protocole et budget

Les domaines sont le tube unité \([0,1]\times[0,1]\) et son sous-domaine
annulaire \([0,1]\times[1/4,1]\), en coordonnées \((x,r)\). Pour un niveau
\(N\), le pas spatial vaut \(h=1/N\) dans les deux directions. L'anneau compte
\(N\times3N/4\) cellules et le tube \(N\times N\). Les niveaux prescrits
sont 8, 16, 32 et 64. La première exécution est limitée au niveau 8 sur
l'anneau. Les deux séries complètes commencent par l'anneau.

Chaque calcul part de la projection exacte et atteint \(t_f=1/8\).
Les deux séries de pas physiques utilisent \(4N\) et \(8N\) pas,
soit \(h/32\) et \(h/64\). Le pilote vérifie à chaque cible l'acceptation
du pas demandé et échoue au premier rejet. Il fixe le nombre maximal
de pas et une échéance logique de 40 s par domaine. La garde externe
est de 44 s par série. Le calcul du niveau 8 et les tests ciblés sont
également bornés. Le budget cumulé d'exécution de la mission est de
120 s. Une expérience qui atteint la garde est interrompue.

```sh
build_dir=$(mktemp -d /tmp/cfd-euler-mms.XXXXXXXX)
cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DBUILD_VERIFICATION=ON -DBUILD_TESTING=ON
cmake --build "$build_dir" --parallel 5 --target cfd_axisymmetric_euler_mms
timeout --kill-after=1s 5s "$build_dir/cfd_axisymmetric_euler_mms" annulus 8
timeout --kill-after=1s 44s "$build_dir/cfd_axisymmetric_euler_mms" annulus > "$build_dir/annulus.csv"
timeout --kill-after=1s 44s "$build_dir/cfd_axisymmetric_euler_mms" axis > "$build_dir/axis.csv"
```

## Champ, source et projection

Les échelles de longueur, pression et masse volumique valent un. On utilise
un gaz calorifiquement parfait avec \(\gamma=1.4\) et \(R=1\). Avec
\(U=(\rho,\rho u,\rho v,\mathcal E)\) et
\(\mathcal E=p/(\gamma-1)+\rho(u^2+v^2)/2\), le champ prescrit est

\[
\begin{aligned}
\rho &=1+0.12x+(0.08+0.05x)r^2,\\
u&=0.35+0.09x+(0.06+0.05x)r^2,\\
v&=r(1-r^2)(0.18+0.07x),\\
p&=1+0.16x+(0.11+0.08x)r^2 .
\end{aligned}
\]

Le champ est admissible sur les deux domaines. Les scalaires et \(u\) sont
pairs en \(r\), et \(v\) est impair. À la paroi extérieure, \(v=0\).
On emploie la paroi glissante de production à \(r=1\) et sa condition
d'axe à \(r=0\). Chaque face ouverte possède un état extérieur Farfield
évalué au barycentre de sa surface de révolution. L'anneau est ouvert
à \(r=1/4\), où \(v\ne0\). Pour un segment
\(a+s(b-a)\), le barycentre en \(s\) vaut
\((r_a+2r_b)/(3(r_a+r_b))\). Cette donnée ponctuelle décrit l'état
extérieur. Le flux de référence intègre le champ analytique sur toute
la face.

Dans la forme conservative sans swirl, le vecteur géométrique est
\(p e_r\), où \(e_r=(0,0,1,0)^{\mathsf T}\). Le champ stationnaire
satisfait

\[
\partial_x(rF_x)+\partial_r(rF_r)=p e_r+rQ .
\]

On calcule directement \(rQ=r(\partial_xF_x+\partial_rF_r)+F_r-p e_r\)
par dérivation analytique. Le terme \(F_r-p e_r\) vaut
\(v U+(0,0,0,pv)^{\mathsf T}\), ce qui donne une expression régulière,
nulle à l'axe, sans division par \(r\). La source fournie au solveur vaut
\(Q_C=2\pi\int_C rQ\,dx\,dr\), dans les quatre unités intégrées
\((\mathrm{kg/s},\mathrm N,\mathrm N,\mathrm W)\). Elle est positive
dans le bilan quand elle ajoute de la quantité à la cellule.

Une seconde méthode vérifie la source dans **chaque cellule**. Elle évalue
le flux physique analytique, sans dérivées, sur les quatre faces, puis
soustrait \(2\pi\int_C p\,dx\,dr\,e_r\). Elle prend les bornes, aires
et normales du maillage rectangulaire analytique. Le premier calcul prend
les sommets de la cellule et la quadrature volumique de la
[vérification précédente](AxisymmetricEulerVerification.md#projection).
Les polynômes ont un degré compatible avec les règles à neuf points
employées. L'écart maximal normalisé entre les deux calculs est
\(2.85\times10^{-19}\) sur cette machine. L'écart relatif entre volume
de production et volume de référence est resté inférieur à
\(2.21\times10^{-16}\).

La solution initiale et la référence des erreurs sont les moyennes
\(\bar U_C=\int_C U\,2\pi r\,dx\,dr/V_C\). Les échelles conservatives
valent un dans ces unités. Les poids de \(L_1\) et \(L_2\) sont les
volumes indépendants de la projection et \(L_\infty\) est le maximum
cellulaire. La valeur de référence est constante dans le temps. Le
calcul mesure le départ de cette solution sous l'effet de la
discrétisation après un temps physique commun, sans chercher à obtenir
un point fixe de l'opérateur discret.

## Résultats globaux

Chaque triplet d'erreurs désigne \((L_1,L_2,L_\infty)\). Les erreurs
correspondent au pas fin \(h/64\). Pour les ordres, la ligne \(N\)
compare le niveau \(N/2\) au niveau \(N\) et chaque triplet conserve
le même ordre de normes.

### Anneau

Erreurs globales

| N | ρ | ρu | ρv | ρE |
|---:|---|---|---|---|
| 8 | 7.2016e-03 / 8.2492e-03 / 1.6152e-02 | 8.3661e-03 / 9.3981e-03 / 1.9085e-02 | 4.9284e-03 / 5.3354e-03 / 1.0589e-02 | 2.8173e-02 / 3.2374e-02 / 6.3613e-02 |
| 16 | 4.0767e-03 / 4.6789e-03 / 1.1850e-02 | 4.8414e-03 / 5.7550e-03 / 1.7110e-02 | 3.0112e-03 / 3.4880e-03 / 7.0968e-03 | 1.6014e-02 / 1.8489e-02 / 4.8210e-02 |
| 32 | 2.1630e-03 / 2.5084e-03 / 7.4092e-03 | 2.6334e-03 / 3.3465e-03 / 1.3076e-02 | 1.7173e-03 / 1.9891e-03 / 4.2710e-03 | 8.5207e-03 / 9.9668e-03 / 3.1127e-02 |
| 64 | 1.1277e-03 / 1.3052e-03 / 4.4341e-03 | 1.3788e-03 / 1.8982e-03 / 9.3648e-03 | 9.2612e-04 / 1.0659e-03 / 2.4449e-03 | 4.4327e-03 / 5.2065e-03 / 1.9145e-02 |

Ordres globaux

| N | ρ | ρu | ρv | ρE |
|---:|---|---|---|---|
| 16 | 0.821 / 0.818 / 0.447 | 0.789 / 0.708 / 0.158 | 0.711 / 0.613 / 0.577 | 0.815 / 0.808 / 0.400 |
| 32 | 0.914 / 0.899 / 0.678 | 0.878 / 0.782 / 0.388 | 0.810 / 0.810 / 0.733 | 0.910 / 0.892 / 0.631 |
| 64 | 0.940 / 0.942 / 0.741 | 0.933 / 0.818 / 0.482 | 0.891 / 0.900 / 0.805 | 0.943 / 0.937 / 0.701 |

### Tube avec axe

Erreurs globales

| N | ρ | ρu | ρv | ρE |
|---:|---|---|---|---|
| 8 | 6.9081e-03 / 7.9247e-03 / 1.6157e-02 | 7.9555e-03 / 8.9820e-03 / 1.9088e-02 | 5.0974e-03 / 5.6170e-03 / 1.4885e-02 | 2.6966e-02 / 3.1026e-02 / 6.3632e-02 |
| 16 | 3.8787e-03 / 4.5064e-03 / 1.1850e-02 | 4.5971e-03 / 5.5194e-03 / 1.7110e-02 | 3.0265e-03 / 3.5018e-03 / 9.0763e-03 | 1.5213e-02 / 1.7765e-02 / 4.8210e-02 |
| 32 | 2.0508e-03 / 2.4145e-03 / 9.2445e-03 | 2.4947e-03 / 3.2151e-03 / 1.3076e-02 | 1.6805e-03 / 1.9561e-03 / 4.2711e-03 | 8.0674e-03 / 9.5744e-03 / 3.3207e-02 |
| 64 | 1.0681e-03 / 1.2557e-03 / 5.9400e-03 | 1.3049e-03 / 1.8255e-03 / 9.3648e-03 | 8.9429e-04 / 1.0409e-03 / 2.4449e-03 | 4.1931e-03 / 5.0001e-03 / 2.1447e-02 |

Ordres globaux

| N | ρ | ρu | ρv | ρE |
|---:|---|---|---|---|
| 16 | 0.833 / 0.814 / 0.447 | 0.791 / 0.703 / 0.158 | 0.752 / 0.682 / 0.714 | 0.826 / 0.804 / 0.400 |
| 32 | 0.919 / 0.900 / 0.358 | 0.882 / 0.780 / 0.388 | 0.849 / 0.840 / 1.088 | 0.915 / 0.892 / 0.538 |
| 64 | 0.941 / 0.943 / 0.638 | 0.935 / 0.817 / 0.482 | 0.910 / 0.910 / 0.805 | 0.944 / 0.937 / 0.631 |

Les quatre composantes convergent sur les niveaux étudiés pour chacune
des trois normes. Les pentes \(L_1\) au dernier intervalle sont entre
0,891 et 0,944. En \(L_2\), elles sont comprises entre 0,817 et 0,943.
L'intérieur à distance fixe des bords présente des pentes \(L_2\) de
0,890 à 0,973. Les normes intégrales sont donc compatibles avec une
approche du premier ordre. Les pentes évoluent encore avec le
raffinement. Un régime uniforme d'ordre un en \(L_\infty\) et un
plateau asymptotique précis pour chaque composante ne sont pas établis.

## Origine et localisation des défauts

Les régions sont le domaine entier, l'intérieur à distance d'au moins
\(1/8\) des limites, les cellules adjacentes aux faces ouvertes ou au
mur, et, dans le tube, la première couronne et la bande \(r\le1/8\).
Les bandes peuvent se recouvrir aux coins. Les régions servent au
diagnostic et le domaine entier reste dans les tableaux. La coordonnée
de chaque maximum de solution est enregistrée dans la sortie.

| Région sur 32 → 64 | ρ, pente L2 | ρu, pente L2 | ρv, pente L2 | ρE, pente L2 |
|---|---:|---:|---:|---:|
| Anneau, intérieur | 0.963 | 0.971 | 0.890 | 0.962 |
| Anneau, cellules de bord | 0.885 | 0.464 | 0.851 | 0.815 |
| Tube, intérieur | 0.964 | 0.973 | 0.898 | 0.963 |
| Tube, cellules de bord | 0.881 | 0.458 | 0.851 | 0.810 |
| Tube, première couronne | 0.634 | 0.552 | 1.113 | 0.628 |
| Tube, bande \(r\le1/8\) | 0.995 | 0.988 | 1.314 | 1.001 |

- **Effet de bord hors axe.** À \(N=64\), le maximum de \(\rho u\) vaut
  \(9.365\times10^{-3}\) dans les deux domaines, à \((0.9609375,0.9921875)\).
  La pente globale \(L_\infty\) correspondante est 0,482. Dans le
  défaut figé en quantité de mouvement axiale de l'anneau, la RMS
  est \(6.61\times10^{-3}\) à l'intérieur et \(1.46\times10^{-1}\)
  dans les cellules de bord. Pour distinguer le flux de fermeture
  et les contributions des faces internes à ces cellules, on retranche
  algébriquement du défaut le seul écart de flux sur les faces externes.
  La RMS de bord monte alors à \(1.68\times10^{-1}\). Cette
  compensation partielle implique les flux des faces internes voisines
  du bord. Le diagnostic figé ne prédit pas l'effet d'un changement
  de fermeture sur la solution après évolution.
- **Flux de bord.** À \(N=64\) sur l'anneau, la RMS de densité du flux
  d'énergie vaut \(7.60\times10^{-3}\) à droite, \(4.12\times10^{-4}\)
  à gauche et \(1.66\times10^{-3}\) à la face annulaire interne.
  Le flux d'énergie exact et numérique est nul au mur horizontal.
  L'écart RMS du flux de quantité de mouvement radiale au mur vaut
  \(2.39\times10^{-3}\). Toutes ces mesures sont prises sur l'état
  analytique projeté. Les normes de flux utilisent les surfaces, à
  la différence des normes de défaut volumique.
- **Effet de l'axe.** Le maximum de défaut figé de \(\rho v\) dans la
  première couronne tend à rester d'ordre un en amplitude
  (0,260 à \(N=8\), 0,297 à \(N=64\)). La composante géométrique
  maximale à \(N=64\) n'est que \(1.02\times10^{-3}\). Cela concorde
  avec la dissipation analysée dans la vérification précédente pour
  \(v=br\) au voisinage de l'axe. En solution au niveau 64,
  les maxima de \(\rho\) et \(\mathcal E\) du tube se trouvent dans
  la première couronne à \(r=0.0078125\), contre le coin aval
  extérieur pour l'anneau. Les normes intégrales de la bande fixe
  décroissent plus vite que celles de la seule couronne pour ces
  deux composantes.
- **Source géométrique et projection.** Dans l'anneau, la RMS du
  défaut de source géométrique pour \(\rho v\) passe de
  \(7.03\times10^{-4}\) à \(1.10\times10^{-5}\). À \(N=64\), la RMS de
  la divergence de flux correspondante vaut \(2.98\times10^{-2}\).
  La projection analytique est exacte au degré polynomial considéré
  à l'arrondi près. L'écart mesuré de source vient de
  \(G_C p(\bar U_C)\) comparé à \(2\pi\int_C p\,dx\,dr\).
  Il appartient à l'assemblage et ne résulte pas d'un échantillonnage
  des conservatives au centre.

## Division du pas et bilans

La contamination temporelle est estimée par la norme de la différence
entre les champs obtenus à \(h/32\) et à \(h/64\), divisée par la norme
de l'erreur fine. C'est un indicateur sur ces deux pas, sans extrapolation
du système semi-discret. Sur tous les niveaux, régions et composantes,
le rapport maximal est **1,05 %** sur anneau et **1,47 %** sur tube.
Au niveau 64, il est au plus **0,46 %** dans les régions et **0,30 %**
dans le domaine entier des deux séries. L'écart temporel est donc
petit par rapport aux erreurs utilisées pour les pentes spatiales.

Les bilans utilisent les flux numériques sortants, la source
géométrique et le taux manufacturé. Le bilan cumulatif recalcule les
inventaires initiaux et finaux avec les volumes indépendants et
utilise la somme des sources obtenue par l'oracle des faces.
Les défauts maximaux absolus par pas et sur l'intervalle physique
sont rapportés ci-dessous dans les unités conservatives de référence.

| Domaine | Σ Q masse | Σ Q axial | Σ Q radial | Σ Q énergie | Défaut par pas | Défaut cumulé |
|---|---:|---:|---:|---:|---:|---:|
| Anneau | 0.490415 | 0.989102 | 0.673731 | 2.150034 | 1.76e-15 | 5.89e-16 |
| Tube | 0.603709 | 1.074228 | 0.689798 | 2.578169 | 1.80e-15 | 3.75e-16 |

Chaque état de la campagne a atteint le temps prescrit sans rejet.
Le résidu conserve l'ordre d'assemblage du cas sans source. Le terme
supplémentaire entre avant la vérification du candidat, donc son
effet sur l'admissibilité est inclus dans la même tentative de pas.
Un test distinct provoque un rejet dû au forçage, vérifie la
réduction du pas et le bilan des quatre composantes, puis vérifie
la conservation de l'état accepté si toutes les tentatives échouent.
Les reprises avec source supplémentaire ne sont pas proposées par le
format actuel. Le solveur local et les reprises sans source conservent
leurs interfaces.

## Exécution et suite

Sur le build Release de la mission, la compilation ciblée a pris
5,53 s, puis 2,26 s après l'ajout des diagnostics de localisation.
Les temps mesurés sur la série finale sont les suivants.

| Domaine | Préparation et construction du solveur | Avancement | Post-traitement | Temps mural |
|---|---:|---:|---:|---:|
| Anneau | 0.145 s | 5.531 s | 0.001 s | 5.68 s |
| Tube | 0.183 s | 5.299 s | 0.001 s | 5.48 s |

Le niveau 8 préliminaire, les deux séries avant et après ajout des
diagnostics et les quatre tests ciblés ont consommé environ **25,2 s**
cumulées, hors compilation. Les tests exécutés sont `axisymmetric_euler`,
`axisymmetric_euler_verification`, `axisymmetric_euler_steady` et
`euler_checkpoint`. Aucun essai F4 n'entre dans ce budget.

La référence QUAD permet de poursuivre sur TRI et hybride en conservant
le même champ, la projection, les deux pas et la séparation
intérieur, bord, axe et raccord. Avant de revendiquer une amélioration
de l'ordre maximal, la vérification minimale consiste à conserver
l'anneau sans axe, à suivre la couche aval près du mur sur une grille
supplémentaire et à comparer l'évolution sous flux analytique de face
à celle de la fermeture actuelle. Ce contrôle prolongerait la
soustraction figée sans modifier Rusanov. L'axe devra rester une
mesure séparée, avec des normes globales toujours publiées.

## Extension aux familles TRI et hybrides

### Maillages et références

Les quatre séries conservent le champ, les conditions, les moyennes initiales
et le temps physique final de la MMS QUAD. Sur la grille mère de pas
(h=1/N), chaque carré est partagé suivant sa diagonale du coin
amont-intérieur vers le coin aval-extérieur. Les deux triangles
sont orientés dans le sens trigonométrique. Sur les hybrides, seuls les carrés
à (x<1/2) sont divisés. Le raccord reste une ligne entière de la grille,
avec une face conforme par rangée et des côtés de même longueur. Chaque
segment du contour physique est identique à celui du QUAD. Un essai
complémentaire remplace la diagonale par l'autre diagonale du même carré.
Il conserve les frontières, le raccord, les cardinalités et les tailles.

Si (N_r=3N/4) sur anneau et (N_r=N) sur tube, le QUAD compte (NN_r)
cellules, le TRI (2NN_r) et l'hybride (3NN_r/2), dont (NN_r) triangles.
Le nombre de faces du QUAD vaut (2NN_r+N+N_r). La subdivision ajoute une
face par carré partagé. Le pas (h) sert aux pentes, et reste une mesure
de résolution de la grille mère. Les deux côtés orthogonaux des triangles valent (h),
leur diamètre vaut (sqrt{2}h) et leur aire méridienne (h^2/2).
La taille moyenne (sqrt{|D|/n_C}), avec l'aire méridienne du domaine
(|D|) et le nombre de cellules (n_C), vaut respectivement (h),
(h/sqrt{2}) et (hsqrt{2/3}). Elle ne représente pas le volume physique.

La quadrature volumique reste la même. La référence du volume
(2piint_C r,dx,dr) provient ici du premier moment polygonal par
la formule de Green. Chaque source intégrée est comparée à la somme
des flux physiques analytiques sur les côtés du polygone orientés vers
l'extérieur, diminuée de la source géométrique radiale analytique.
Les aires de révolution de production sont vérifiées sur toutes les
faces avec (pi(r_a+r_b)|b-a|), y compris la nullité sur l'axe. La
somme des inventaires des moyennes conservatives est vérifiée par une
intégration directe du domaine entier. La quadrature des monômes sur
triangle fait aussi partie du test `axisymmetric_euler_verification`.
Les écarts maximaux des quatre séries principales étaient (4,49,10^{-17})
pour l'oracle des sources (normalisé), (1,52,10^{-18}) pour le volume
quadraturé, (2,21,10^{-16}) pour le volume de production et
(2,61,10^{-16}) pour les aires (relatifs).

### Régions et pas physiques

L'intérieur contient les cellules entièrement à au moins (1/8) de
tout bord physique. La région de bord contient les cellules qui
partagent une face de révolution non nulle avec le contour. La première
couronne regroupe toutes les cellules dans (0le rle h), y compris
les deux triangles d'un carré du premier rang. Sa largeur décroît
avec (h). La bande de l'axe est fixe, (0le rle1/8).
La couche de raccord contient les cellules qui partagent une face
TRI/QUAD. Elle est définie par l'adjacence et sa largeur est (O(h)).
La bande du raccord comprend les cellules entièrement dans
(3/8le xle5/8). Les sous-domaines TRI et QUAD sont comptés
séparément. Ces régions peuvent se recouvrir, et les normes globales
sont toujours publiées.

Les niveaux 8, 16 et 32 sur TRI et hybride utilisent (8N) et (16N)
pas, soit (h/64) et (h/128), par prudence initiale pour les cellules
divisées et l'axe. Le coût mesuré à (N=32) a motivé l'essai de
(4N) et (8N) à (N=64), soit (h/32) et (h/64). Ces pas
satisfont la limite CFL calculée par le solveur avec le coefficient
0,4 sur tous les calculs concernés. Le pas fin absolu est donc le
même entre 32 et 64. La comparaison des deux pas à chaque niveau
permet d'interpréter les pentes malgré ce changement de protocole.
Toutes les cibles binaires, dont (t_f=1/8), ont été atteintes
exactement, sans rejet ni réduction. Le pilote arrête un essai
qui ne respecte pas le pas demandé.

Le plus grand rapport différence temporelle sur erreur fine est de
**0,837 %** sur toutes les régions et composantes des séries principales,
et il reste sous **0,481 %** sur les seules normes globales. Ces estimations sont
inférieures au seuil fixé à 10 %. Elles restent des estimations par
division du pas. Les rapports dont le dénominateur est inférieur ou égal
à (64epsilon_{mathrm{double}}), dans les unités normalisées du cas,
sont laissés vides. Les rapports des normes de solution significatives
sont exploitables.

### Erreurs globales et pentes

Erreurs absolues par composante, dans l’ordre \(L_1,L_2,L_\infty\).

| Famille | N | ρ | ρu | ρv | ρE |
|---|---:|---|---|---|---|
| TRI anneau | 8 | 6.7374e-03 / 7.7131e-03 / 1.5972e-02 | 8.5399e-03 / 9.7311e-03 / 2.3334e-02 | 4.4116e-03 / 5.1888e-03 / 1.2424e-02 | 2.6678e-02 / 3.0468e-02 / 6.5206e-02 |
| TRI anneau | 16 | 3.8077e-03 / 4.3844e-03 / 1.0979e-02 | 4.8941e-03 / 5.9579e-03 / 1.9452e-02 | 2.7388e-03 / 3.2560e-03 / 9.2636e-03 | 1.5024e-02 / 1.7437e-02 / 4.6799e-02 |
| TRI anneau | 32 | 2.0429e-03 / 2.3572e-03 / 6.5826e-03 | 2.6539e-03 / 3.4801e-03 / 1.5001e-02 | 1.5732e-03 / 1.8442e-03 / 5.9037e-03 | 8.0602e-03 / 9.4217e-03 / 2.9444e-02 |
| TRI anneau | 64 | 1.0674e-03 / 1.2300e-03 / 4.0155e-03 | 1.3851e-03 / 1.9903e-03 / 1.0948e-02 | 8.5584e-04 / 9.9167e-04 / 4.0087e-03 | 4.2068e-03 / 4.9339e-03 / 1.8183e-02 |
| TRI tube | 8 | 6.4420e-03 / 7.4059e-03 / 1.5972e-02 | 8.1231e-03 / 9.2797e-03 / 2.3335e-02 | 4.5341e-03 / 5.3996e-03 / 1.7766e-02 | 2.5461e-02 / 2.9212e-02 / 6.5208e-02 |
| TRI tube | 16 | 3.6236e-03 / 4.2119e-03 / 1.0979e-02 | 4.6394e-03 / 5.6924e-03 / 1.9452e-02 | 2.7339e-03 / 3.2595e-03 / 1.0014e-02 | 1.4291e-02 / 1.6731e-02 / 4.6799e-02 |
| TRI tube | 32 | 1.9374e-03 / 2.2617e-03 / 7.1298e-03 | 2.5109e-03 / 3.3285e-03 / 1.5001e-02 | 1.5359e-03 / 1.8170e-03 / 5.9037e-03 | 7.6381e-03 / 9.0325e-03 / 2.9444e-02 |
| TRI tube | 64 | 1.0105e-03 / 1.1793e-03 / 4.4921e-03 | 1.3092e-03 / 1.9050e-03 / 1.0948e-02 | 8.2505e-04 / 9.7162e-04 / 4.0087e-03 | 3.9795e-03 / 4.7280e-03 / 1.8183e-02 |
| Hybride anneau | 8 | 6.9091e-03 / 7.9193e-03 / 1.5990e-02 | 8.3547e-03 / 9.3132e-03 / 1.8849e-02 | 4.6525e-03 / 5.2563e-03 / 1.0487e-02 | 2.7034e-02 / 3.1155e-02 / 6.2928e-02 |
| Hybride anneau | 16 | 3.9122e-03 / 4.4951e-03 / 1.1825e-02 | 4.8304e-03 / 5.7372e-03 / 1.7071e-02 | 2.8910e-03 / 3.4045e-03 / 7.3785e-03 | 1.5406e-02 / 1.7815e-02 / 4.8102e-02 |
| Hybride anneau | 32 | 2.0837e-03 / 2.4098e-03 / 7.4063e-03 | 2.6305e-03 / 3.3563e-03 / 1.3070e-02 | 1.6614e-03 / 1.9463e-03 / 4.4739e-03 | 8.2159e-03 / 9.6051e-03 / 3.1114e-02 |
| Hybride anneau | 64 | 1.0872e-03 / 1.2542e-03 / 4.4341e-03 | 1.3802e-03 / 1.9176e-03 / 9.3648e-03 | 9.0386e-04 / 1.0507e-03 / 2.7297e-03 | 4.2794e-03 / 5.0191e-03 / 1.9145e-02 |
| Hybride tube | 8 | 6.6283e-03 / 7.6035e-03 / 1.5995e-02 | 7.9587e-03 / 8.8861e-03 / 1.8852e-02 | 4.7974e-03 / 5.5155e-03 / 1.5338e-02 | 2.5885e-02 / 2.9849e-02 / 6.2949e-02 |
| Hybride tube | 16 | 3.7279e-03 / 4.3219e-03 / 1.1825e-02 | 4.5907e-03 / 5.4902e-03 / 1.7071e-02 | 2.9017e-03 / 3.4178e-03 / 9.0725e-03 | 1.4663e-02 / 1.7094e-02 / 4.8102e-02 |
| Hybride tube | 32 | 1.9780e-03 / 2.3145e-03 / 9.2299e-03 | 2.4952e-03 / 3.2167e-03 / 1.3070e-02 | 1.6270e-03 / 1.9179e-03 / 4.4739e-03 | 7.7902e-03 / 9.2110e-03 / 3.3170e-02 |
| Hybride tube | 64 | 1.0307e-03 / 1.2037e-03 / 5.9399e-03 | 1.3080e-03 / 1.8396e-03 / 9.3648e-03 | 8.7422e-04 / 1.0290e-03 / 2.7297e-03 | 4.0522e-03 / 4.8112e-03 / 2.1447e-02 |

Pentes entre niveaux successifs par composante, dans l’ordre \(L_1,L_2,L_\infty\).

| Famille | N | ρ | ρu | ρv | ρE |
|---|---:|---|---|---|---|
| TRI anneau | 16 | 0.823 / 0.815 / 0.541 | 0.803 / 0.708 / 0.263 | 0.688 / 0.672 / 0.424 | 0.828 / 0.805 / 0.479 |
| TRI anneau | 32 | 0.898 / 0.895 / 0.738 | 0.883 / 0.776 / 0.375 | 0.800 / 0.820 / 0.650 | 0.898 / 0.888 / 0.668 |
| TRI anneau | 64 | 0.937 / 0.938 / 0.713 | 0.938 / 0.806 / 0.454 | 0.878 / 0.895 / 0.558 | 0.938 / 0.933 / 0.695 |
| TRI tube | 16 | 0.830 / 0.814 / 0.541 | 0.808 / 0.705 / 0.263 | 0.730 / 0.728 / 0.827 | 0.833 / 0.804 / 0.479 |
| TRI tube | 32 | 0.903 / 0.897 / 0.623 | 0.886 / 0.774 / 0.375 | 0.832 / 0.843 / 0.762 | 0.904 / 0.889 / 0.668 |
| TRI tube | 64 | 0.939 / 0.939 / 0.666 | 0.939 / 0.805 / 0.454 | 0.897 / 0.903 / 0.558 | 0.941 / 0.934 / 0.695 |
| Hybride anneau | 16 | 0.821 / 0.817 / 0.435 | 0.790 / 0.699 / 0.143 | 0.686 / 0.627 / 0.507 | 0.811 / 0.806 / 0.388 |
| Hybride anneau | 32 | 0.909 / 0.899 / 0.675 | 0.877 / 0.774 / 0.385 | 0.799 / 0.807 / 0.722 | 0.907 / 0.891 / 0.629 |
| Hybride anneau | 64 | 0.939 / 0.942 / 0.740 | 0.930 / 0.808 / 0.481 | 0.878 / 0.889 / 0.713 | 0.941 / 0.936 / 0.701 |
| Hybride tube | 16 | 0.830 / 0.815 / 0.436 | 0.794 / 0.695 / 0.143 | 0.725 / 0.690 / 0.758 | 0.820 / 0.804 / 0.388 |
| Hybride tube | 32 | 0.914 / 0.901 / 0.357 | 0.880 / 0.771 / 0.385 | 0.835 / 0.834 / 1.020 | 0.912 / 0.892 / 0.536 |
| Hybride tube | 64 | 0.940 / 0.943 / 0.636 | 0.932 / 0.806 / 0.481 | 0.896 / 0.898 / 0.713 | 0.943 / 0.937 / 0.629 |

### Coût et bilan des séries principales

| Famille | Cellules / faces à N=64 | Maillage (s) | Références (s) | Avancement (s) | Diagnostics et post-traitement (s) | Mur (s) | Max par pas | Max cumulé |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TRI anneau | 6144 / 9328 | 0.005 | 0.211 | 13.708 | 0.046 | 13.996 | 1.69e-15 | 3.91e-16 |
| TRI tube | 8192 / 12416 | 0.006 | 0.292 | 13.921 | 0.041 | 14.293 | 1.73e-15 | 4.20e-16 |
| Hybride anneau | 4608 / 7792 | 0.004 | 0.212 | 12.562 | 0.040 | 12.845 | 1.74e-15 | 5.86e-16 |
| Hybride tube | 6144 / 10368 | 0.005 | 0.289 | 12.310 | 0.040 | 12.672 | 1.76e-15 | 5.63e-16 |

Les quatre composantes satisfont le bilan étape par étape et sur
l'intervalle physique complet. Les CSV `balance.csv` ventilent par composante
la variation d'inventaire, les flux numériques aux frontières, la source
géométrique et la source manufacturée issue de l'oracle des faces. Le
bilan figé vérifie aussi l'annulation des flux internes après agrégation,
avec un défaut absolu inférieur à (9,1,10^{-16}). Cet essai agrégé
ne mesure pas une erreur de flux sur chaque face. Les 44 avances sur
22 maillages ont conservé des états finis et admissibles. Les minima
sur tous les états acceptés étaient (
ho=0{,}998579) et (p=0{,}997727).

Les durées d'avancement incluent les deux pas. Le temps mural inclut
aussi lecture, lancement et écriture. La construction du solveur
est chronométrée séparément dans `run.csv`. Les compilations
incrémentales Release ont pris 24,12 s puis 8,00 s. La référence QUAD
historique rapporte 5,68 s sur l'anneau et 5,48 s sur le tube.
Les coûts sont des observations de ces expériences avec leur protocole
et leur environnement, sans inférence de performance par cellule
entre campagnes. Les quatre séries principales cumulent 53,81 s.
Avec la comparaison des diagonales et les validations, le budget
enregistré atteint **118,63 s** sur 120 s, hors compilation.

### Interprétation et comparaison au QUAD

Les 48 séries globales (quatre familles-domaine, quatre composantes
et trois normes) décroissent sur les quatre niveaux principaux.
Sur le dernier intervalle, les ordres (L_1) sont de 0,878 à 0,943,
les (L_2) de 0,805 à 0,943, et les (L_infty) de 0,454 à 0,740.
Les pentes (L_1) et (L_2) progressent entre les intervalles
et se rapprochent du QUAD. Des pentes maximales, par exemple la radiale
sur TRI annulaire, reculent au dernier intervalle. L'étude établit
la décroissance sur les grilles essayées et une tendance vers ordre un
en normes intégrales. Elle laisse indéterminé le régime asymptotique
pour chaque composante et chaque norme.

À (N=64), les (L_2) globaux comparés à la référence historique
sont les suivants, dans l'ordre ((
ho,
ho u,
ho v,mathcal E)).

| Domaine | QUAD | TRI | Hybride |
|---|---|---|---|
| Anneau | .001305 / .001898 / .001066 / .005207 | .001230 / .001990 / .000992 / .004934 | .001254 / .001918 / .001051 / .005019 |
| Tube | .001256 / .001826 / .001041 / .005000 | .001179 / .001905 / .000972 / .004728 | .001204 / .001840 / .001029 / .004811 |

C'est une comparaison à résolution géométrique égale. La référence
sur tube a 4 096 cellules et 8 320 faces à (N=64). Les tailles
moyennes des nouvelles familles sont plus petites à ce même (N).
Les niveaux disponibles ne donnent pas de comparaison exacte à
nombre de cellules égal. À titre d'encadrement sur tube, le TRI et
l'hybride à (N=32) ont 2 048 et 1 536 cellules, entre les 1 024
du QUAD à 32 et ses 4 096 à 64. Ces deux QUAD encadrent leurs
(L_2) globaux pour les quatre composantes. La comparaison porte
sur cette subdivision, cette position du raccord et ce champ.

- **Intérieur et bord.** À (N=64), les pentes (L_2) intérieures
  vont de 0,873 à 0,973, proches des pentes QUAD. Pour (
ho u),
  elles restent dans [0,969, 0,973], contre [0,442, 0,463] au bord.
  Sur TRI, son maximum est à ((0,95833,0,99479)), légèrement en
  amont du coin aval extérieur. Les deux hybrides retrouvent
  le maximum QUAD à ((0,9609375,0,9921875)), dans la partie QUAD
  aval. Le (L_infty) axial y vaut (9,365,10^{-3}) et celui du
  TRI (1,095,10^{-2}). La comparaison du défaut figé avec et
  sans l'écart de flux des faces de bord montre une compensation
  partielle. Pour (
ho u) sur l'anneau TRI à 64, la RMS au bord
  passe de 0,357 dans le défaut total à 0,373 pour la seule
  divergence des écarts sur faces internes.
- **Axe.** Sur TRI tube à 64, le maximum de (
ho) est dans la
  première couronne à ((0,88542,0,00521)), tandis que celui de
  l'énergie reste au coin aval extérieur. Sur hybride tube,
  les maxima de masse et d'énergie sont près de l'axe du côté
  QUAD à ((0,91406,0,00781)). Les pentes (L_2) de ces deux
  composantes valent environ 0,61 et 0,62 dans la couronne,
  et 1,02 à 1,09 dans la bande fixe, selon le maillage. Dans le
  défaut figé radial du TRI, la RMS de la couronne reste près de
  0,24 sur les quatre niveaux. La partie géométrique seule vaut
  0,0251 à 64, avec un maximum de 0,0412. Un triangle de cette
  couronne corrèle (x) et (r). Le poids (r) décale ainsi
  la moyenne de (x) de (O(h)) devant une pression qui varie
  axialement. Après division par un rayon moyen (O(h)), cet
  effet peut rester d'ordre un. Le terme de flux reste dominant
  dans le défaut total. Les normes d'erreur de la solution
  décroissent sur ces mêmes cellules.
- **Interfaces.** Sur les deux hybrides, le maximum de (
ho v)
  à 64 est dans le premier QUAD après le raccord, à
  ((0,5078125,0,9609375)). Il atteint (2,730,10^{-3})
  et demeure supérieur au maximum QUAD historique
  (2,445,10^{-3}). La pente (L_2) radiale sur 32→64 est
  de 0,699 / 0,703 dans la couche d'adjacence et 0,879 / 0,886
  dans la bande fixe, pour anneau / tube. À 64 la RMS de la
  couche est (1,190,10^{-3}) / (1,158,10^{-3}), contre
  (0,989,10^{-3}) / (0,965,10^{-3}) dans la bande.
  Les sous-domaines TRI et QUAD ont tous deux des erreurs
  décroissantes. Ils couvrent des positions et des conditions
  différentes, et ne constituent donc pas une comparaison
  pure des topologies. Sur TRI, le maximum radial à 64 est
  près de l'aval, à ((0,98958,0,96354)), dans une cellule
  sans face sur le contour. Les maxima de toutes les composantes
  et de tous les niveaux sont conservés dans `maximum.csv`.
- **Orientation et défaut intérieur.** À (N=32), inverser
  la diagonale sur TRI ramène la RMS globale de (
ho u) à
  0,527 / 0,537 fois celle de la diagonale initiale, pour
  anneau / tube. Dans la couronne du tube, la même inversion
  multiplie la RMS axiale par 3,25 et ramène la RMS radiale à
  0,429 fois la référence. À (N=64) sur tube, les facteurs
  sont 3,43 et 0,404. Sur hybride tube à 64, l'inversion réduit
  le maximum radial de la couche de raccord de 0,002730 à
  0,002182 alors que sa RMS augmente d'environ 5 %. Les
  diagnostics figés montrent aussi un écart axial intérieur
  non décroissant sur TRI anneau (RMS de 0,0630 à 0,0696
  entre 16 et 64). Le choix de diagonale change ce défaut
  sans changement du champ, du poids de quadrature ni du pas
  à (N) donné. Les données ne mesurent pas sa compensation
  locale entre les deux triangles d'un même carré.

### Reproduction, artefacts et points ouverts

Le pilote accepte `domaine [N_max [topologie [N_min [facteur]]]]`.
Le facteur multiplie (N) pour le nombre de pas grossiers. La seconde
avance double ce nombre. En l'absence de topologie, l'ancien appel
QUAD reste valide. Avec les outils épinglés installés, on peut
construire la cible Release et produire les quatre séries principales
ainsi, dans un nouveau répertoire de résultats.

```bash
source tools/quality-versions.sh
quality_python_paths
build="$quality_dir/build/gcc-release"
"$cmake_dir/bin/cmake" -S . -B "$build" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_MAKE_PROGRAM="$ninja_dir/ninja" \
  -DCMAKE_CXX_COMPILER="$(command -v g++)" -DPython3_EXECUTABLE="$cad_dir/python" \
  -DBUILD_VERIFICATION=ON -DBUILD_TESTING=ON -DBUILD_RPA_PARAMETRIC_TESTS=OFF
"$cmake_dir/bin/cmake" --build "$build" --target cfd_axisymmetric_euler_mms
mkdir -p output/verification
out=$(mktemp -d output/verification/euler-mms-topologies.XXXXXXXX)
timeout --kill-after=.25s 119s bash -eu -c '
  for mesh in tri hybrid; do
    for domain in annulus axis; do
      timeout --kill-after=.25s 20s "$1/cfd_axisymmetric_euler_mms" \
        "$domain" 32 "$mesh" 8 8 > "$2/$mesh-$domain-8-32.csv"
      timeout --kill-after=.25s 23s "$1/cfd_axisymmetric_euler_mms" \
        "$domain" 64 "$mesh" 64 4 > "$2/$mesh-$domain-64.csv"
    done
  done
' _ "$build" "$out"
```

La campagne du 6 décembre 2026 est conservée localement dans
`output/verification/euler-mms-topologies-20261206.23jRRloh/`.
`budget.csv` contient les commandes exactes, les gardes et les durées.
`summarize.py` produit notamment `error.csv`, `orders.csv`,
`time_ratio.csv`, `maximum.csv` et les tables de géométrie, de
défaut figé, de bilan et de coût. Les essais d'orientation utilisent
`tri-reversed` et `hybrid-reversed`, à 32 dans les deux domaines
puis à 64 sur tube. Les séries inversées de l'anneau s'arrêtent à 32.

Les tests Release `axisymmetric_euler`, `axisymmetric_euler_sod`,
`radial_expansion` et `axisymmetric_euler_verification` passent.
Le contrôle de formatage exhaustif passe. Deux tentatives clang-tidy
avec la politique épinglée, sur trois unités via la base Release
puis sur le seul pilote via la base Debug, ont atteint les gardes
de 18 s et 11,3 s. L'analyse statique reste donc non qualifiée
pour ce changement. Les suites complètes, les sanitizers, les
campagnes QUAD historiques et F4 n'ont pas été relancés.

Avant d'évaluer une reconstruction d'ordre deux, trois références
restent indispensables. Il faut mesurer la compensation des défauts
TRI entre les deux triangles d'un même carré sur état figé, isoler
l'effet des fermetures à la frontière dans une expérience dédiée et
vérifier le traitement des moments pondérés par (r) et de la
source géométrique dans la première couronne. Les comparaisons devront
conserver la bande de raccord fixe et publier aussi les maxima, car
un gain en moyenne globale peut coexister avec une concentration
locale. Une seconde famille hybride ou triangulaire indépendante
serait nécessaire pour généraliser un classement des topologies.
Aucun changement des flux de production ou de la source géométrique
ne découle de ces résultats.

## Targeted checks before second-order reconstruction

These checks use the same steady manufactured field, conservative
cell averages, integrated manufacturing source and mesh families as
above. The new driver modes are confined to verification. The default
run continues to use the production fluxes, sources and time stepping.

### Frozen defects and triangle-pair compensation

Use the integrated rate \(D_C=-\sum_f\Phi_{Cf}^{h}+G_C^h+S_C\)
on the exact conservative cell averages. The physical face integral
\(\Phi_{Cf}^{*}\) uses the outward normal and independently integrates
the analytical flux with \(2\pi r\,ds\). Split \(D_C\) into
\(\Phi^{*}_{Cf}-\Phi^h_{Cf}\) on the sibling diagonal, other
interior faces and physical boundaries, plus \(G_C^h-G_C^*\)
and the analytical balance remainder \(G_C^*+S_C-\sum_f\Phi^*_{Cf}\).
The last term measures source/flux quadrature and arithmetic closure.
The maximum absolute discrepancy between the sum of those terms and
the actual assembled rate was \(1.36\times10^{-16}\).

For a parent square \(P\), sum \(D_P=\sum_{C\subset P}D_C\)
before dividing by \(V_P=\sum_{C\subset P}V_C\). The reported
norms over either triangle or parent units are
\(L_1=\sum |D|/\sum V\),
\(L_2=(\sum D^2/V\,/\,\sum V)^{1/2}\), and
\(L_\infty=\max |D|/V\). The tables also retain the integrated
\(\sum |D|\) and \(\max|D|\), and the fraction
\(1-\sum_P|D_P|/\sum_C|D_C|\) for each term and component.
The interior region excludes fixed-width strips of width \(1/8\)
along all four sides. The axis-strip and first-row results are
reported separately. Parent membership follows the deterministic
square grid, with exactly two triangles per split parent.

| Component | Interior cancellation at \(N=64\) | Interior triangle \(L_2\) slope | Interior parent \(L_2\) slope |
|---|---:|---:|---:|
| \(\rho\) | 89.6–97.5% | −0.117 to −0.089 | 1.031–1.069 |
| \(\rho u\) | 88.9–97.5% | −0.064 to −0.057 | 1.012–1.028 |
| \(\rho v\) | 86.1–89.8% | −0.005 to 0.015 | 1.003–1.004 |
| \(\rho E\) | 89.4–97.6% | −0.115 to −0.088 | 1.029–1.068 |

Ranges span both diagonal orientations and both domains. Slopes
are \(\log_2(e_{32}/e_{64})\). Global parent \(L_2\) slopes are
about 0.49–0.59. The sibling-diagonal term cancels exactly by face
conservation. The other interior faces survive the sum with the
sign of the parent exterior. Their errors can compensate across the
two triangles. Physical boundary and geometric-source contributions
also survive and have their own cancellation fractions.

At the axis, the two diagonal orientations give first-row
\(\rho v\) RMS values of 0.2423 and 0.1687 per triangle at \(N=64\),
and 0.1824 and 0.1613 per parent. The parent slopes are 0.0002 and
−0.0114, with zero cancellation of the total integrated radial
component between siblings. For the reversed diagonal at that level,
the separate parent RMS values are 0.1617 for the other interior
faces, 0.0206 for the geometric source and 0.0026 for boundary faces.
The analytical remainder is at roundoff scale. These RMS values
are norms of signed terms and do not add as scalars. The aggregate
interior result measures the defect of a frozen state on this
particular pairing. The previously reported solution errors measure
the result of time evolution.

### Axisymmetric moments and source measure

For a meridional polygon \(C\), use the planar measure \(dA\),
the volume measure \(dV=2\pi r\,dA\), and the revolution-face
measure \(dS=2\pi r\,ds\). Let \(A_C=\int_C dA\),
\(c_A=A_C^{-1}\int_C(x,r)\,dA\) and
\(c_V=V_C^{-1}\int_C(x,r)\,dV\). The production
center is \(c_A\), and the production volume is
\(2\pi A_C(c_A)_r\). Dividing the axisymmetric radial momentum
equation by the cylindrical Jacobian gives a geometric source
\(p/r\) per unit physical volume. The integrated source is
\(2\pi\int_C p\,dA\), so its quadrature uses **planar pressure
moments**. The production approximation is \(2\pi A_C\,p(\bar U_C)\).

The oracle integrates \(1,\xi,\eta,\xi^2,\xi\eta,\eta^2\) in
local coordinates on the parent unit square. For rectangles it
uses products of one-dimensional integrals. For triangles it uses
\(\int_C\prod_i\lambda_i^{a_i}\,dA
=2A_C\prod_i a_i!/(2+\sum_i a_i)!\) in barycentric coordinates.
The weighted moments follow by multiplying by \(r_i+h\eta\)
before integration. On a face of length \(\ell\), oriented from
\(r_a\) to \(r_b\), the exact moments of the segment coordinate
\(s\in[0,1]\) are
\(M_k=2\pi\ell[r_a/(k+1)+(r_b-r_a)/(k+2)]\).
In particular \(M_0\) is the revolution area and all moments
are zero on the axis face.

Across all checked QUAD, TRI and hybrid levels, both domains
and the first axis row, the maximum absolute errors in normalized
planar and volume moments were zero at the reported precision and
\(1.11\times10^{-16}\), respectively. The maximum relative error
in the measures and geometric-source coefficient was
\(2.21\times10^{-16}\), the maximum normalized planar-center error
was \(2.39\times10^{-15}\), and the maximum relative face-moment
error was \(4.25\times10^{-16}\). Zero reference measures use an
absolute error. The independent reductions reject discrepancies
above \(2\times10^{-13}\). These are checks on straight-sided
Cartesian parents and their right-triangle subdivisions.

For an affine conservative component \(q\), \(\bar q_V=q(c_V)\)
and \(c_V-c_A=\operatorname{Cov}_A((x,r),r)/(c_A)_r\).
The shift can be axial on triangles as well as radial. It is
\(O(h^2/r)\) at fixed positive radius and \(O(h)\) in the first
row. An axis-adjacent square has radial shift \(h/6\) and zero
axial shift. In the first-row triangles the maximum absolute axial
shift is \(h/12\) and the maximum radial shift is \(h/6\).
Using an exact gradient with the mean assigned to \(c_A\) would
already miss the affine field by the constant
\(\nabla q\cdot(c_V-c_A)\). For even regular fields the leading
radial variation is quadratic, and a radial momentum proportional
to \(r\) still exposes the full linear shift.

### Boundary isolation on the QUAD annulus

The frozen comparison retains internal fluxes and both sources
and subtracts the numerical-minus-analytical boundary discrepancy
from the outward flux. At \(N=64\), the flux-density RMS of the
axial-momentum error at the right boundary is \(2.95\times10^{-3}\),
compared with \(1.87\times10^{-4}\) at the inner wall and
\(9.93\times10^{-5}\) at the left boundary. The outer wall has
zero axial momentum flux in both evaluations for this field.
Its radial-pressure flux still contributes. In the outer right
corner the signed axial residual per volume is −0.253 with
the native boundary flux and −0.490 with the analytical flux.
The respective radial residuals are 0.175 and 0.364. Across the
four components the corner's interior and boundary flux errors
cancel by 60.5–68.3%, using
\(1-|D_{\rm int}+D_{\rm bdry}|/(|D_{\rm int}|+|D_{\rm bdry}|)\).
The breakdown by side and the fixed-width corner patch are in
the result tables.

The evolution check uses the same quadrature, sources and cell
averages for both modes, on \(N=32,64\) with \(4N\) and \(8N\)
steps to \(t=1/8\). In the verification variant only, the
integrated native boundary flux is removed and the analytical
outflow is inserted at every explicit step. The tighter-step global
errors are below. The native values agree with the historical QUAD
reference to its published precision.

| Component | Native \(L_2\), 32 → 64 | Native \(L_\infty\), 32 → 64 | Analytical-flux \(L_2\), 32 → 64 | Analytical-flux \(L_\infty\), 32 → 64 |
|---|---:|---:|---:|---:|
| \(\rho\) | 0.00251 → 0.00131 | 0.00741 → 0.00443 | 0.00418 → 0.00280 | 0.0476 → 0.0633 |
| \(\rho u\) | 0.00335 → 0.00190 | 0.0131 → 0.00936 | 0.00633 → 0.00430 | 0.0798 → 0.0972 |
| \(\rho v\) | 0.00199 → 0.00107 | 0.00427 → 0.00244 | 0.00355 → 0.00236 | 0.0213 → 0.0497 |
| \(\rho E\) | 0.00997 → 0.00521 | 0.0311 → 0.0191 | 0.0175 → 0.0118 | 0.210 → 0.276 |

The largest time-step difference divided by the finer-step error
was 0.63% across the reported comparisons. The analytical-flux
variant reached the common final time with positive densities
and pressures (minima 1.0063 and 1.0086), a maximum production CFL
diagnostic of 0.190 and an absolute inventory defect below
\(2.7\times10^{-16}\). Its maxima occur in the outer downstream
corner. Removing dependence on the interior state also removes
the boundary feedback for perturbations. The native CFL diagnostic
does not certify stability of this different evolution problem.
The experiment isolates an effect that depends on the discrete
closure. It gives no general stability or convergence guarantee
for imposed analytical fluxes. The two levels suffice for this
comparison and no \(N=128\) run was needed.

### Requirements for second order

- Anchor a linear conservative reconstruction at \(c_V\), or
  correct the intercept at \(c_A\) by the exact first moment,
  so that reconstruction preserves the input mean. Verify affine
  reproduction on interior, boundary, interface and first-row
  stencils with well-conditioned rank two geometry.
- Enforce axis parity in reconstruction: density, axial momentum
  and total energy are even in \(r\); radial momentum is odd.
  At a regular axis the radial momentum vanishes and the even
  fields have vanishing radial derivatives. Verify affine fields
  where compatible with parity, and use even quadratic/odd linear
  manufactured data for axis stencils. Any reflected stencil must
  also reflect the location representing the interior mean.
- Evaluate a shared oriented numerical flux at common face
  quadrature points and use its integrated contribution with
  opposite signs in the two neighbors. Choose quadrature consistent
  with \(2\pi r\,ds\) and with the order of the reconstructed flux.
- Integrate reconstructed pressure against \(2\pi\,dA\). Preserve
  the constant-pressure identity
  \(\sum_f (\int_f 2\pi r\,ds)n_{f,r}=2\pi A_C\).
  Check constant pressure, the affine pressure contribution to the
  residual, and regular fields in the first row before any claim
  of full second-order convergence. The pressure of a conservative
  mean does not generally equal the planar mean of pressure.
- Build boundary traces compatible with incoming characteristics
  or wall impermeability and check downstream corners separately.
  Verify positive density and pressure at the reconstructed states
  used by flux/source quadrature. Higher-order robustness and any
  limiting strategy need their own tests. Keep temporal error
  subdominant in spatial verification, and keep conservation
  checks separate from accuracy norms and maxima.

The existing least-squares gradient offers a candidate as a small
weighted linear solve and provides a rank check and mesh
connectivity traversal. Its present API uses planar centers and
scalar boundary data. Direct use with volume means would break the
affine test. Start with moment, rank and affine reconstruction
tests on the existing meshes before deciding whether to reuse part
of that implementation. The choice of stored versus computed
moment geometry and additional independent mesh families can be
deferred. The evidence supports beginning second-order
reconstruction development, with these local tests as its first
acceptance gate. It establishes no general ranking of mesh
topologies and demonstrates no defect requiring a production
first-order change.

### Reproduction and validation

The detailed record is in the local, ignored directory
`output/verification/euler-order-two-prerequisites.PnbBMtuw/`.
`SHA256SUMS` covers the raw and reduced CSVs, logs and run scripts.
`compensation.csv`, `moments_check.csv`, `boundary_comparison.csv`
and `boundary_sides.csv` are the reduced scientific tables.
`budget.csv` contains each command, elapsed duration, status and
external guard. The two scripts there capture the full bounded run
and the static-analysis scope. To reproduce the experiments after
building the Release verification target as above, use a fresh
result directory from the repository root.

```bash
evidence=output/verification/euler-order-two-prerequisites.PnbBMtuw
out=$(mktemp -d output/verification/euler-order-two-recheck.XXXXXXXX)
cp "$evidence/run-campaign.py" "$out/"
timeout --kill-after=.25s 110s python3 "$out/run-campaign.py"
timeout --kill-after=.25s 7s python3 verification/compressible/analyze_axisymmetric_euler_diagnostics.py "$out"
```

The main run took 29.41 s elapsed and 32.19 s across guarded
commands, including four targeted Release CTest checks and the
repository-wide format check. The analytical reductions took 6.35 s.
Final-build sentinels, repeat formatting and Python syntax took
3.45 s combined, for about 42.0 s cumulative excluding builds and
static analysis. At most three independent frozen jobs ran at
once. Each temporal job was serial with explicit step limits.
The two final numerical sentinels reproduce the earlier data
byte-for-byte after excluding timing, and a default TRI run matches
the historical numerical rows.

Targeted clang-tidy with LLVM 23.1.7 and the pinned policy passed
on all 22 translation units affected by the TRI, hybrid and new
diagnostic changes. The two updated driver units were rechecked
after corrections. The cumulative wall time was 66.63 s under
the separate 120 s allocation, with at most four concurrent jobs.
This result supersedes the earlier interrupted scope. The complete
C++ format and Python syntax checks passed. The full clang-tidy
scope, full CTest suite, sanitizers, historical MMS campaigns and
F4 were outside this validation.

To recheck the same static scope, prepare the documented GCC Debug
compilation database with tests and verification targets enabled
(`BUILD_RPA_PARAMETRIC_TESTS=OFF` for this scope), then copy the
qualification script into the fresh result directory and invoke it
from the repository root.

```bash
cp "$evidence/tidy-targeted.py" "$out/"
timeout --kill-after=.25s 119s python3 "$out/tidy-targeted.py" > "$out/tidy-summary.log"
```
