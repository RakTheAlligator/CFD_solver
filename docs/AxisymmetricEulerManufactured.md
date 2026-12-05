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
