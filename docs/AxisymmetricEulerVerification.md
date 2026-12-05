# Vérification analytique de l’Euler axisymétrique

Première étape de la vérification d’ordre à partir de `6cd4181`. Le protocole
distingue la moyenne sur la cellule méridienne, la moyenne sur son volume de
révolution et la valeur au centroïde méridien. Il applique l’opérateur spatial
de production à des champs figés, puis mesure l’ordre temporel sur un
maillage fixe. La convergence spatiale de la solution 2D et le forçage MMS
sont des étapes ultérieures.

## Reproduction et bornes

Depuis la racine du dépôt, choisir un répertoire de compilation temporaire.

```sh
build_dir=$(mktemp -d /tmp/cfd-euler-check.XXXXXXXX)
cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON
cmake --build "$build_dir" --target cfd_axisymmetric_euler_verification_tests --parallel 4
ctest --test-dir "$build_dir" -V -R '^axisymmetric_euler_verification$'
```

Le test CTest a une limite externe de **40 s**. Pour lancer directement
l’exécutable, utiliser `timeout --kill-after=2s 40s "$build_dir/cfd_axisymmetric_euler_verification_tests"`.
Les deux cas figés font chacun cinq assemblages sur des grilles de
(2\times N_r), (N_r=4,8,16,32,64), sans intégration. L’onde d’entropie
utilise une seule grille (32\times8) et quatre séquences de 64, 128, 256
et 512 pas, soit **960 pas** et 245 760 mises à jour cellule–pas. Les quatre
séquences partagent une échéance interne de **30 s**, préparation incluse.
Une seconde tentative ou un pas différent de la cible fait échouer le
protocole. La sortie distingue préparation, avancement et post-traitement
pour l’étude temporelle. Le temps de compilation est mesuré séparément.

## Projection

Sur un polygone méridien \(C\), on intègre séparément avec \(dA=dx\,dr\) et
\(dV=2\pi r\,dx\,dr\). Ainsi \(\bar U_C=\int_C U\,dV/\int_C dV\).
Le projecteur utilise uniquement les sommets et la connectivité. Une
triangulation locale et une règle de Gauss-Legendre à neuf points dans chaque
coordonnée de la transformation de Duffy intègrent jusqu'au degré total 15
avec le poids de révolution, à l'arrondi près. L'exactitude annoncée suppose
un polynôme sur la cellule entière. Une cellule traversée par un raccord
entre expressions doit être découpée ou intégrée avec un contrôle adapté.

Les références sont des primitives analytiques, des moments de simplexe et
les moments fermés de l'expansion radiale. Le contrôle utilise un rectangle,
un triangle, un trapèze et trois anneaux, dont un mince. Par exemple, pour le
premier anneau radial \([0,h]\), le carré du rayon au centroïde vaut
\(h^2/4\), sa moyenne méridienne vaut \(h^2/3\) et sa moyenne volumique
vaut \(h^2/2\). L'initialisation et la comparaison temporelles portent sur
les quatre conservatives moyennées avec le poids volumique.

## Assemblage figé

Les valeurs ci-dessous sont des défauts **signés de taux volumique**, formés
par différence entre le taux discret et la quantité continue correspondante.
On utilise les aires et volumes analytiques des anneaux. Les signes sont
ceux du membre droit de l'équation d'évolution.

### Pression non uniforme

Pour \(u=v=0\), \(\rho=1\) et \(p=1+\beta r^2\), prendre \(\beta=0.75\).
Le taux radial continu sans forçage vaut \(-2\beta\langle r\rangle_V\).
La source de pression est approchée par \(G_C p(\bar U_C)\), avec
\(G_C/V_C=1/m\) pour un rayon méridien médian \(m\). Sur une couronne
d'épaisseur \(h\), la différence entre moyennes volumique et méridienne de
\(r^2\) vaut \(h^2/6\). Le défaut de source est donc
\(\beta h^2/(6m)\), soit **\(\beta h/3\)** pour \(m=h/2\).
Au rayon de face \(r_f\), la pression centrée déduite des deux moyennes vaut
\(1+\beta(r_f^2+h^2/2)\). Elle permet de retrouver la source à partir du
résidu radial assemblé. La dissipation de Rusanov ne contribue pas au résidu
de quantité de mouvement radiale ici, car son saut est nul. Le défaut combiné
de flux de pression et de source vaut \(-\beta h^2/(3m)\).
La somme des sources effectivement rapportée par l'assembleur est également
comparée à \(2\pi[1+\beta(1/3+h^2/6)]\) sur le tube unité.

| \(N_r\) | Source, axe | Total, axe | Source, couronne à partir de \(r=1/2\) | Total, même couronne |
|---:|---:|---:|---:|---:|
| 4 | 6.2500e-2 | −1.2500e-1 | 1.2500e-2 | −2.5000e-2 |
| 8 | 3.1250e-2 | −6.2500e-2 | 3.4722e-3 | −6.9444e-3 |
| 16 | 1.5625e-2 | −3.1250e-2 | 9.1912e-4 | −1.8382e-3 |
| 32 | 7.8125e-3 | −1.5625e-2 | 2.3674e-4 | −4.7348e-4 |
| 64 | 3.9063e-3 | −7.8125e-3 | 6.0096e-5 | −1.2019e-4 |

La décroissance est linéaire à l'axe et tend vers le second ordre à distance
finie, conformément au facteur géométrique \(1/m\).

### Dissipation de l'expansion radiale près de l'axe

On fige l'[expansion exacte](AxisymmetricEulerRadialExpansion.md) à \(t=0.25\).
Sa vitesse radiale vaut \(v=br\). Le flux de l'axe est nul. Au premier
vis-à-vis radial, \(S_f/V_1=2/h\). L'intégration de \(r\) avec le poids \(r\)
donne \(2h/3\) puis \(14h/9\), d'où un saut de quantité de mouvement
\((8/9)\rho b h\). La contribution au taux de la première couronne prédite par
Rusanov vaut **\(8\alpha_f\rho b/9\)**. Le facteur \(\alpha_f\) est calculé avec
les vitesses et pressions analytiques des moyennes conservatives, puis la
contribution est mesurée par soustraction du flux physique centré et de la
source au résidu de production.

La pression de chacune des deux moyennes est
\(p+(\gamma-1)\rho b^2\operatorname{Var}_V(r)/2\). Les variances sur les deux
couronnes valent \(h^2/18\) et \(13h^2/162\). En combinant ces pressions et
les flux d'advection centrés, le défaut de la partie centrée vaut
\(- (\gamma+69)\rho b^2 h/81\) par rapport au taux exact
\(-3\rho b^2\langle r\rangle_V\).

| \(N_r\) | \(\alpha_f\) | Dissipation mesurée et prédite | Défaut centré avec source | Défaut total |
|---:|---:|---:|---:|---:|
| 4 | 1.393708 | 0.634292 | −0.089000 | 0.545292 |
| 8 | 1.237841 | 0.563355 | −0.044500 | 0.518855 |
| 16 | 1.159985 | 0.527922 | −0.022250 | 0.505672 |
| 32 | 1.121077 | 0.510214 | −0.011125 | 0.499089 |
| 64 | 1.101627 | 0.501363 | −0.005562 | 0.495800 |

La dissipation mesurée et la prédiction coïncident à la tolérance du test.
Le terme centré décroît comme \(h\). La dissipation et le défaut total tendent
vers la même limite non nulle, \(8\rho b\sqrt{\gamma p/\rho}/9=0.492513\).
Il s'agit d'un défaut local de l'opérateur évalué sur l'état exact. Il ne
donne pas à lui seul l'ordre de la solution intégrée en \(L_\infty\).

## Temps physique sur maillage fixe

Dans le tube unité, prendre \(\gamma=1.4\), \(u=0.5\), \(v=0\), \(p=1\) et

\[
\rho=1+0.05(1+0.2r^2)B\left(\frac{x-3/8-u t}{1/8}\right),
\qquad
B(z)=\begin{cases}(1-z^2)^6 & |z|<1,\\0 & |z|\ge1.\end{cases}
\]

La densité satisfait l'advection axiale. Puisque la vitesse et la pression
sont constantes, les autres équations se réduisent à la même advection ou,
pour la quantité de mouvement radiale, à l'équilibre entre flux de pression
et source géométrique. Les conditions sont `Axis`, `SlipWall` et deux
`Farfield` à l'état uniforme \((\rho,u,v,p)=(1,0.5,0,1)\).
À \(t=0\) et \(t_f=1/8\), les extrémités du support coïncident avec des faces
axiales du maillage. La projection traite donc un polynôme par cellule.
Le test compare également la masse analytique intégrée à partir de
\(I_n=2n I_{n-1}/(2n+1)\), \(I_0=2\), pour \(I_n=\int_{-1}^1(1-z^2)^n dz\).

L'intégrateur de production utilise son CFL configuré à 0.4 comme borne.
Les cibles temporelles et les pas demandés sont dyadiques. Le test exige
leur égalité exacte avec les temps et pas acceptés, sans rejet. Il imprime
les normes \(L_1\), RMS et \(L_\infty\) des différences par composante.
Les deux premières utilisent les volumes de révolution. Toutes les échelles
de référence conservatives valent un dans ces unités. La pente est calculée
sur les RMS entre trajectoires adjacentes, avec un seuil d'interprétation de
\(10^{-12}\) et une plage de contrôle \([0.8,1.2]\) fixés dans le test.

| Pas | \(\Delta t\) | RMS \(\rho\) | RMS \(\rho u\) | RMS \(\rho v\) | RMS \(\mathcal E\) |
|---:|---:|---:|---:|---:|---:|
| 64 | 1.953125e-3 | 2.811278e-5 | 1.405639e-5 | 4.935150e-17 | 3.514097e-6 |
| 128 | 9.765625e-4 | 1.394891e-5 | 6.974453e-6 | 8.538715e-17 | 1.743613e-6 |
| 256 | 4.8828125e-4 | 6.948070e-6 | 3.474035e-6 | 6.949650e-17 | 8.685087e-7 |
| 512 | 2.44140625e-4 | — | — | — | — |

Chaque ligne compare la solution au niveau suivant. Les pentes sont
**1.011074** puis **1.005468** pour les trois composantes actives. Le
\(L_\infty\) de \(\rho v\) par rapport à zéro reste sous \(2\times10^{-16}\).
Il n'y a pas d'ordre interprétable pour cette composante. Les variations
de \(\rho u\) et \(\mathcal E\) sont proportionnelles à celles de \(\rho\)
pour cette onde. Les trois pentes concordantes ne constituent donc pas
trois excitations indépendantes. Par rapport à la moyenne analytique,
la RMS de densité reste entre \(8.00910\times10^{-3}\) et
\(8.00922\times10^{-3}\), au-dessus des écarts entre trajectoires et sans
décroissance régulière. Le maillage fixe impose le plancher spatial.
L'expansion radiale déjà documentée fournit un contrôle complémentaire avec
couplage radial et des pentes temporelles proches de un. Elle n'a pas été
relancée.

## Validation et décision

Le build Release ciblé avec GNU C++ 15.2 a demandé **12.33 s** de
compilation initiale, après **1.23 s** de configuration, puis une compilation
incrémentale du nouveau test après revue. Le test CTest a duré **0.43 s**,
dont environ **14 ms** de préparation, **399 ms** d'avancement de l'onde
et **0.10 ms** de post-traitement temporel. Les deux cibles historiques
d'expansion radiale ont été compilées pour vérifier la réutilisation des
normes, sans les exécuter. Aucune campagne F4 n'a été effectuée.

**Poursuivre avec la MMS stationnaire à quatre composantes.** La projection,
les défauts analytiques de l'assemblage et le contrôle temporel fournissent
des références séparées. La première série MMS devra mesurer l'ordre de
solution sur anneau, puis inclure l'axe et rapporter séparément sa première
couronne. Le défaut local constaté justifie cette distinction sans préjuger
des pentes de la solution 2D. La suite doit également conserver le contrôle
par division de pas et évaluer les erreurs de frontière et de raccord
TRI/QUAD indépendamment.
