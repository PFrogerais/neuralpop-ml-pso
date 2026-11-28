# neuralpop-ml-pso

Code de calcul de la thèse de doctorat :

> **Paul Frogerais**, *Modélisation et identification en épilepsie : De la dynamique des populations neuronales aux signaux EEG*,
> Université de Rennes 1 (LTSI), 2008. Direction : Jean-Jacques Bellanger, Lotfi Senhadji.
> Manuscrit en accès libre : [hal.science/tel-00362926](https://hal.science/tel-00362926)

Voir aussi : P. Frogerais, J.-J. Bellanger, F. Wendling, *Model-based measurement of epileptic tissue excitability*,
IEEE EMBS 2007, [doi:10.1109/IEMBS.2007.4352606](https://doi.org/10.1109/IEMBS.2007.4352606).

*English summary — C++ code (2006–2008) for maximum-likelihood estimation of the parameters of a stochastic
hippocampal neural population model from depth-EEG signals. The likelihood is computed with nonlinear Bayesian
filters (EKF, UKF, particle filter) or approximated with a moment-based criterion, and maximised with Particle Swarm
Optimization, optionally distributed with MPI (master/slave).*

---

## Principe

Un modèle dynamique non linéaire (ici un modèle de population neuronale de l'hippocampe) est écrit sous forme
**espace d'état continu-discret** :

```
dX = f(X, θ) dt + g(X, θ) dW        (dynamique : équation différentielle stochastique)
Y_k = h(X(t_k), θ) + V_k            (observation : signal EEG échantillonné)
```

Pour un jeu de paramètres θ, un **filtre bayésien non linéaire** parcourt le signal observé et fournit la
log-vraisemblance `log p(Y_1:N | θ)` (via les innovations pour les filtres de Kalman, via les poids pour le
filtre particulaire). Un **essaim particulaire (PSO)** explore l'espace des paramètres pour maximiser cette
vraisemblance ; chaque évaluation est indépendante, d'où une parallélisation naturelle maître/esclaves par MPI.

```
            ┌──────────── PSO (particle_swarm/) ─────────────┐
            │  θ_1, θ_2, … θ_Np   ──►  évaluations parallèles │  (MPI : mpi_communicator/)
            └───────────────────────────┬────────────────────┘
                                        │ θ
                     Likelihood (likelihood/)  ou  critère des moments (moment/)
                                        │
                 Filtre : EKF / UKF / SISR (filters/)
                                        │
          Modèle continu-discret + intégrateur SRK4 (models/)  ◄── signal EEG (signal/)
```

## Organisation du code

| Répertoire | Contenu |
|---|---|
| `models/` | Modèles espace d'état : `markovian_model`, `gaussian_linear_model`, `gaussian_nonlinear_model`, `ar_model`, `continuous_discrete_model` (dont l'intégrateur Runge-Kutta stochastique d'ordre 4 `SRK4_CD_Model`) et le modèle de l'hippocampe `hippocamp_model` (11 états). |
| `filters/` | Interface `Filter<V>` et filtres : Kalman (`kalman.h`), Kalman étendu (`extended_kalman_filter.h`), Kalman « unscented » (`unscentedkalman`), filtre particulaire SISR (`sisr`) avec échantillonneurs bootstrap et optimal, lois discrètes (`discretpdf`). |
| `likelihood/` | `Likelihood` : log-vraisemblance d'un signal pour un θ donné, via n'importe quel `Filter`. Sélection des paramètres inconnus. |
| `moment/` | `m_function` : critère alternatif par comparaison de caractéristiques statistiques (moments) entre signal observé et signaux simulés. |
| `particle_swarm/` | Optimisation par essaim particulaire : particule PSO à coefficient de constriction (φ ≈ 2,07), particule « fish », topologies en anneau, von Neumann, lbest et aléatoire ; outils MPI. |
| `mpi_communicator/` | Couche de communication MPI (messages sérialisables, envoi/réception, tableaux et listes). |
| `signal/` | Classe de signal (chargement, manipulation). |
| `gnuplot_i/` | Interface C vers gnuplot de N. Devillard (code tiers). |
| `fltk_widgets/` | Widgets d'interface graphique FLTK (paramètres du modèle, filtres, essaim, import de signaux…). |
| `mpi_project/EKFSW/` | Application complète : **EKF + vraisemblance + essaim**. `master/` (pilote l'essaim), `slave/` (évalue la vraisemblance), `probe/` (interface FLTK de préparation des projets), `common/` (lecture/écriture des fichiers projet, boucle d'optimisation). |
| `mpi_project/MOMSW/` | Même application avec le **critère des moments** à la place de la vraisemblance. |
| `Swarm_Analyser/` | Interface FLTK de visualisation des résultats d'essaim (fichiers `.swa`). |

## Modèle de l'hippocampe

Le modèle (`models/hippocamp_model.*`) a 11 états et ses paramètres sont réunis dans la structure `H_Param`.
Les valeurs par défaut sont celles du constructeur `Hippocamp::Hippocamp()`.

| Indice | Paramètre | Rôle | Défaut |
|---:|---|---|---:|
| 0 | `A` | Gain synaptique excitateur | 5 |
| 1 | `B` | Gain synaptique inhibiteur lent (dendritique) | 20 |
| 2 | `G` | Gain synaptique inhibiteur rapide (somatique) | 50 |
| 3 | `a` | Inverse de constante de temps excitatrice (s⁻¹) | 100 |
| 4 | `b` | Inverse de constante de temps inhibitrice lente (s⁻¹) | 30 |
| 5 | `g` | Inverse de constante de temps inhibitrice rapide (s⁻¹) | 350 |
| 6 | `MOY` | Moyenne du bruit d'entrée | 90 |
| 7 | `SIG` | Écart-type du bruit d'entrée | 2 |
| 8 | `GPH` | Gain de sortie | 1 |
| 9–15 | `C1`…`C7` | Constantes de connectivité entre sous-populations | 135, 108, 33,75, 33,75, 40,5, 13,5, 108 |
| 16–18 | `v0`, `e0`, `r` | Paramètres de la sigmoïde | 6, 2,5, 0,56 |
| 19 | `To` | Constante de temps du filtre passe-haut de sortie | 0,32 |
| 20 | `Fech` | Fréquence d'échantillonnage (Hz) | 256 |
| 21 | `Fsim` | Fréquence de discrétisation de l'intégrateur (Hz) | 256 |

L'**indice** est la position du paramètre dans `H_Param`, comptée en `double` à partir de `A`. C'est cette valeur
qu'il faut écrire dans le fichier projet pour déclarer un paramètre comme inconnu (voir plus bas).
Attention : dans le fichier projet, les valeurs de `H_Param` sont lues dans un **autre ordre**
(`A B G C1…C7 g a b v0 e0 r To GPH MOY SIG Fech Fsim`, cf. `operator>>` dans `hippocamp_model.cpp`).

> ⚠️ Reportez-vous au chapitre du manuscrit consacré au modèle pour les équations et l'interprétation
> physiologique exacte de chaque constante. Ce tableau a été reconstitué à partir du code.

## Fichier projet

`master` prend en argument un fichier projet texte, lu dans cet ordre (`master.cpp`, `common/tools.cpp`) :

1. une ligne d'étiquettes (recopiée en en-tête des fichiers de résultats) ;
2. la configuration du filtre et du modèle (`Likelihood::Load` → `Filter::Load` → `Hippocamp::Load`) ;
3. les paramètres inconnus : leur nombre `N`, puis `N` indices dans `H_Param` (voir le tableau) ;
4. les signaux : leur nombre, puis un chemin de fichier `.dat` par ligne ;
5. les paramètres de l'essaim : `Nadv` (nombre d'informatrices par particule), `Np` (nombre de particules),
   `itmax` (nombre maximal d'itérations), `dev_min` (seuil d'arrêt sur la dispersion des scores), `Phi`
   (coefficient de constriction), puis `N`, les `N` bornes inférieures `Xmin` et les `N` bornes supérieures `Xmax`.

Chaque signal `xxx.dat` est optimisé à son tour. L'historique de l'essaim est écrit dans `xxx.swa`, que
`Swarm_Analyser` permet de visualiser. La meilleure position et son score sont affichés sur la sortie standard.

L'interface `probe` (FLTK) génère ces fichiers projet.

## Compilation (historique)

Le code a été développé en 2006–2008 sous macOS (Fink, PowerPC) et Linux, avec CMake. Il dépend de :

- [GSL](https://www.gnu.org/software/gsl/) ;
- [CPPLapack](https://cpplapack.sourceforge.net/) (non fourni) + LAPACK/BLAS ;
- [FLTK](https://www.fltk.org/) 1.x (interfaces graphiques uniquement) ;
- une implémentation MPI (LAM/MPI à l'époque, cf. `mpi_project/EKFSW/mpi/appfile`) ;
- gnuplot (visualisation).

La variable d'environnement `DEV` doit pointer vers la racine de ce dépôt. Exemple pour `EKFSW` :

```sh
export DEV=$PWD
mkdir -p build/master && cd build/master
cmake $DEV/mpi_project/EKFSW/src/master -DMPI_USED=1   # 0 pour une version séquentielle
make
```

Les `CMakeLists.txt` contiennent des chemins propres à l'environnement de l'époque (`/sw`, `-framework Carbon`…).
Ils devront être adaptés pour une compilation actuelle.

## État du code et limites connues

Ce dépôt est une **archive** du code de thèse, publiée telle quelle à des fins de reproductibilité et de
référence. Problèmes connus :

- les graines aléatoires dépendent de `time(0)`, donc les résultats ne sont pas reproductibles à l'identique ;
- `Swarm::Init` (version sans MPI) peut boucler indéfiniment si aucune position initiale ne donne un score fini ;
- `Swarm::GetDeviation` divise par zéro si aucun score n'est fini ;
- `swarm_loop` libère avec `delete` un tableau alloué par `new[]` ;
- l'EKF met la covariance à jour sous la forme simple `R = Rp - K H Rp`, sans forme de Joseph ni forme racine carrée ;
- les paramètres inconnus sont repérés par arithmétique de pointeurs sur `H_Param` ;
- `mpi_communicator` lit l'adresse IP et le nombre de CPU par des commandes shell (`ifconfig`, `/proc/cpuinfo`) ;
- `EKFSW` et `MOMSW` dupliquent une partie du code (`common/`, `probe/image.h`).

## Équivalents modernes

Pour réutiliser la méthode aujourd'hui, ces bibliothèques maintenues couvrent les mêmes briques :

- **C++** : [Eigen](https://eigen.tuxfamily.org) (algèbre linéaire), [mherb/kalman](https://github.com/mherb/kalman)
  (EKF/UKF, y compris en racine carrée), [SMCTC](https://www.jstatsoft.org/v30/i06/) ou
  [LibBi](https://github.com/lawmurray/LibBi) (filtrage particulaire), [pagmo2](https://esa.github.io/pagmo2)
  (PSO parallèle) ;
- **Python/JAX** : [dynamax](https://github.com/probml/dynamax), [cuthbert](https://state-space-models.github.io/cuthbert),
  [particles](https://github.com/nchopin/particles), [PySwarms](https://pyswarms.readthedocs.io) ;
- **Julia** : [LowLevelParticleFilters.jl](https://github.com/baggepinnen/LowLevelParticleFilters.jl).

## Citation

Merci de citer la thèse (voir [`CITATION.cff`](CITATION.cff)) :

```bibtex
@phdthesis{frogerais2008,
  author = {Frogerais, Paul},
  title  = {Modélisation et identification en épilepsie : De la dynamique des populations neuronales aux signaux {EEG}},
  school = {Université de Rennes 1},
  year   = {2008},
  url    = {https://hal.science/tel-00362926}
}
```

## Licence

[MIT](LICENSE). Le répertoire `gnuplot_i/` est un code tiers de N. Devillard et n'est pas couvert par cette licence.
