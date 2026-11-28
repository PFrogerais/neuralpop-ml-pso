# modern/ : réimplémentation en C++23

Début d'une réimplémentation de référence de la méthode de la thèse, avec les outils actuels
(C++23, [Eigen](https://eigen.tuxfamily.org)). Le code de 2008 reste intact dans le reste du dépôt.

| Fichier | Contenu | Équivalent 2008 |
|---|---|---|
| `ekf.hpp` | Filtre de Kalman étendu (Cholesky, forme de Joseph, `std::expected`), log-vraisemblance, discrétisation RK4 d'un modèle continu-discret avec propagation des jacobiennes et simulation stochastique | `filters/extended_kalman_filter.h`, `likelihood/`, `SRK4_CD_Model` |
| `hippocampus.hpp` | Modèle de l'hippocampe à 11 états, paramètres nommés (valeurs du tableau 3.2 de la thèse) | `models/hippocamp_model.*` |
| `demo.cpp` | Tests (log-vraisemblance exacte sur un modèle linéaire, jacobiennes par différences finies) et profil de vraisemblance en A sur un signal simulé (cf. fig. 3.26) | — |

## Compilation

Il faut un compilateur C++23 (GCC ≥ 14 ou Clang ≥ 18), CMake ≥ 3.25 et Eigen 3.4 ou plus récent.

```sh
cmake -S modern -B modern/build
cmake --build modern/build
./modern/build/demo
```

Sortie attendue (extrait) :

```
[test 1] log-vraisemblance EKF = -209.8971680414, exacte = -209.8971680414, écart = 2.84e-14  OK
[test 2] jacobiennes : dérive 1.2e-10, RK4 (α=4) 9.4e-11  OK
...
  maximum en A = 6.00 (vraie valeur : 6)
```

Une évaluation de la vraisemblance (10 s de signal à 256 Hz, initialisation comprise) prend environ 20 ms
sur un cœur.

## Différences avec le code de 2008

- Les modèles sont décrits par des concepts C++20 (`DiscreteGaussianModel`, `ContinuousGaussianModel`) au
  lieu d'une hiérarchie d'héritage et de `dynamic_cast`.
- Il n'y a ni pointeur brut ni `new` : le filtre possède sa copie du modèle.
- Une seule factorisation de Cholesky sert au gain, au déterminant et à la forme quadratique, sans inversion
  explicite. La covariance est mise à jour sous forme de Joseph.
- Les erreurs sont typées (`std::expected<double, FilterError>`) au lieu de `log(0)`.
- Les tailles de matrices sont fixes (`Mat<11,11>`), donc tout est alloué sur la pile.
- Les générateurs aléatoires sont passés explicitement : les résultats sont reproductibles.
- Pour α > 1, les jacobiennes des sous-pas RK4 sont composées dans le bon ordre (J_{α−1}·…·J₀). Le code de
  2008 les multipliait dans l'ordre inverse, ce qui n'a pas de conséquence avec α = 1, la valeur retenue pour
  l'EKF dans la thèse.
- `C7` vaut 121,5 comme dans le tableau 3.2 de la thèse. Le constructeur de 2008 utilisait 108.

## Prochaines étapes

- Brancher l'optimisation par essaim particulaire via [pagmo2](https://esa.github.io/pagmo2), avec
  évaluation parallèle des particules.
- Ajouter l'UKF et le filtre particulaire derrière le même concept.
