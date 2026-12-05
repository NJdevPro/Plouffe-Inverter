# Inverseur de Plouffe — portage Python

Portage en Python, avec une interface en ligne de commande, de
*Plouffe's Inverter Maple interface* (version du 18 septembre 2004,
© 1986-2004 Simon Plouffe, programme libre à redistribuer en citant la source).

Le programme cherche une forme close pour un nombre réel donné en décimal ou
sous forme d'expression.

## Installation

Python 3.9 ou plus récent, et mpmath :

    pip install mpmath gmpy2      # gmpy2 est facultatif mais accélère nettement

Les deux fichiers `plouffe_inverter.py` et `plouffe_tables.json` doivent rester
dans le même dossier.

## Commandes

| Commande | Procédure Maple | Rôle |
|---|---|---|
| `lookup x` | `pilook` | cherche x dans les tables de constantes |
| `smart x`  | `pismart` | cherche 165 transformations de x (x·3/4, x+1/3, 1/x, x², log x, exp x, Γ(x), ψ(x)…) |
| `dev x`    | `pidev` | 16 développements (fraction continue, fractions et produits égyptiens, base factorielle, base 2, Fibonacci, produit infini, sur x et 1/x) et recherche d'une fonction génératrice pour chacun |
| `lll x`    | `pilll` | PSLQ : x est-il une combinaison linéaire rationnelle des constantes d'une des 127 tables ? |
| `alg x`    | `pialg` | x est-il racine d'un polynôme à coefficients entiers de degré ≤ √(chiffres) ? |
| `all x`    | `piall` | smart, dev, lll et alg à la suite |
| `expand x` | (`r2cf`, `r2ef`…) | affiche un développement (`--type cf`, `ef`, `ep`, `aef`, `aep`, `fb`, `b2`, `b10`, `p`, `fib`, `phi`), et `-g` pour chercher une fonction génératrice |
| `tables`   | — | liste les tables ; `tables --show 6` affiche le contenu de la table 6 |

Options communes : `-d N` impose la précision de travail, `-v` affiche aussi les
échecs et les détails. Pour `lll` : `-t 1 6 12` limite la recherche à certaines
tables, `--full` parcourt les tables entières, `-j N` fixe le nombre de
processus parallèles (par défaut, tous les cœurs).

### Exemples

    $ python plouffe_inverter.py lll "3*Pi - 2/5*exp(1) + gamma"
    pilll : x = 8.914680894287294481850327251379846084531...  (110 chiffres, 11 constantes par table)
      résultat : x = 3*Pi - 2/5*exp(1) + gamma
                 [table 1 : Base constants, Pi, E, gamma, sqrt(2),...]

    $ python plouffe_inverter.py smart "exp(Catalan)"
      log(K)           = Catalan                  [table 1 : Base constants, ...]

    $ python plouffe_inverter.py dev "tan(1)"
      fraction continue de x : [1, 1, 1, 3, 1, 5, 1, 7, 1, 9, 1, 11, ...]
                               => ogf : (1 + x - x^2 + x^3)/(1 - 2*x^2 + x^4)

    $ python plouffe_inverter.py alg "sqrt(2) + 3^(1/3)"
      x est racine de : x^6 - 6*x^4 - 6*x^3 + 12*x^2 - 36*x + 1

## Saisie du nombre et précision

Le nombre est soit un décimal (`1.2020569031595942853997`), soit une expression :
`Pi`, `exp`, `ln`, `sqrt`, `GAMMA`, `Psi`, `Zeta`, `polylog`, `BesselJ`,
`LambertW`, `hypergeom`… (noms Maple ou mpmath), avec `^` ou `**` pour la
puissance. Un nombre négatif s'écrit directement (`lookup -0.5772…`, `lookup -pi`).

* Une **expression** est exacte : elle est recalculée à la précision voulue.
* Un **décimal** n'est connu qu'au nombre de chiffres saisis, qui borne la
  précision de travail. Écrivez `5/2` plutôt que `2.5` pour un nombre exact.

Précisions par défaut, reprises de l'original : 24 chiffres pour `lookup`,
`smart` et `dev`, 110 pour `lll` et `alg`. Le minimum est de 8 chiffres pour
les trois premières et de 16 pour `lll` et `alg`. Plus il y a de chiffres,
plus la recherche porte loin : avec 110 chiffres, `lll` combine 11 constantes
par table et `alg` va jusqu'au degré 10 ; avec 32 chiffres, ce n'est plus que
6 constantes et le degré 5.

`lll` dure environ 50 s sur un cœur à 110 chiffres (127 recherches PSLQ). Le
travail est réparti sur tous les cœurs.

## Différences avec le programme Maple

* **Partie web supprimée.** `pilook` et `pismart` interrogeaient la base en
  ligne de l'Inverseur (201 millions de constantes, sur
  `bootes.math.uqam.ca`), qui n'existe plus. Ils cherchent ici dans les
  **3 986 constantes à 110 chiffres** que le programme Maple contenait déjà
  pour `pilll` (127 tables : Γ, ψ, ζ, polylog, Bessel, Airy, Fresnel, Kelvin,
  hypergéométriques, zéros de ζ et de Bessel…). La couverture est donc bien
  plus faible que celle de l'Inverseur en ligne. `EISlook`, qui interrogeait
  l'OEIS via `lynx`, est également supprimé.
* **`guessgf` (paquetage gfun de Maple) est réimplémenté de façon réduite.** Le
  programme cherche une fonction génératrice rationnelle, ordinaire (`ogf`)
  ou exponentielle (`egf`), puis une récurrence à coefficients polynomiaux
  (ordre ≤ 3, degré ≤ 3). Chaque proposition doit être confirmée par au
  moins 3 termes surabondants. gfun traite en plus les fonctions génératrices
  algébriques et d'autres types.
* **Critère d'acceptation des relations PSLQ.** Maple utilisait
  `length(v) < Digits/3` pour `pilll` et `< Digits/2` pour `pialg`. Ici, la
  taille d'une relation est le nombre total de chiffres de ses coefficients
  non nuls, avec les mêmes seuils. Quand PSLQ trouve une relation entre
  constantes de la table qui n'implique pas x, la constante en cause est
  retirée et la recherche relancée, alors que Maple échouait dans ce cas.
* **Fraction continue.** Seuls les termes certains compte tenu de la précision
  sont conservés, alors que Maple retirait simplement les 3 derniers. Les
  rationnels sont développés jusqu'au bout (355/113 → [3, 7, 16]).
* **Ajouts.** Option `--full` (Maple ne testait que les 11 premières
  constantes de chaque table), calcul en parallèle, commandes `expand` et
  `tables`. `smart` cherche aussi x lui-même. Les formules trouvées sont
  simplifiées (préfixes rationnels regroupés, doublons fusionnés).
* **Petits défauts corrigés.** Libellé « Fibonacci rep of x » affiché pour 1/x,
  boucle infinie possible dans le produit égyptien alterné, divisions par zéro
  sur les rationnels.

## Fichiers

* `plouffe_inverter.py` : le programme.
* `plouffe_inverter.txt` : le programme originel, en Maple.
* `plouffe_tables.json` : les tables `val`, `noms` et `longnames`, extraites
  du source Maple.
* `test_plouffe.py` : 16 tests de non-régression (`python test_plouffe.py`,
  quelques secondes).
* `tools/extract_tables.py` régénère le JSON à partir du source Maple.
  `tools/verify_tables.py` recalcule les constantes avec mpmath : 3 773 sur
  3 986 concordent à 50 chiffres et aucune ne diffère. Les 213 autres
  (fonctions de Kelvin Her/Hei, `GammaVal[i]`) n'ont pas d'équivalent dans
  mpmath.
