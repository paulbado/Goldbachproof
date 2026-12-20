# Mur II · point de reprise du 20 décembre 2026

**La fermeture à hauteur prescrite reste ouverte.** Les textes du jour sont des propositions de démonstration à relire. Les programmes contrôlent les inégalités numériques. Les nouvelles démonstrations analytiques ne sont pas formalisées dans Lean.

## Le test décisif

On cherche un premier $\ell\le P$ tel que $N-\ell$ ait un facteur premier strictement supérieur à $P$. On note $M=P/\log P$, $N=P^K$ et $t_q=\log_P q$. Pour $q$ premier, la somme
$$
 W_1=\frac1M\sum_{\ell\le P,\ \ell\ {\rm premier}}
              \sum_{q>P,\ q\mid N-\ell} t_q
$$
est positive exactement quand un tel témoin existe. Le terme $\ell=2$ ne peut pas à lui seul fournir une borne positive uniforme pour $W_1$ quand $P$ tend vers l'infini.

Pour $\tau=10^{-5}$, posons
$$
 D_j(b)=\frac{1}{M}\sum_{\substack{1<i\le P,\ P^-(i)>P^b\\2\le\Omega(i)\le j}}
 \sum_{P^{2/3}<q\le P^{1-\tau}} t_q
       \left(\frac1q-\mathbf1_{q\mid N-i}\right).
$$
Le symbole $P^-(i)$ désigne le plus petit facteur premier, et $\Omega$ compte les facteurs avec multiplicité.

Dans [la comparaison sur toute la bande](chatgpt-2026-12-20-residual-band.md), les estimations analytiques des 19 et 20 décembre donnent les implications suivantes pour $5/3\le K\le2$. Une seule des majorations de la colonne du milieu suffirait.

| Minoration proposée | Majoration encore à prouver | Conséquence |
|---|---|---|
| $W_1+D_6(.074)>.08146$ | $D_6(.074)\le.0783$ | $W_1>.00316$ |
| $W_1+D_5(.074)>.06335$ | $D_5(.074)\le.063$ | $W_1>.00035$ |
| $W_1+D_5(.081)>.01339$ | $D_5(.081)\le.013$ | $W_1>.00039$ |

La troisième ligne évite les indices à six facteurs. Elle impose une cible plus petite. Un estimateur valable sous l'hypothèse précise d'une famille défaillante suffirait à obtenir la contradiction.

## Ce qui a été majoré

- Au §5 de [la même note](chatgpt-2026-12-20-residual-band.md), on obtient $\sum_{p,q}|D_{p,q}|<.07550$ pour chaque $N$ sur le rectangle $.074<t_p\le.080$ et $2/3<t_q\le.80$, avec $p=P^-(i)$. Les autres couples sont exclus de cette somme. Il serait incorrect de retrancher ce coût d'une minoration portant sur un autre domaine sans traiter la différence.
- [Les estimations par fenêtres](chatgpt-2026-12-20-local-shift.md) donnent, sous les entrées indiquées, $D_6(.074)<.07821$ jusqu'à $K=1.673$ à l'exception de $O_A(H/(\log P)^A)$ hauteurs dans chaque intervalle de longueur $H=\lceil P^{1/4}\rceil$. Un premier échec peut encore tomber dans cet ensemble.
- [Le modèle sur les indices entiers](chatgpt-2026-12-20-finite-marginals.md) montre pourquoi des contrôles de progressions pris séparément peuvent laisser subsister un grand déficit. Ce modèle ne satisfait pas les divisibilités simultanées exigées du véritable entier $N$.

## Apport des résultats d'OpenAI

On utilise comme entrée précise la GRH pour les caractères de Dirichlet primitifs de la [famille 384](https://github.com/openai/math/blob/main/lean/docs/384.md). Les [contrôles indépendants](https://math.mit.edu/~drew/erh/) concernent les énoncés Lean. Les [familles 383](https://github.com/openai/math/blob/main/lean/docs/383.md) et [386](https://github.com/openai/math/blob/main/lean/docs/386.md) ne sont pas des hypothèses des calculs.

1. [La masse des paires](chatgpt-2026-12-20-grh-full-pairs.md) avant le crible de primalité de l'indice vaut $P J_c(K)+o(P)$ sous GRH pour $5/3\le K\le2-\varepsilon$. La preuve conserve la dépendance en $b$ des densités locales quand $N-i=bqr$. Après criblage elle donne le multiplicateur $4/(2-K)$, soit 12 au bord critique. Il reste à atteindre 2,27 pour la stratégie initiale.
2. [Les deux plus petits facteurs](chatgpt-2026-12-20-least-two.md) donnent, avec les entrées de la note, $A_1+A_2>.3436M$ puis $>.3456M$ avec GRH. Les $A_j$ comptent les témoins sans facteur carré, premiers avec $N$, dont l'indice a $j$ facteurs premiers tous supérieurs à $P^{.1}$. Ces bornes autorisent $A_1=0$.
3. [Le quatrième moment](chatgpt-2026-12-20-pair-trace.md) et [le crible de Selberg](chatgpt-2026-12-20-pair-selberg.md) donnent des multiplicateurs locaux de 11,526 et 11,262 à $K=5/3$. [L'extension](chatgpt-2026-12-20-pair-extension.md) porte sur $K-1<v<1$. Les gains locaux ne s'appliquent pas à toute la région.

## Reproduction

Exécuter depuis la racine de la branche avec les assertions activées.

```sh
python3 scripts/residual_band_20261220.py
python3 scripts/least_two_20261220.py
python3 scripts/pair_fourth_20261220.py
```

Le [premier script](../../scripts/residual_band_20261220.py) reprend les enveloppes rationnelles du crible. Le [deuxième](../../scripts/least_two_20261220.py) vérifie les bornes sur les témoins. Le [troisième](../../scripts/pair_fourth_20261220.py) vérifie les comparaisons d'exposants et de constantes du quatrième moment.
