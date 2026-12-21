# Goldbach et Williamson — Notes de recherche du 19 au 21 décembre 2026

Ce dossier rassemble quatorze notes du projet d’Idriss Olivier Bado. Elles complètent le [manuscrit principal](tex/closure-chain-reduction-and-obstruction.pdf) et la [note sur la hauteur fixée](tex/Goldbach_hauteur_fixe.pdf).

**Le Mur II général reste ouvert.** Les notes présentent des arguments à relire. Certaines conclusions supposent Elliott–Halberstam (EH) ou des hypothèses supplémentaires. Les programmes contrôlent des identités, des constantes ou des ensembles finis. Ils ne vérifient aucune hypothèse asymptotique.

## La famille 3p + 3 et le second moment

Pour suivre le dernier argument, lire successivement les notes sur la dispersion, le seuil et la saturation. La dernière examine l’effet hypothétique de zéros réels proches de 1. Une proportion de représentations qui tend vers zéro reste compatible avec l’existence d’un témoin.

| Note en PDF | Source | Contrôle fini |
|---|---|---|
| [Le Mur II aux hauteurs 3p + 3](tex/Goldbach_3p_plus_3.pdf) | [LaTeX](tex/Goldbach_3p_plus_3.tex) | [Verifier_3p_plus_3.cpp](../scripts/Verifier_3p_plus_3.cpp) |
| [Un échec en 3p + 3 peut-il se propager ?](tex/Propagation_Williamson_3p.pdf) | [LaTeX](tex/Propagation_Williamson_3p.tex) | [verifier_transfert_3p.py](../scripts/verifier_transfert_3p.py) |
| [Une condition de dispersion pour le Mur II](tex/Goldbach_dispersion_cofacteurs.pdf) | [LaTeX](tex/Goldbach_dispersion_cofacteurs.tex) | [dispersion_cofacteurs.py](../scripts/dispersion_cofacteurs.py) |
| [Le seuil du second moment à hauteur fixée](tex/Goldbach_seuil_hauteur_fixe.pdf) | [LaTeX](tex/Goldbach_seuil_hauteur_fixe.tex) | [seuil_hauteur_fixe.py](../scripts/seuil_hauteur_fixe.py) |
| [Saturation du second moment et zéros réels](tex/Goldbach_saturation_caracteres.pdf) | [LaTeX](tex/Goldbach_saturation_caracteres.tex) | [signes_quadratiques.py](../scripts/signes_quadratiques.py) |

## Hauteurs exceptionnelles et propagation

| Note en PDF | Source | Contrôle fini |
|---|---|---|
| [Goldbach et les sommes de deux semi-premiers](tex/Goldbach_deux_semipremiers.pdf) | [LaTeX](tex/Goldbach_deux_semipremiers.tex) | — |
| [Goldbach, deux semi-premiers et une progression exceptionnelle](tex/Goldbach_progression_exceptionnelle.pdf) | [LaTeX](tex/Goldbach_progression_exceptionnelle.tex) | [verifier_progression_exceptionnelle.py](../scripts/verifier_progression_exceptionnelle.py) |
| [Goldbach dans les progressions courtes](tex/Goldbach_progressions_courtes.pdf) | [LaTeX](tex/Goldbach_progressions_courtes.tex) | [verifier_progressions_courtes.py](../scripts/verifier_progressions_courtes.py) |
| [Un échec de Goldbach peut-il se propager aux hauteurs voisines ?](tex/Goldbach_propagation.pdf) | [LaTeX](tex/Goldbach_propagation.tex) | [verifier_propagation.py](../scripts/verifier_propagation.py) |

## Diviseurs, parité et intervalles courts

| Note en PDF | Source | Contrôle fini |
|---|---|---|
| [Le biais de Möbius qu’imposerait une exception à Goldbach](tex/Chen_Mobius_Goldbach.pdf) | [LaTeX](tex/Chen_Mobius_Goldbach.tex) | [certificat_chen_mobius.py](../scripts/certificat_chen_mobius.py) |
| [Goldbach par diviseurs complémentaires](tex/Goldbach_diviseurs_complementaires.pdf) | [LaTeX](tex/Goldbach_diviseurs_complementaires.tex) | [verifier_repliement.py](../scripts/verifier_repliement.py) |
| [Goldbach et les coefficients voisins](tex/Goldbach_transfert_marque.pdf) | [LaTeX](tex/Goldbach_transfert_marque.tex) | — |
| [Goldbach et la parité à hauteur fixée](tex/Goldbach_verrou_parite.pdf) | [LaTeX](tex/Goldbach_verrou_parite.tex) | — |
| [Goldbach dans les intervalles courts](tex/Goldbach_seuil_des_paires.pdf) | [LaTeX](tex/Goldbach_seuil_des_paires.tex) | — |

## Reproduire les contrôles

Depuis la racine du dépôt, utiliser Python 3.11 ou une version ultérieure avec SymPy et mpmath. Garder les assertions activées. Cette boucle exécute les neuf programmes Python associés aux notes.

```sh
set -e
for script in scripts/certificat_chen_mobius.py \
              scripts/verifier_repliement.py \
              scripts/verifier_progression_exceptionnelle.py \
              scripts/verifier_progressions_courtes.py \
              scripts/verifier_propagation.py \
              scripts/verifier_transfert_3p.py \
              scripts/dispersion_cofacteurs.py \
              scripts/seuil_hauteur_fixe.py \
              scripts/signes_quadratiques.py
do
    python3 "$script"
done
```

Le programme C++17 vérifie individuellement le cas $N=3p+3$ pour les 50 847 533 premiers impairs $p\le 10^9$. Le crible utilise environ 190 Mo de mémoire.

```sh
g++ -O3 -std=c++17 scripts/Verifier_3p_plus_3.cpp -o /tmp/verifier_3p_plus_3
/tmp/verifier_3p_plus_3
```

Pour reconstruire un PDF, compiler deux fois sa source avec pdfLaTeX. Par exemple, pour la dernière note, exécuter les commandes suivantes depuis la racine.

```sh
cd docs/tex
pdflatex -no-shell-escape -halt-on-error Goldbach_saturation_caracteres.tex
pdflatex -no-shell-escape -halt-on-error Goldbach_saturation_caracteres.tex
```
