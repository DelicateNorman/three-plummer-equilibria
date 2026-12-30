# Can three Plummer spheres have more than seven force equilibria?

A newly posed question by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions of 50% each.

Read [the illustrated proof](proof.pdf) or [its text](proof.md) for the statement, partial theorems and justification of the optional checker. The model uses three positive masses with noncollinear centers and one common positive Plummer radius. Count all distinct points of zero net force in the fixed field, including degenerate points.

## Try a candidate system

```sh
python3 -B check.py example.json --details
```

We used Python 3.12.3 and SymPy 1.14.0. The [input example](example.json) shows the three arrays or values to specify.

* The ordered triple of squared sides gives the squared side opposite each center.
* The three positive masses are ordered by the same centers.
* The squared core radius is common to all three.

Use the JSON keys shown and integers or rational strings. The example has exactly seven equilibria. Rational data do not require rational Cartesian coordinates.

The [checker](check.py) uses exact elimination and signed polynomial remainder sequences. See Sections 1 and 6 of the note. The optional details line gives three polynomial degrees, the number of resolved positive projected roots, and their sign sum. In the JSON result, count means an exact number of equilibria. A lower bound instead indicates that some positive projections could not be resolved by the chosen minor. The field at_least_eight has the following meanings for the tested input.

* CERTIFIED would prove the proposed bound false.
* REFUTED excludes this input as a counterexample.
* INCONCLUSIVE means some positive projections are unresolved and the recovered points alone do not disprove the bound. Permuting centers and corresponding side entries can change the projection and may help.

A real counterexample can also be proved by other methods. The mathematical question permits arbitrary real parameters.

## Reproduction

```sh
python3 -B check.py example.json
python3 -B check.py --test
python3 -B audit.py
```

Compare [check_output.txt](check_output.txt). The [independent audit](audit.py) uses scaled Cartesian coordinates, a different projective chart, subresultants, polynomial congruences and rational isolating intervals. It checks the two asymmetric counts, equilateral identities and curvature calculation. The test suite includes malformed inputs, false larger counts, known sign sums and an example where the projection is incomplete.

Use `python3 -B figure.py` with NumPy 2.6.0 and Matplotlib 3.11.2 for the [branch plot](branches.png). Run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler to regenerate the PDF. See [log.md](log.md) and the [selected timestamped technical excerpts](actions.jsonl) for the research record.
