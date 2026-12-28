# Family 192 · Nine signs suffice for a gain in retained variance

**Nine is the smallest dimension in which an observation can retain
more variance than its degree cost.** With three outputs the example
has variance $81/16$ at cost five. The sharp unrestricted value on
nine signs at that cost is $36/7$, achieved with four outputs. On ten
signs at cost five the sharp value is $11/2$.

The [proof](PROOF.md) gives the construction in a few lines. Split nine
independent signs into three triples. Flag the unanimous triples. If
the flags all agree, report zero. Otherwise, take the unique cyclic
transition from a unanimous triple to a mixed one and report three
times the unanimous sign. Each nonzero cell has probability $9/32$,
and each label equals the conditional mean of the total sum. The
zero cell has degree four, so one can split it by a sign and stay
within the cap of five.

These are finite observations. A Boolean readout is a separate step.
The two-output optima at cap five have variances $4$ and $289/64$
on nine and ten signs. Neither yields the strict Boolean violation.
There is no claim of iterated amplification here. Row 192 stays
`not-explicit`.

## Reproduce

Run in this directory using Python 3.10 or later, standard library only.
The recorded run used Python 3.13.15.

```sh
python3 check_observations.py
python3 -O check_observations.py --negative-control move-vertex  # must exit 1
sh reproduce.sh
```

The [recorded output](output.txt) has SHA-256
`5d89704ad479a330326715f0478b72016adbb91e5b3b6e07dce3b97c54233f6a`.
The shell replay compares it byte for byte, runs the tests, and requires
each of four deliberate errors to fail under ordinary Python and `-O`.

| Control | Error introduced |
| --- | --- |
| `move-vertex` | Move one point of the nine-sign binary partition. |
| `low-cost` | Claim degree four for all cells. |
| `small-binary` | Demand a nine-sign binary upper bound of $399/100$. |
| `high-multiplier` | Raise the coefficient of the gain in the ten-sign inequality from five to six. |

[observations.py](observations.py) computes every conditional mean and
checks each indicator by a full integer Walsh transform. [profiles.py](profiles.py)
enumerates necessary layer conditions, checking inequalities on individual
rows and every potentially improving three-cell combination.
[check_observations.py](check_observations.py) compares all extremal score
laws with the constructions. The derivation of the layer conditions and
the implications of the checked inequalities are written mathematics.
No optimizer output or floating-point tolerance enters the proof.
OR-Tools CP-SAT was used to explore partitions during discovery.

## Sources and scope

The [OpenAI introduction, lines 86–115](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex#L86-L115)
defines $T_F=\mathbb E[H_N\mid F]$, $v(F)=\mathbb E T_F^2$ and the cell
degree bound $D$. The specific phenomenon checked here is that
“cancellation allows retained variance to exceed that degree cost.”
The small extremal values and classification of score laws are additional
questions. The manuscript's [amplification criterion](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/01-observations.tex#L94-L118)
requires a gain on a broader class of inputs. Its reporting rules and
Gaussian arguments are distinct from this construction.

All source sections consulted are pinned at openai/math
`1581d4cbdd69a0faf34b2089614fe2a814316a6a`.

| File | SHA-256 |
| --- | --- |
| [00-introduction.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/00-introduction.tex) | `c1af2a21b1c43449234a2e525cfd77c6580681a7a7386356f9cf0e7036b703c3` |
| [01-observations.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/01-observations.tex) | `8e12855dbf6275d197ba61d4acbf0d3e1aabdd079ba83ca2d022a40475328fc0` |
| [02-reporting.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/02-reporting.tex) | `57ea4c0606a60b04dce3b5669a858dc0f9b9cbb79c90b2b5bd230a4e9cb7352b` |
| [03-alternatives.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/03-alternatives.tex) | `4d998ab33a8064f6a3187eb64635ef183effc602229ab6fc9bc3a573cb9919ac` |
| [04-mean-cost.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/04-mean-cost.tex) | `0476277015aef0f1d74b4e79de49b452888f142d8ffc072df8ee1467b4700fbe` |
| [05-weighted.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/05-weighted.tex) | `a537b9e0c7b4ad10925bf5f951cdbc390dfe2baf857fd5c7c02ce5606f68f040` |
| [06-small-width.tex](https://github.com/openai/math/blob/1581d4cbdd69a0faf34b2089614fe2a814316a6a/preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/build/sections/06-small-width.tex) | `69e971694cdd748ff681fd969254e86569395ae150b687a343d6a237139e4871` |

[O’Donnell and Servedio](https://doi.org/10.1137/060669309) and
[Blais, Tan and Wan](https://arxiv.org/abs/1506.01055) use conditional
sums in decision-tree bounds. The manuscript distinguishes general
low-degree cells from the subcubes of ordinary decision trees. The
[prior Family 192 bounds](https://doi.org/10.5281/zenodo.25433070)
already gave Boolean examples attaining singleton sums $2$ and $17/8$
in these dimensions. The rules here give another construction and
determine the retained variance even when the binary label probabilities
can be unequal. Searches of papers, preprints and code through
20 December 2026 found no earlier determination of the first dimension
for this variance gain or of these optimal laws. Priority remains
uncertain.

**Credit.** Alexander Richard Towell with substantial OpenAI Codex
(Shannon) assistance in derivation, search, verification and writing.
[MIT license](LICENSE).
