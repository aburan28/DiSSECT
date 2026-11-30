# DiSSECT: Distinguisher of Standard & Simulated Elliptic Curves via Traits

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://gitlab.fi.muni.cz/x408178/curve_analyzer/-/blob/master/LICENSE)
[![language](https://badgen.net/badge/language/python,sage/purple?list=/)](https://www.sagemath.org/)
[![traits](https://badgen.net/badge/traits/58/blue)](https://github.com/aburan28/DiSSECT/tree/master/dissect/traits)
[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/crocs-muni/DiSSECT/blob/master/dissect/analysis/playground.ipynb#offline=1)

DiSSECT is, to the best of our knowledge, the largest publicly available database of standardized elliptic curves (taken from our [sister project](https://neuromancer.sk/std/)) and offers generation of simulated curves according to the mentioned standards. The tool contains over 20 tests (which we call traits), each computing curve properties, ranging from classical algebraic ones to unconventional ones and those connected to implementations. After obtaining their empirical distributions, the traits allow us to compare the simulated curves to the standard ones. Finally, DiSSECT provides an easy-to-use interface for implementations of custom traits and their interactive visualization via Jupyter notebook.

DiSSECT is written in Python 3 and imports the SageMath library. The database of the standardized elliptic curves as well as the simulated ones with the results of the traits, including the visualization, can be found at https://dissect.crocs.fi.muni.cz/. DiSSECT is open-source and we welcome any collaborators who have an idea for a new trait, new simulation method, or just want to contribute in another way.

### Authors

- Vladimír Sedláček
- Vojtěch Suchánek
- Antonín Dufka

Thanks to Ján Jančár for help with the curve database and CRoCS members for fruitful discussions. Computational resources were supplied by the project "e-Infrastruktura CZ" (e-INFRA LM2018140) provided within the program Projects of Large Research, Development and Innovations Infrastructures.

# Installation

We recommend to use DiSSECT in Docker, as it avoids potential issues on the boundary of Sage and Python environments. If you still want to run DiSSECT locally, see the [Local setup](#local-setup) section.

## Docker container

To run the analysis notebook in a container, use the following command and access the provided link in your web browser.

```shell
docker run -it -p 8888:8888 crocsmuni/dissect
```

To use advanced components of DiSSECT, access the container directly:

```shell
docker run -it crocsmuni/dissect bash
```

## Local setup

### Full (requires `sage`)

If you plan on computing traits, you need to perform full instalation of DiSSECT using Sage.

```shell
git clone --recurse-submodules https://github.com/crocs-muni/DiSSECT.git
cd DiSSECT
sage --python3 -m venv --system-site-packages venv
source venv/bin/activate
pip install .
python -m ipykernel install --user --name=venv
jupyter notebook dissect/analysis/playground.ipynb
```

### Analysis-only

If you only need to access DiSSECT database, inspect the data, and perform analyses, Python-based installation will suffice.

```shell
git clone --recurse-submodules https://github.com/crocs-muni/DiSSECT.git
cd DiSSECT
python -m venv venv
source venv/bin/activate
pip install .
python -m ipykernel install --user --name=venv
jupyter notebook dissect/analysis/playground.ipynb
```

# Commands

To run these commands, you need a working installation of DiSSECT – either in an interactive container or a local one. If you plan to share files between host and the docker container, you may want to use a [bind mount](https://docs.docker.com/storage/bind-mounts/) (e.g., `--mount type=bind,src=/tmp/dissect,dst=/data`).

## Computing traits

DiSSECT provides two ways of computing traits: a simple one suitable for working with just JSON files, and more complex one that supports parallelization but requires database, intended mainly for large-scale trait computation.

To compute traits on a JSON of curves, use:
```shell
dissect-compute-json -t TRAIT_NAME -i CURVES_JSON [-o OUTPUT_JSON]
```

To compute traits with database, use:
```shell
dissect-compute-db -t TRAIT_NAME --database DATABASE_URL
```
By default, the command uses all available curves. You can filter them using optional arguments, see the help menu (`-h`).

### Higher-genus curves

The `elliptic_gluing` trait computes rational 2-torsion cyclic self-gluing
conditions and 3-torsion anti-isometries for elliptic curves. The
`elliptic_prym_covers` trait builds explicit genus-three double covers and
their genus-two Prym quotients. It reports a full 3-torsion field-degree score
only when the available arithmetic certifies every term. See the
[elliptic gluing and Prym guide](docs/elliptic_gluing_prym.md) for the NIST
examples, score bounds, and resource limits.

```shell
dissect-compute-json -t elliptic_gluing -i examples/nist_gluing_curves.json
dissect-compute-json -t elliptic_prym_covers -i examples/nist_gluing_curves.json --params '{"compute_score":0}'
```

This fork also accepts hyperelliptic equations, smooth projective plane curves,
cyclic trigonal covers, and canonical quadric-cubic intersections in genus four.
The `canonical_geometry` trait compares their genus, differential
space, Jacobian dimension and canonical map with elliptic curves.
`hyperelliptic_branch` measures the branch divisor and its Frobenius orbits
in odd characteristic. Existing elliptic traits return null outputs on these
higher-genus models.

Nine detailed traits add Frobenius polynomials and extension counts,
Honda-Tate Jacobian decomposition, Cartier/Hasse-Witt matrices, Newton
polygons, Weierstrass semigroups, automorphism groups, moduli invariants,
gonality and quotient maps, and complete local cover ramification. Explicit
maps to rational, elliptic, hyperelliptic, plane and trigonal targets are checked
algebraically. Separable maps receive local different divisors and
Riemann-Hurwitz checks; inseparable degrees are reported separately.

```shell
dissect-compute-json -t canonical_geometry -i examples/higher_genus_curves.json
dissect-compute-json -t hyperelliptic_branch -i examples/higher_genus_curves.json
dissect-higher-genus-report -i examples/detailed_covers.json -o covers-report.json
dissect-compute-json -t cover_ramification -i examples/detailed_covers.json --params '{"timeout":60}'
```

See [the higher-genus guide](docs/higher_genus_traits.md) for the model schema,
mathematical conventions, limitations and SageMath tests.
The [detailed arithmetic and covers reference](docs/detailed_cover_traits.md)
specifies every computation, map schema, completeness flag and resource bound.

Six [genus-specific traits](docs/genus_specific_traits.md) add Rosenhain
configurations and systematic degree-two elliptic-quotient discovery in genus
two, bitangents and explicit flex configurations in genus three, and canonical
quadric/pencil descent and tritangent configurations in genus four. Contact
divisors, Frobenius permutations, syzygetic conics and pencil-exchange witnesses
are returned as exact structured data.

```shell
dissect-higher-genus-report -i examples/genus_specific_curves.json -o genera-report.json
dissect-compute-json -t genus3_bitangents -i examples/higher_genus_curves.json --params '{"extension_degree":2,"timeout":120}'
dissect-compute-json -t genus4_tritangents -i examples/genus4_tritangent_curve.json --params '{"extension_degree":2,"max_incidence_tests":10,"timeout":120}'
```

Six more [traits for genus two and higher](docs/more_higher_genus_traits.md)
compute Richelot isogeny targets, explicit hyperelliptic twists, Jacobian
torsion ranks and rigorous bounds, symmetric-power and effective-divisor
counts, Frobenius-generated CM orders, and canonical equations and linear
syzygies. These include hyperelliptic canonical images in genera four and
five, with exact source-field equation checks.

```shell
dissect-higher-genus-report -i examples/more_higher_genus_curves.json -o more-genera-report.json
dissect-compute-json -t jacobian_torsion -i examples/more_higher_genus_curves.json --params '{"ell":3,"extension_bound":12}'
dissect-compute-json -t canonical_relations -i examples/more_higher_genus_curves.json
```

## Performing the analysis

To run analysis notebook, use the following command and select the `venv` kernel.
```
jupyter notebook dissect/analysis/playground.ipynb
```
Alternatively, you may try using the notebook directly in your browser using [Colab](https://colab.research.google.com/github/crocs-muni/DiSSECT/blob/master/dissect/analysis/playground.ipynb#offline=1).

### Automated analysis

In order to run automated analysis of trait results, feature vectors need to be constructed. They can be built from results of individual traits using repeated invocations of `dissect-feature_builder`. For example, the following sequence of commands builds set of feature vectors of `torsion_extension` and `small_prime_order` traits for 256-bit curves from the standard and simulated X9.62 categories.
```shell
dissect-feature_builder --trait torsion_extension --category x962 x962_sim --bits 256 --input features.csv --output features.csv
dissect-feature_builder --trait small_prime_order --category x962 x962_sim --bits 256 --input features.csv --output features.csv
```
By default, this command uses a dataset available from our database, but you may supply a different source using the `--source` option (url to a database).

The feature vectors output by the previous commands can be processed by the outlier detection script:
```shell
dissect-feature_outliers features.csv outliers.csv
```

If the outlier detection gave an interesting output, you may inspect features of a particular curve with:
```shell
dissect-feature_detail features.csv CURVE_NAME
```

Another approach to automated analysis implemented in DiSSECT is clustering. Clustering requires feature vectors curves of two distinct categories and running `feature_builder` with `--keep-category` option. Then, it can be run as:
```shell
dissect-feature_clusters features.csv outliers.csv
```

## Database

Command `dissect-database` provides a simple interface for import/export of database data. To use this command you have to provide database URL which should be a string in format `"mongodb://USERNAME:PASSWORD@HOST/"` (e.g., `"mongodb://root:password@mongo:27017/`) and select whether you want to `import` or `export` data.

Curves can be imported from a JSON file with the following command:
```shell
dissect-database [DATABASE_URL] import -i <CURVE_JSON>
```

Trait results can be imported using the same command, but the file name has to start with `trait_` prefix, for example, `trait_cofactor.json`:
```shell
dissect-database [DATABASE_URL] import -i <TRAIT_RESULTS_JSON>
```

To export curves, use:
```shell
dissect-database [DATABASE_URL] export --no-traits -o <CURVE_JSON>
```

To export a selected trait results, use:
```shell
dissect-database [DATABASE_URL] export --no-curves --trait <TRAIT_NAME> -o <TRAIT_RESULTS_JSON>
```

All records in the database can be exported and imported using the following commands.
```shell
dissect-database [DATABASE_URL] export [-o <DATABASE_TAR>]
dissect-database [DATABASE_URL] import [-i <DATABASE_TAR>]
```
