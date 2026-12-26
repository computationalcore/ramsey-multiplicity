# Ramsey Multiplicity K8

This is a paper with a new upper bound for the Ramsey multiplicity of K8, with its tables and a program that checks them.

Color every connection between many points red or blue. Some groups of 8 points will always have all their connections in one color. The question is how few such groups there can be. The paper shows

    c8 <= 0.630198121848 * 2^-27

It is a preprint, not peer reviewed.

* Paper: [ramsey-multiplicity-k8.pdf](ramsey-multiplicity-k8.pdf)
* Permanent record: [version 1.2](https://doi.org/10.5281/zenodo.25667267), [all versions](https://doi.org/10.5281/zenodo.25667266)

## Getting Started

These instructions will get you a copy of the project up and running on your local machine.

### Prerequisites

Python 3.9 or newer and NumPy.

### Installing

```sh
git clone https://github.com/computationalcore/ramsey-multiplicity-k8.git
cd ramsey-multiplicity-k8
pip install numpy
python3 check_k8.py words k8-32768.txt
python3 check_k8.py test
```

The first check compares the table with the paper and should report 0 entries that differ. The second one tests the program on small tables. Both take seconds.

The longer checks and the format of the tables are in [CHECKING.md](CHECKING.md).

## Limitations

- Nobody outside the project has checked the value yet
- The exact value comes from one program. A second one confirmed it modulo two random primes, on graphics cards. That variant is not included here

## Authors
Vin Busquet, Vinaverse
* [https://github.com/computationalcore](https://github.com/computationalcore)
* ORCID [0009-0001-9192-5687](https://orcid.org/0009-0001-9192-5687)

AI agents of Vina Science, a Vinaverse project I direct, ran the search and the computations and drafted the paper. The paper says how AI was used.

## License

The program is licensed under the MIT License - see the [LICENSE](LICENSE) file for details. The paper and the tables are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).

## Changelog

For details, check out [CHANGELOG.md](CHANGELOG.md).

## Acknowledgments
* [Thomas Shanahan](https://doi.org/10.5281/zenodo.25575628), for the pattern the search started from
* [Will Mitchell](https://doi.org/10.5281/zenodo.25615604), for the base coloring
* [Optimization problems](https://github.com/teorth/optimizationproblems), the public table of Terence Tao
