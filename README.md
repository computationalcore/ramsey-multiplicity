# Ramsey Multiplicity K8

This is a paper with a new upper bound for the Ramsey multiplicity of K8, with its tables and a program that checks them.

Color every connection between many points red or blue. Some groups of 8 points will always have all their connections in one color. The question is how few such groups there can be. The paper shows

    c8 <= 0.630198121848 * 2^-27

It is a preprint, not peer reviewed.

![](assets/k8-4096.png)

This is the smallest of the three tables, with 4,096 entries. Each small square is the chance that a connection is red: full red is always, full blue is never, and the colors between are the chances that the search tuned.

* Paper: [ramsey-multiplicity-k8.pdf](ramsey-multiplicity-k8.pdf)
* Permanent record: [version 1.2](https://doi.org/10.5281/zenodo.25667267), [all versions](https://doi.org/10.5281/zenodo.25667266)

## Getting Started

These instructions will get you a copy of the project up and running on your local machine.

### Prerequisites

* [Python 3.9+](https://www.python.org/downloads)
* [NumPy](https://numpy.org), installed below from `requirements.txt`

### Installing

Clone the repository:

```bash
git clone https://github.com/computationalcore/ramsey-multiplicity-k8.git
cd ramsey-multiplicity-k8
```

Create and start a [virtual environment](https://docs.python.org/3/library/venv.html). It keeps the packages of this project apart from the others on your system.

On Linux/macOS:

```bash
python3 -m venv venv
source venv/bin/activate
```

On Windows `cmd`:

```bat
py -m venv venv
venv\Scripts\activate.bat
```

Install the dependencies:

```bash
pip install -r requirements.txt
```

## Usage

**Check that a table is the one in the paper**

```console
$ python check_k8.py words k8-32768.txt
k8-32768.txt: 32768 parts, probabilities in 1000ths
entries that differ from the tables of the paper: 0 of 32768
```

**Test the program on small tables**

```console
$ python check_k8.py test
2 parts, probabilities in 3ths: same as the sum over all 256 ordered 8-tuples
4 parts, probabilities in 7ths: same as the sum over all 65536 ordered 8-tuples
4 parts, probabilities in 1000ths: same as the sum over all 65536 ordered 8-tuples
```

Both take seconds. The checks of the values take from minutes to days. They are in [CHECKING.md](CHECKING.md), with the format of the tables.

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

## Contributing

For details, check out [CONTRIBUTING.md](CONTRIBUTING.md).

## Changelog

For details, check out [CHANGELOG.md](CHANGELOG.md).

## Acknowledgments
* [Thomas Shanahan](https://doi.org/10.5281/zenodo.25575628), for the pattern the search started from
* [Will Mitchell](https://doi.org/10.5281/zenodo.25615604), for the base coloring
* [Optimization problems](https://github.com/teorth/optimizationproblems), the public table of Terence Tao
