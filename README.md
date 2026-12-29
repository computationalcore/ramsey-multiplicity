# Ramsey Multiplicity K8

This is a paper with a new upper bound for the Ramsey multiplicity of K8, with its tables and a program that checks them.

Color every connection between many points red or blue. Some groups of 8 points will always have all their connections in one color. The question is how few such groups there can be. The number c8 is the lowest possible share of them when the number of points grows.

    c8 <= 0.630198121848 * 2^-27

With random colors, the share of these groups is 2^-27. The coloring in the paper has about 37% fewer.

It is a preprint, not peer reviewed.

* Paper: [ramsey-multiplicity-k8.pdf](ramsey-multiplicity-k8.pdf)
* Permanent record: [version 1.2](https://doi.org/10.5281/zenodo.25667267), [all versions](https://doi.org/10.5281/zenodo.25667266)

## The Pattern

![](assets/k8-4096.png)

**The smallest of the three tables, 4,096 entries.** Each small square is the chance that a connection is red. Full red is always, full blue is never, and the colors between are the chances that the search tuned.

## How It Works

Every point gets one of 32,768 labels. How likely a connection is to be red depends only on the difference between the two labels, and a table gives that chance. Most entries are simply red or blue. A few are a chance between the two, and those few make the difference.

The base coloring is by Will Mitchell. Thomas Shanahan found a better pattern on top of it, and our search started from there.

Some changes only help together. After our first two changes the result was worse than before. Only with the third one it became better.

## The Record So Far

Lower is better. These are the main steps up to the paper, times 2^-27 and rounded up. Lower values came later, see [Newer Patterns](#newer-patterns).

| Value | Who | When |
|---|---|---|
| 1 | random colors | |
| 0.835 | Jagger, Šťovíček and Thomason | 1996 |
| 0.7002 | Deza, Franek and Liu | 2012 |
| 0.6336918 | Eriksson | December 10, 2026 |
| 0.6315083 | Mitchell | December 17, 2026 |
| 0.6309941 | Shanahan | December 23, 2026 |
| 0.6309937 | Tiruviluamala | December 25, 2026 |
| 0.6305793 | Coleman | December 26, 2026 |
| **0.6301982** | **this paper** | December 26, 2026 |

The true answer is not known. The best proven lower bound we know, by [Shanahan](https://doi.org/10.5281/zenodo.25575626), is about 1,500 times smaller, so there is a lot of room between the two.

## Newer Patterns

These came after the paper and are not in it yet.

* 8 points: c8 <= 0.612580807024 * 2^-27, in [NEW-PATTERN.md](NEW-PATTERN.md)
* 9 points: c9 <= 0.591191325706 * 2^-35, in [NINE-POINTS.md](NINE-POINTS.md)

## Getting Started

These instructions will get you a copy of the project up and running on your local machine.

### Prerequisites

* [Python 3.9+](https://www.python.org/downloads)
* [NumPy](https://numpy.org), installed below from `requirements.txt`
* For the nine-point program only: a C++17 compiler, see [NINE-POINTS.md](NINE-POINTS.md)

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

- Nobody outside the project has checked these values yet
- The exact value in the paper comes from one program. A second one confirmed it modulo two random primes, on graphics cards. That variant is not included here

## Authors
Vin Busquet, Vinaverse
* [https://github.com/computationalcore](https://github.com/computationalcore)
* ORCID [0009-0001-9192-5687](https://orcid.org/0009-0001-9192-5687)

AI agents of Vina Science, a Vinaverse project I direct, ran the search and the computations and drafted the paper. The paper says how AI was used.

## License

The programs are licensed under the MIT License - see the [LICENSE](LICENSE) file for details. The paper and the tables are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).

## Contributing

For details, check out [CONTRIBUTING.md](CONTRIBUTING.md).

## Changelog

For details, check out [CHANGELOG.md](CHANGELOG.md).

## Acknowledgments
* [Thomas Shanahan](https://doi.org/10.5281/zenodo.25575628), for the pattern the search started from
* [Will Mitchell](https://doi.org/10.5281/zenodo.25615604), for the base coloring
* [Optimization problems](https://github.com/teorth/optimizationproblems), the public table of Terence Tao
