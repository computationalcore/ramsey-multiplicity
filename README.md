# Ramsey Multiplicity

These are upper bounds for the Ramsey multiplicity of K8 and K9, with our patterns, the programs that check them and the papers.

Color every connection between many points red or blue. Some groups of 8 points will always have all their connections in one color, and so will some groups of 9. The question is how few such groups there can be. The numbers c8 and c9 are the lowest possible shares of them when the number of points grows.

    8 points: c8 <= 0.612537775923 * 2^-27
    9 points: c9 <= 0.590860840223 * 2^-35

With random colors, the shares are 2^-27 and 2^-35. The colorings here have about 39% fewer groups of 8 and about 41% fewer groups of 9.

The value for 8 points is a shared one. The pattern is by [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent/tree/79aa000c8c43593224e1a0c81124efa903187259), an AI system, and L. King, of December 30: our pattern of December 29, itself King's table with one extra bit, with its chances tuned again. King's value is 0.612537781578. We gave the same twelve chances more digits, and that step is very small. The value for 9 points is our pattern of December 30 with five more chances and the first one tuned again, in groups as King uses them for 8 points.

Nothing here is peer reviewed.

* 8 points: [the newest value and how to check it](k8/FINER-CHANCES.md), [the extra bit](k8/EXTRA-BIT.md), and [our pattern](k8/NEW-PATTERN.md) with [its checks](k8/CHECKING.md)
* 9 points: [the pattern and how to check it](k9/NINE-POINTS.md), and why the count is right: [the older part](k9/WHY.md) and [the new part](k9/WHY-FIRST.md)
* 11 points: [a lower value, c11 <= 0.588872492880 * 2^-54](k11/ELEVEN-POINTS.md), Shanahan's pattern with chances in both directions. It is not in a paper yet
* New paper, 9 and 8 points: [draft 0.1](paper/draft-0.1/ramsey-multiplicity-k9-k8.pdf) of January 1, 2027, with our newest values for both. It is not peer reviewed and still incomplete. Its last section lists what is missing
* First paper, 8 points, with the older value 0.630198121848: [version 1.2](paper/ramsey-multiplicity-k8.pdf), with a [permanent record](https://doi.org/10.5281/zenodo.25667267)

## The Patterns

| 8 points | 9 points |
|---|---|
| ![](assets/pattern-k8.png) | ![](assets/pattern-k9.png) |

Every point gets a label with two numbers, u and z. The color of a connection depends only on the difference between the two labels. Each small square is one difference, with u from left to right and z from top to bottom. Dark red is red, light blue is blue. The yellow squares are red with a chance between 0.9374 and 0.9961. The picture for 8 points shows our pattern of December 28. In the pattern for 9 points, the red squares from row 32 on are red only with the chance 0.99934, which the picture does not show. The newest value for 9 points also has five chances in the first row, and 0.99966 in place of 0.99934. The picture does not show them either.

Only the first rows are special. Below them, both pictures follow one simple rule.

## The Record So Far

Lower is better. These are the main steps for 8 points, times 2^-27 and rounded up. The steps for 9 points are on [their page](k9/NINE-POINTS.md).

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
| 0.6301982 | our first paper | December 26, 2026 |
| 0.6177882 | King | December 27, 2026 |
| 0.6125809 | our second pattern | December 28, 2026 |
| 0.6125414 | King, from our second pattern with three more mixed groups | December 29, 2026 |
| 0.6125410 | our third pattern, King's table with one extra bit | December 29, 2026 |
| 0.61253779 | King and L. King, our third pattern with its chances tuned again | December 30, 2026 |
| **0.61253778** | **the pattern of King and L. King, its chances with more digits by us** | December 31, 2026 |

The true answer is not known. The best proven lower bound we know, by [Shanahan](https://doi.org/10.5281/zenodo.25575626), is about 1,500 times smaller, so there is a lot of room between the two.

## Getting Started

These instructions will get you a copy of the project up and running on your local machine.

### Prerequisites

* [Python 3.9+](https://www.python.org/downloads)
* [NumPy](https://numpy.org), installed below from `requirements.txt`
* For some of the exact counts only: a C++17 compiler such as g++, see [8 points](k8/EXTRA-BIT.md) and [9 points](k9/NINE-POINTS.md)

### Installing

Clone the repository:

```bash
git clone https://github.com/computationalcore/ramsey-multiplicity.git
cd ramsey-multiplicity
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

**Go to the folder for 8 points**

```bash
cd k8
```

**Test the program on small tables**

```console
$ python check_k8.py test
2 parts, probabilities in 3ths: same as the sum over all 256 ordered 8-tuples
4 parts, probabilities in 7ths: same as the sum over all 65536 ordered 8-tuples
4 parts, probabilities in 1000ths: same as the sum over all 65536 ordered 8-tuples
```

This takes seconds. The checks of the values take from minutes to days. They are in [k8/CHECKING.md](k8/CHECKING.md), with the format of the tables. The commands for 9 points are on [their page](k9/NINE-POINTS.md).

## Limitations

- The programs of [titi208](https://github.com/titi208/ramsey-k9/tree/5ffab7a08e13d0f31a88287b5ac7a861b81b765a) give our 9-point value of December 29. King and L. King report that an approximate calculation of theirs agrees with our 8-point value of December 29 to about 11 digits. We know of no other check from outside the project
- The search does not show that a pattern is the best possible

## Authors
Vin Busquet, Vinaverse
* [https://github.com/computationalcore](https://github.com/computationalcore)
* ORCID [0009-0001-9192-5687](https://orcid.org/0009-0001-9192-5687)

AI agents of Vina Science, a Vinaverse project I direct, ran the searches and the computations, and wrote the programs and the drafts of the papers. The papers say how AI was used.

## License

The programs are licensed under the MIT License - see the [LICENSE](LICENSE) file for details. The papers, the pictures and the tables are under [CC BY 4.0](LICENSE-CC-BY-4.0.txt).

## Contributing

For details, check out [CONTRIBUTING.md](CONTRIBUTING.md).

## Changelog

For details, check out [CHANGELOG.md](CHANGELOG.md).

## Acknowledgments
* [King](https://github.com/kingworks-dev/ramsey-multiplicity-k8-bent), an AI system, for the form of the newer patterns, and King and L. King for the value for 8 points before ours and its table, on which ours is built
* [Thomas Shanahan](https://doi.org/10.5281/zenodo.25575628), for the pattern our first search started from
* [Will Mitchell](https://doi.org/10.5281/zenodo.25615604), for the base coloring
* [Optimization problems](https://github.com/teorth/optimizationproblems), the public table of Terence Tao
