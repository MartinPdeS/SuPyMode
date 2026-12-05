# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                            |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------------------------ | -------: | -------: | -------: | -------: | ---------: | --------: |
| SuPyMode/\_adaptive.py                          |      117 |        3 |       28 |        1 |     97.24% |86, 154-155 |
| SuPyMode/\_mode\_archive.py                     |       67 |        5 |       18 |        5 |     88.24% |32, 91, 106, 121, 127 |
| SuPyMode/\_solver.py                            |       40 |        1 |        2 |        1 |     95.24% |        64 |
| SuPyMode/cross\_section.py                      |       93 |       12 |       30 |        5 |     81.30% |78-79, 163, 188, 190, 194-197, 199-201 |
| SuPyMode/mode\_plots.py                         |      127 |       23 |       56 |       11 |     77.05% |27, 64, 67-68, 73, 80, 206-217, 293-294, 421, 429, 431, 433, 436-441 |
| SuPyMode/modes.py                               |      299 |       31 |       94 |       19 |     86.26% |167-169, 200, 214, 218, 246, 272, 304-313, 380, 389, 391, 412-414, 440, 527, 531, 536, 555-\>562, 559-\>562, 600, 605, 669-670, 755-756, 778, 807 |
| SuPyMode/plotter.py                             |      126 |       75 |       10 |        0 |     38.97% |107-142, 186-203, 209-224, 227-240, 243-259, 265-269, 274-284, 289-301, 307-327 |
| SuPyMode/plotting.py                            |       32 |        1 |       14 |        2 |     93.48% |85, 86-\>88 |
| SuPyMode/propagation.py                         |       95 |       33 |       18 |        4 |     63.72% |130, 173-\>175, 185-\>194, 194-\>181, 204-\>214, 221-228, 260-313 |
| SuPyMode/representation/adiabatic.py            |       29 |        2 |        6 |        2 |     88.57% |    53, 95 |
| SuPyMode/representation/beating\_length.py      |       23 |        2 |        4 |        2 |     85.19% |    73, 79 |
| SuPyMode/representation/field.py                |      133 |       42 |       50 |       19 |     61.20% |54, 74, 76-\>83, 87-88, 94-95, 101-102, 144, 168, 202-\>205, 227-260, 281-285, 316, 319, 325-326, 331, 334, 338, 341, 390-\>exit, 443-447, 466-\>469, 469-\>476, 476-\>479, 479-\>482 |
| SuPyMode/representation/normalized\_coupling.py |       26 |        2 |        6 |        2 |     87.50% |    51, 84 |
| SuPyMode/solver.py                              |      113 |       11 |       40 |        9 |     86.93% |52-53, 120, 136, 139, 149, 158, 161, 278, 280, 285 |
| SuPyMode/utils.py                               |       59 |       12 |       20 |        6 |     72.15% |39, 55-\>60, 97-103, 126, 157, 162, 172-174 |
| **TOTAL**                                       | **1430** |  **255** |  **402** |   **88** | **78.88%** |           |

4 files skipped due to complete coverage.


## Setup coverage badge

Below are examples of the badges you can use in your main branch `README` file.

### Direct image

[![Coverage badge](https://raw.githubusercontent.com/MartinPdeS/SuPyMode/python-coverage-comment-action-data/badge.svg)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

This is the one to use if your repository is private or if you don't want to customize anything.

### [Shields.io](https://shields.io) Json Endpoint

[![Coverage badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/MartinPdeS/SuPyMode/python-coverage-comment-action-data/endpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

Using this one will allow you to [customize](https://shields.io/endpoint) the look of your badge.
It won't work with private repositories. It won't be refreshed more than once per five minutes.

### [Shields.io](https://shields.io) Dynamic Badge

[![Coverage badge](https://img.shields.io/badge/dynamic/json?color=brightgreen&label=coverage&query=%24.message&url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FSuPyMode%2Fpython-coverage-comment-action-data%2Fendpoint.json)](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

This one will always be the same color. It won't work for private repos. I'm not even sure why we included it.

## What is that?

This branch is part of the
[python-coverage-comment-action](https://github.com/marketplace/actions/python-coverage-comment)
GitHub Action. All the files in this branch are automatically generated and may be
overwritten at any moment.