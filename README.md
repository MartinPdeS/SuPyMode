# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                            |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------------------------ | -------: | -------: | -------: | -------: | ---------: | --------: |
| SuPyMode/plotter.py                             |      121 |       73 |       10 |        0 |     38.17% |107-142, 186-203, 209-224, 227-240, 243-259, 265-269, 272-281, 284-295, 301-321 |
| SuPyMode/propagation.py                         |       82 |       33 |       18 |        4 |     59.00% |77, 120-\>122, 132-\>141, 141-\>128, 151-\>161, 168-175, 207-260 |
| SuPyMode/representation/adiabatic.py            |       29 |        2 |        6 |        2 |     88.57% |    54, 96 |
| SuPyMode/representation/beating\_length.py      |       23 |        2 |        4 |        2 |     85.19% |    74, 80 |
| SuPyMode/representation/field.py                |      133 |       42 |       50 |       19 |     61.20% |55, 75, 77-\>84, 88-89, 95-96, 102-103, 145, 169, 203-\>206, 228-261, 282-286, 317, 320, 326-327, 332, 335, 339, 342, 391-\>exit, 444-448, 467-\>470, 470-\>477, 477-\>480, 480-\>483 |
| SuPyMode/representation/normalized\_coupling.py |       26 |        2 |        6 |        2 |     87.50% |    52, 85 |
| SuPyMode/solver.py                              |       42 |        1 |        8 |        1 |     96.00% |        78 |
| SuPyMode/superset.py                            |      290 |       32 |       90 |       18 |     85.79% |168-170, 201, 215, 219, 247, 273, 305-314, 382, 391, 393, 413-417, 443, 525, 546-\>553, 550-\>553, 591, 596, 630, 638, 698-699, 784-785, 808-811 |
| SuPyMode/superset\_plots.py                     |      127 |       23 |       56 |       11 |     77.05% |29, 66, 69-70, 75, 82, 208-219, 295-296, 423, 431, 433, 435, 438-443 |
| SuPyMode/utils.py                               |       67 |       18 |       22 |        6 |     66.29% |40, 56-\>61, 91-99, 116-122, 145, 176, 181, 191-193 |
| SuPyMode/workflow.py                            |      113 |       12 |       36 |        6 |     85.23% |149, 209-214, 267, 286-288, 333, 338-339, 365, 380 |
| **TOTAL**                                       | **1104** |  **240** |  **312** |   **71** | **74.93%** |           |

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