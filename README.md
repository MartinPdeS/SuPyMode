# Repository Coverage

[Full report](https://htmlpreview.github.io/?https://github.com/MartinPdeS/SuPyMode/blob/python-coverage-comment-action-data/htmlcov/index.html)

| Name                                            |    Stmts |     Miss |   Branch |   BrPart |      Cover |   Missing |
|------------------------------------------------ | -------: | -------: | -------: | -------: | ---------: | --------: |
| SuPyMode/\_adaptive.py                          |      127 |        7 |       34 |        4 |     93.17% |43, 92, 95, 164-165, 196-197 |
| SuPyMode/\_fem.py                               |      120 |      120 |       32 |        0 |      0.00% |     3-176 |
| SuPyMode/\_mode\_archive.py                     |       78 |        9 |       24 |        8 |     83.33% |33, 42-43, 45, 97, 112, 122, 137, 143 |
| SuPyMode/\_solver.py                            |       40 |        1 |        2 |        1 |     95.24% |        64 |
| SuPyMode/cross\_section.py                      |       93 |       12 |       30 |        5 |     81.30% |78-79, 163, 188, 190, 194-197, 199-201 |
| SuPyMode/grid/\_interfaces.py                   |       80 |       80 |       18 |        0 |      0.00% |     2-109 |
| SuPyMode/grid/base.py                           |       84 |       22 |       36 |       12 |     65.00% |23, 57, 59, 61, 63, 65, 67-70, 72-76, 102, 118, 120-123, 145, 148 |
| SuPyMode/grid/finite\_element.py                |       66 |       50 |       26 |        0 |     17.39% |44-58, 62-67, 82-117, 121 |
| SuPyMode/mode\_plots.py                         |      120 |       22 |       56 |       10 |     77.27% |26, 63, 66-67, 72, 79, 205-216, 292-293, 412, 414, 416, 419-424 |
| SuPyMode/modes.py                               |      337 |       32 |      116 |       20 |     87.64% |176-178, 209, 223, 227, 255, 281, 313-322, 389, 398, 400, 421-423, 460, 555, 559, 564, 578, 594-\>601, 598-\>601, 648, 653, 717-718, 803-804, 826, 855 |
| SuPyMode/plotter.py                             |      126 |       75 |       10 |        0 |     38.97% |107-142, 186-203, 209-224, 227-240, 243-259, 265-269, 274-284, 289-301, 307-327 |
| SuPyMode/plotting.py                            |       32 |        1 |       14 |        2 |     93.48% |85, 86-\>88 |
| SuPyMode/propagation.py                         |       96 |       32 |       18 |        2 |     66.67% |186-\>195, 205-\>215, 222-229, 261-314 |
| SuPyMode/representation/adiabatic.py            |       29 |        2 |        6 |        2 |     88.57% |    53, 95 |
| SuPyMode/representation/beating\_length.py      |       23 |        2 |        4 |        2 |     85.19% |    73, 79 |
| SuPyMode/representation/field.py                |      133 |       42 |       50 |       19 |     61.20% |54, 74, 76-\>83, 87-88, 94-95, 101-102, 144, 168, 202-\>205, 227-260, 281-285, 316, 319, 325-326, 331, 334, 338, 341, 390-\>392, 444-448, 467-\>470, 470-\>477, 477-\>480, 480-\>483 |
| SuPyMode/representation/normalized\_coupling.py |       26 |        2 |        6 |        2 |     87.50% |    51, 84 |
| SuPyMode/solver.py                              |      154 |       26 |       62 |       18 |     78.70% |54-55, 121, 137, 140, 144, 146, 148, 150, 152, 162, 170, 173, 193-196, 252-\>258, 281-291, 333, 336, 341, 344 |
| SuPyMode/utils.py                               |       59 |       12 |       20 |        6 |     72.15% |39, 55-\>60, 97-103, 126, 157, 162, 172-174 |
| **TOTAL**                                       | **1910** |  **549** |  **580** |  **113** | **68.19%** |           |

6 files skipped due to complete coverage.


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