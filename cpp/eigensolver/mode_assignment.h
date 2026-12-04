#pragma once

#include <Eigen/Core>
#include <limits>
#include <stdexcept>
#include <vector>

// Rectangular Hungarian assignment. Costs are negative absolute overlaps.
inline std::vector<Eigen::Index> match_modes(const Eigen::MatrixXd& overlaps) {
    using Index = Eigen::Index;
    const Index rows = overlaps.rows(), columns = overlaps.cols();
    if (rows > columns || !overlaps.allFinite())
        throw std::invalid_argument("Mode matching requires finite overlaps and at least one candidate per mode.");

    std::vector<double> row_potential(rows + 1), column_potential(columns + 1);
    std::vector<Index> owner(columns + 1), predecessor(columns + 1);
    for (Index row = 1; row <= rows; ++row) {
        owner[0] = row;
        Index column = 0;
        std::vector<double> slack(columns + 1, std::numeric_limits<double>::infinity());
        std::vector<bool> visited(columns + 1, false);
        do {
            visited[column] = true;
            const Index active_row = owner[column];
            double step = std::numeric_limits<double>::infinity();
            Index next = 0;
            for (Index candidate = 1; candidate <= columns; ++candidate) {
                if (visited[candidate]) continue;
                const double cost = -std::abs(overlaps(active_row - 1, candidate - 1))
                    - row_potential[active_row] - column_potential[candidate];
                if (cost < slack[candidate]) {
                    slack[candidate] = cost;
                    predecessor[candidate] = column;
                }
                if (slack[candidate] < step) {
                    step = slack[candidate];
                    next = candidate;
                }
            }
            for (Index candidate = 0; candidate <= columns; ++candidate) {
                if (visited[candidate]) {
                    row_potential[owner[candidate]] += step;
                    column_potential[candidate] -= step;
                } else {
                    slack[candidate] -= step;
                }
            }
            column = next;
        } while (owner[column] != 0);

        // Augment the matching along the path to the free candidate.
        while (column != 0) {
            const Index previous = predecessor[column];
            owner[column] = owner[previous];
            column = previous;
        }
    }

    std::vector<Index> selected(rows);
    for (Index column = 1; column <= columns; ++column)
        if (owner[column]) selected[owner[column] - 1] = column - 1;
    return selected;
}
