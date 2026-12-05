#pragma once

#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include "../mesh/mesh.h"
#include "../utils/numpy_interface.h"


#define PI 3.1415926535897932384626f


class ModelParameters {
public:
    double wavelength;
    double wavenumber;
    double dx;
    double dy;
    double ditr;

    size_t nx;
    size_t ny;


    pybind11::array_t<double> mesh_py;
    pybind11::array_t<double> x_vector_py;
    pybind11::array_t<double> y_vector_py;
    pybind11::array_t<double> mesh_gradient_py;

    Eigen::MatrixXd mesh;
    Eigen::VectorXd x_vector;
    Eigen::VectorXd y_vector;
    Eigen::MatrixXd mesh_gradient;
    Eigen::VectorXd itr_list;
    Eigen::VectorXd dx_scaled;
    Eigen::VectorXd dy_scaled;
    Eigen::VectorXd wavenumber_scaled;
    size_t n_slice;

    int debug_mode = 0;

    ModelParameters() = default;

    ModelParameters(
        const pybind11::array_t<double> &mesh_py,
        const pybind11::array_t<double> &x_vector_py,
        const pybind11::array_t<double> &y_vector_py,
        const double dx,
        const double dy,
        const int debug_mode = 0
    );

    void compute_scaled_parameters();



    /**
     * \brief Overloads the output stream operator for ModelParameters.
     * \param os The output stream.
     * \param params The ModelParameters object.
     * \return The output stream.
     */
    friend std::ostream &operator<<(std::ostream &os, const ModelParameters &params);

public:
    void init();

    void initialize_grid(double wavelength, const Eigen::VectorXd& ratios);

    void initialize(
        const double wavelength,
        const double itr_initial,
        const double itr_final,
        const size_t n_step
    );
};


// -
