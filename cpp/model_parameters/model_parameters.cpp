#include "model_parameters.h"

ModelParameters::ModelParameters(
    const pybind11::array_t<double> &mesh_py,
    const pybind11::array_t<double> &x_vector_py,
    const pybind11::array_t<double> &y_vector_py,
    const double dx,
    const double dy,
    const int debug_mode)
    :
        dx(dx),
        dy(dy),
        mesh_py(mesh_py),
        x_vector_py(x_vector_py),
        y_vector_py(y_vector_py),
        debug_mode(debug_mode)
{
    this->init();
}

void ModelParameters::compute_scaled_parameters() {
    dx_scaled = itr_list * dx;
    dy_scaled = itr_list * dy;
    wavenumber_scaled = itr_list * wavenumber;
}

// Definition of the friend function
std::ostream& operator<<(std::ostream& os, const ModelParameters& params) {
    os << "dx: " << params.dx
       << " dy: " << params.dy
       << " nx: " << params.nx
       << " ny: " << params.ny
       << " n_slice: " << params.n_slice;
    return os;
}


void ModelParameters::init() {
    nx = mesh_py.request().shape[1];
    ny = mesh_py.request().shape[0];

    mesh = NumpyInterface::convert_py_to_eigen<double>(mesh_py, ny, nx);
    x_vector = NumpyInterface::convert_py_to_eigen<double>(x_vector_py, nx);
    y_vector = NumpyInterface::convert_py_to_eigen<double>(y_vector_py, ny);

    mesh_gradient = get_rho_gradient_time_rho(mesh.cwiseProduct(mesh), y_vector, x_vector);
    mesh_gradient_py = NumpyInterface::eigen_to_ndarray<double>(mesh_gradient, {ny, nx});
}


void ModelParameters::initialize(
    const double wavelength,
    const double itr_initial,
    const double itr_final,
    const size_t n_slice
) {
    if (n_slice < 2)
        throw pybind11::value_error("The inverse taper ratio grid needs at least two slices.");
    initialize_grid(wavelength, Eigen::VectorXd::LinSpaced(n_slice, itr_initial, itr_final));
}

void ModelParameters::initialize_grid(double wavelength, const Eigen::VectorXd& ratios) {
    if (ratios.size() < 2 || !ratios.allFinite() || (ratios.array() <= 0).any())
        throw pybind11::value_error("The inverse taper ratio grid needs at least two positive finite slices.");
    const auto steps = ratios.tail(ratios.size() - 1) - ratios.head(ratios.size() - 1);
    if (!(steps.array() > 0).all() && !(steps.array() < 0).all())
        throw pybind11::value_error("The inverse taper ratio grid must be strictly monotonic.");
    this->n_slice = ratios.size();
    this->wavelength = wavelength;
    this->wavenumber = 2 * PI / wavelength;
    this->itr_list = ratios;
    this->ditr = std::abs(ratios[1] - ratios[0]);
    this->init();
    this->compute_scaled_parameters();
}
