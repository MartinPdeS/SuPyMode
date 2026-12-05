#include <string>
#include "eigensolver.h"
#include "mode_assignment.h"


void EigenSolver::initialize(
    const ModelParameters &model_parameters,
    const pybind11::array_t<double> &finit_difference_triplets_py,
    const size_t n_computed_mode,
    const size_t n_sorted_mode) {

    this->model_parameters = model_parameters;
    this->n_computed_mode = n_computed_mode;
    this->n_sorted_mode = n_sorted_mode;

    this->finit_difference_triplets = NumpyInterface::convert_py_to_eigen<double>(
        finit_difference_triplets_py,
        finit_difference_triplets_py.request().shape[0],
        finit_difference_triplets_py.request().shape[1]
    );

    this->compute_laplacian();

}


void EigenSolver::setup_boundaries(
    const std::string &left,
    const std::string &right,
    const std::string &top,
    const std::string &bottom
) {
    this->boundaries = Boundaries(left, right, top, bottom);
    if (this->model_parameters.debug_mode > 0)
        this->boundaries.print();
}

void EigenSolver::compute_laplacian() {
    size_t number_of_triplet = finit_difference_triplets.cols();

    this->identity_matrix = Eigen::SparseMatrix<double, Eigen::ColMajor>(model_parameters.mesh.size(), model_parameters.mesh.size());
    this->laplacian_matrix = Eigen::SparseMatrix<double, Eigen::ColMajor>(model_parameters.mesh.size(), model_parameters.mesh.size());

    this->identity_matrix.setIdentity();

    this->laplacian_matrix.reserve(number_of_triplet);

    // Populate the sparse matrix directly
    for (size_t i = 0; i < number_of_triplet; ++i) {
        int row = static_cast<int>(finit_difference_triplets(0, i));
        int col = static_cast<int>(finit_difference_triplets(1, i));
        double value = finit_difference_triplets(2, i);
        this->laplacian_matrix.insert(col, row) = value;
    }

    this->eigen_matrix = -1.0 * laplacian_matrix;
}

void EigenSolver::compute_finit_diff_matrix() {
    for (long index = 0; index < model_parameters.mesh.size(); ++index)
        this->eigen_matrix.coeffRef(index, index) = - this->laplacian_matrix.coeffRef(index, index) - pow(model_parameters.mesh(index) * k_taper, 2);
}

void EigenSolver::generate_mode_set()
{
    sorted_supermodes.reserve(n_sorted_mode);
    for (size_t mode_number = 0; mode_number < n_sorted_mode; ++mode_number)
        sorted_supermodes.emplace_back(mode_number, model_parameters, boundaries);
}

std::tuple<Eigen::MatrixXd, Eigen::VectorXd> EigenSolver::compute_eigen_solution(const double alpha)
{
    this->compute_finit_diff_matrix();

    Spectra::SparseGenRealShiftSolve<double> op(eigen_matrix);

    Spectra::GenEigsRealShiftSolver<Spectra::SparseGenRealShiftSolve<double>> eigs(
        op,
        n_computed_mode,
        6 * n_computed_mode + 1, // See https://spectralib.org/doc/classspectra_1_1geneigsrealshiftsolver
        alpha
    );

    eigs.init();

    const auto converged = eigs.compute(
        Spectra::SortRule::LargestMagn,
        this->max_iteration,
        this->tolerance,
        Spectra::SortRule::LargestMagn
    );

    if (converged < static_cast<Eigen::Index>(n_sorted_mode))
        throw std::runtime_error("Too few converged eigenmodes at taper slice " + std::to_string(iteration));

    Eigen::MatrixXd eigen_vectors = eigs.eigenvectors().real();
    Eigen::VectorXd eigen_values = eigs.eigenvalues().real();

    return std::make_tuple(eigen_vectors, eigen_values);
}

void EigenSolver::sort_eigen_decomposition(Eigen::MatrixXd& eigen_vectors, Eigen::VectorXd& eigen_values)
{
    if (this->iteration != 0)
        this->sort_eigen_with_fields(eigen_vectors, eigen_values);

    this->previous_eigen_values = eigen_values.block(0, 0, n_sorted_mode, 1);
    this->previous_eigen_vectors = eigen_vectors.block(0, 0, this->model_parameters.nx * this->model_parameters.ny, n_sorted_mode);
}

void EigenSolver::sort_eigen_with_fields(Eigen::MatrixXd& eigen_vectors, Eigen::VectorXd& eigen_values)
{
    const Eigen::MatrixXd overlaps = previous_eigen_vectors.transpose() * eigen_vectors;
    const auto selected = match_modes(overlaps);
    const Eigen::MatrixXd candidates = eigen_vectors;
    const Eigen::VectorXd values = eigen_values;
    for (size_t mode = 0; mode < n_sorted_mode; ++mode) {
        const auto candidate = selected[mode];
        const double overlap = overlaps(mode, candidate);
        if (std::abs(overlap) < 0.5) {
            weak_mode_matches.emplace_back(iteration, mode, std::abs(overlap));
            printf("Warning: weak mode match at slice %zu, mode %zu, overlap %.3f\n",
                   iteration, mode, std::abs(overlap));
        }
        eigen_vectors.col(mode) = (overlap < 0 ? -1.0 : 1.0) * candidates.col(candidate);
        eigen_values[mode] = values[candidate];
    }
}

void EigenSolver::populate_sorted_supermodes(size_t slice, Eigen::MatrixXd &eigen_vectors, Eigen::VectorXd &eigen_values)
{
    for (SuperMode& mode : sorted_supermodes)
    {
        mode.eigen_value[slice] = eigen_values[mode.mode_number];

        mode.fields.col(slice) << eigen_vectors.col(mode.mode_number);
    }
}

void EigenSolver::loop_over_itr(const double guess_index, bool auto_label)
{
    double alpha = this->index_to_eigenvalue(guess_index);

    if (this->model_parameters.debug_mode > 0)
        std::cout << "Starting iterative eigenvalue computation with extrapolation order: " << this->extrapolation_order << ", alpha: " << alpha << std::endl;

    this->reset_solver();
    this->generate_mode_set();

    Eigen::MatrixXd eigen_vectors;
    Eigen::VectorXd eigen_values;

    const auto& ratios = model_parameters.itr_list;
    const bool uniform = ratios.isApprox(
        Eigen::VectorXd::LinSpaced(ratios.size(), ratios[0], ratios[ratios.size() - 1]), 1e-12
    );
    Extrapolator extrapolator = Extrapolator(
        this->model_parameters.ditr,
        this->extrapolation_order
    );

    ProgressBar progress_bar = ProgressBar(this->model_parameters.n_slice, 70, true, true);

    alpha_vector.reserve(this->model_parameters.n_slice);

    if (alpha == 0)
        alpha = -pow(this->model_parameters.wavenumber * this->compute_max_index(), 2);

    for (size_t slice=0; slice<this->model_parameters.n_slice; ++slice)
    {
        if (this->model_parameters.debug_mode > 0)
            progress_bar.show_next(this->model_parameters.itr_list[slice]);

        k_taper = this->model_parameters.wavenumber * this->model_parameters.itr_list[slice];

        std::tie(eigen_vectors, eigen_values) = this->compute_eigen_solution(alpha);
        this->sort_eigen_decomposition(eigen_vectors, eigen_values);

        if (this->model_parameters.debug_mode > 0)
        {
            std::cout.precision(16);
            std::cout<<" alpha guess: "<<alpha<<"\t"
            <<eigen_values.transpose()
            <<std::endl;
        }

        this->populate_sorted_supermodes(slice, eigen_vectors, eigen_values);

        alpha_vector.insert(alpha_vector.begin(), eigen_values[0]);

        if (uniform) {
            alpha = extrapolator.extrapolate_next(alpha_vector);
        } else {
            alpha = eigen_values[0];
            if (slice > 0 && slice + 1 < model_parameters.n_slice) {
                const double step_ratio = (ratios[slice + 1] - ratios[slice]) / (ratios[slice] - ratios[slice - 1]);
                alpha += step_ratio * (alpha_vector[0] - alpha_vector[1]);
            }
        }

        this->iteration++;
    }

    finalize_modes(auto_label);
}

std::tuple<Eigen::MatrixXd, Eigen::VectorXd> EigenSolver::probe_slice(double itr, double guess_index)
{
    k_taper = model_parameters.wavenumber * itr;
    const double index = guess_index > 0.0 ? guess_index : compute_max_index();
    return compute_eigen_solution(-std::pow(k_taper * index, 2));
}

void EigenSolver::finish_adaptive(const ModelParameters& parameters, std::vector<Eigen::MatrixXd> fields,
                                 const Eigen::MatrixXd& eigenvalues, const Eigen::MatrixXd& overlaps,
                                 bool auto_label)
{
    const auto count = static_cast<Eigen::Index>(n_sorted_mode);
    const auto slices = static_cast<Eigen::Index>(parameters.n_slice);
    const auto points = static_cast<Eigen::Index>(parameters.nx * parameters.ny);
    if (fields.size() != n_sorted_mode || eigenvalues.rows() != count ||
        eigenvalues.cols() != slices || overlaps.rows() != count || overlaps.cols() != slices)
        throw pybind11::value_error("Adaptive solutions must match the solved basis and slice grid.");

    model_parameters = parameters;
    sorted_supermodes.clear();
    weak_mode_matches.clear();
    sorted_supermodes.reserve(n_sorted_mode);
    for (Eigen::Index mode = 0; mode < count; ++mode) {
        if (fields[mode].rows() != points || fields[mode].cols() != slices)
            throw pybind11::value_error("Adaptive field samples must match the model grid.");
        auto& result = sorted_supermodes.emplace_back();
        result.mode_number = mode;
        result.fields = std::move(fields[mode]);
        result.eigen_value = eigenvalues.row(mode).transpose();
        result.model_parameters = model_parameters;
        result.boundaries = boundaries;
        for (Eigen::Index slice = 1; slice < slices; ++slice)
            if (overlaps(mode, slice) < 0.5)
                weak_mode_matches.emplace_back(slice, mode, overlaps(mode, slice));
    }
    finalize_modes(auto_label);
}

void EigenSolver::finalize_modes(bool auto_label)
{
    for (auto& mode : sorted_supermodes) {
        mode.betas = mode.eigen_value.cwiseAbs().cwiseSqrt().cwiseQuotient(model_parameters.itr_list);
        mode.index = mode.betas / model_parameters.wavenumber;
    }
    this->sort_mode_per_last_propagation_constant();

    this->normalize_mode_field();

    this->arrange_mode_field();

    for (SuperMode& supermode: sorted_supermodes) {
        supermode.mode_number = this->mode_number++;
        supermode.solver_number = this->solver_number;
    }

    size_t index = 0;
    if (auto_label)
        for (SuperMode& supermode: sorted_supermodes) {
            supermode.label = mode_labeler.get(supermode.boundaries, index);
            ++index;
        }
    else
        for (SuperMode& supermode: sorted_supermodes) {
            supermode.label = "mode_" + std::to_string(supermode.mode_number);
        }

    this->solver_number++;
}

void EigenSolver::sort_mode_per_last_propagation_constant()
{
    if (this->model_parameters.debug_mode > 1)
        printf("Sorting supermode with propgation constant\n");

    std::vector<double> list_index;
    for (SuperMode &supermode: sorted_supermodes)
    {
        double value = supermode.index.tail<1>().value();
        list_index.push_back(value);
    }

    std::vector<size_t> sorted_index = sort_indexes(list_index);

    // Convert tracking indices to positions in the returned mode list.
    if (!weak_mode_matches.empty()) {
        std::vector<size_t> returned_indices(sorted_index.size());
        for (size_t index = 0; index < sorted_index.size(); ++index)
            returned_indices[sorted_index[index]] = index;

        for (auto& match : weak_mode_matches)
            std::get<1>(match) = returned_indices[std::get<1>(match)];
    }

    inplace_reorder_vector(sorted_supermodes, sorted_index);
}

void EigenSolver::arrange_mode_field()
{
    if (this->model_parameters.debug_mode > 1)
        printf("Arranging fields\n");

    for (SuperMode &supermode: sorted_supermodes)
        supermode.arrange_fields();
}

void EigenSolver::normalize_mode_field()
{
    if (this->model_parameters.debug_mode > 1)
        printf("Normalizing fields\n");

    for (SuperMode &supermode: sorted_supermodes)
        supermode.normalize_fields();
}


double EigenSolver::compute_max_index()
{
    double max_index = 0.0;
    for (long i=0; i<model_parameters.mesh.size(); ++i)
        if (model_parameters.mesh(i) > max_index)
            max_index = model_parameters.mesh(i);

    return max_index;
}


double EigenSolver::index_to_eigenvalue(const double index) const {
    return -std::pow(this->model_parameters.wavenumber * index, 2);
}

double EigenSolver::eigenvalue_to_index(const double eigenvalue) const {
    return std::sqrt(eigenvalue) / this->model_parameters.wavenumber;
}
