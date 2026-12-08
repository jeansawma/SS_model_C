#include "matrix_spectral_detail.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <utility>
#include <vector>

extern "C" void zgesvd_(const char *jobu, const char *jobvt, const int *m, const int *n,
                       std::complex<double> *a, const int *lda, double *s,
                       std::complex<double> *u, const int *ldu, std::complex<double> *vt,
                       const int *ldvt, std::complex<double> *work, const int *lwork,
                       double *rwork, int *info, size_t jobu_len, size_t jobvt_len);

namespace {
using Scalar = std::complex<double>;
using Vector = std::vector<Scalar>;
using Basis = std::vector<Vector>;

constexpr double roundoff = std::numeric_limits<double>::epsilon();

struct Chain {
    Scalar eigenvalue;
    Basis vectors;
};

struct Cluster {
    Scalar center;
    size_t multiplicity;
    size_t left;
    size_t right;
    double radius;
};

bool singular_values(const Vector &a, int n, std::vector<double> &values, Vector *right)
{
    const int one = 1;
    const char no_left = 'N';
    const char right_job = right ? 'A' : 'N';
    const int ldvt = right ? n : one;
    Scalar unused{}, query{};
    Vector column_major(a.size());
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            column_major[size_t(j) * n + i] = a[size_t(i) * n + j];

    values.resize(n);
    std::vector<double> real_work(size_t(5) * n);
    if (right)
        right->resize(a.size());
    Scalar *vt = right ? right->data() : &unused;
    int lwork = -1, info = 0;
    zgesvd_(&no_left, &right_job, &n, &n, column_major.data(), &n, values.data(),
            &unused, &one, vt, &ldvt, &query, &lwork, real_work.data(), &info, 1, 1);
    if (info != 0 || !std::isfinite(query.real()) || query.real() < 1 ||
        query.real() > std::numeric_limits<int>::max())
        return false;
    lwork = static_cast<int>(query.real());
    Vector work(lwork);
    zgesvd_(&no_left, &right_job, &n, &n, column_major.data(), &n, values.data(),
            &unused, &one, vt, &ldvt, work.data(), &lwork, real_work.data(), &info, 1, 1);
    return info == 0;
}

double vector_norm(const Vector &vector)
{
    double norm = 0;
    for (Scalar entry : vector)
        norm = std::hypot(norm, std::abs(entry));
    return norm;
}

bool independent(Vector columns, int n, double tolerance)
{
    for (int j = 0; j < n; ++j) {
        double scale = 0;
        for (int i = 0; i < n; ++i)
            scale = std::max(scale, std::abs(columns[size_t(i) * n + j]));
        if (scale == 0 || !std::isfinite(scale))
            return false;
        for (int i = 0; i < n; ++i)
            columns[size_t(i) * n + j] /= scale;
    }

    std::vector<double> values;
    return singular_values(columns, n, values, nullptr) &&
           values.back() > tolerance * values.front();
}

Vector apply(const Vector &a, const Vector &x, size_t n)
{
    Vector y(n);
    for (size_t i = 0; i < n; ++i)
        for (size_t k = 0; k < n; ++k)
            y[i] += a[i * n + k] * x[k];
    return y;
}

Vector multiply(const Vector &a, const Vector &b, size_t n)
{
    Vector result(n * n);
    for (size_t i = 0; i < n; ++i)
        for (size_t k = 0; k < n; ++k)
            for (size_t j = 0; j < n; ++j)
                result[i * n + j] += a[i * n + k] * b[k * n + j];
    return result;
}

bool null_space(Vector power, const Vector *bounds, int n, double tolerance,
                double noise_floor, Basis &kernel)
{
    // Equilibrating rows preserves the nullspace. Scale by a bound on
    // the row before cancellation so a tiny residual in a zero row of
    // a matrix power does not become an apparent pivot.
    if (bounds) {
        for (int i = 0; i < n; ++i) {
            double scale = 0;
            for (int j = 0; j < n; ++j)
                scale += (*bounds)[size_t(i) * n + j].real();
            if (scale > 0)
                for (int j = 0; j < n; ++j)
                    power[size_t(i) * n + j] /= scale;
        }
    }

    std::vector<double> values;
    Vector vt;
    if (!singular_values(power, n, values, &vt))
        return false;
    const double cutoff = std::max(tolerance * (bounds ? 1 : values.front()), noise_floor);
    for (int k = 0; k < n; ++k) {
        if (values[k] <= cutoff) {
            Vector vector(n);
            for (int j = 0; j < n; ++j)
                vector[j] = std::conj(vt[size_t(j) * n + k]);
            kernel.push_back(std::move(vector));
        }
    }
    return true;
}

void remove_projections(Vector &vector, const Basis &orthonormal)
{
    for (const Vector &head : orthonormal) {
        Scalar projection{};
        for (size_t i = 0; i < vector.size(); ++i)
            projection += std::conj(head[i]) * vector[i];
        for (size_t i = 0; i < vector.size(); ++i)
            vector[i] -= projection * head[i];
    }
}

bool chain_residual(const matrix &a, const Chain &chain, double tolerance, double rounding)
{
    const size_t n = a.rows;
    for (size_t k = 0; k < chain.vectors.size(); ++k) {
        const Vector &column = chain.vectors[k];
        Vector residual(n);
        std::vector<double> scale(n), arithmetic(n);
        double max_scale = 0;
        double max_component = 0;
        for (Scalar entry : column)
            max_component = std::max(max_component, std::abs(entry));
        for (size_t i = 0; i < n; ++i) {
            const Scalar eigen_term = chain.eigenvalue * column[i];
            residual[i] = -eigen_term;
            scale[i] = std::abs(eigen_term);
            if (k > 0) {
                residual[i] -= chain.vectors[k - 1][i];
                scale[i] += std::abs(chain.vectors[k - 1][i]);
            }
            double row_sum = std::abs(chain.eigenvalue);
            for (size_t j = 0; j < n; ++j) {
                const Scalar term = double(a.data[i * n + j]) * column[j];
                row_sum += std::abs(double(a.data[i * n + j]));
                residual[i] += term;
                scale[i] += std::abs(term);
            }
            arithmetic[i] = 16 * n * roundoff * row_sum * max_component;
            max_scale = std::max(max_scale, scale[i]);
        }
        for (size_t i = 0; i < n; ++i)
            if (!std::isfinite(std::abs(residual[i])) ||
                std::abs(residual[i]) > tolerance * scale[i] + rounding * max_scale + arithmetic[i])
                return false;
    }
    return true;
}

bool append_chains(const matrix &a, const Cluster &cluster, double tolerance,
                   bool equilibrate, std::vector<Chain> &chains)
{
    const size_t n = a.rows;
    Vector shifted(n * n);
    double scale = 0;
    for (size_t i = 0; i < n; ++i) {
        double row_sum = 0;
        for (size_t j = 0; j < n; ++j) {
            Scalar &entry = shifted[i * n + j];
            entry = double(a.data[i * n + j]);
            if (i == j)
                entry -= cluster.center;
            row_sum += std::abs(entry);
        }
        scale = std::max(scale, row_sum);
    }
    if (scale == 0)
        scale = 1;
    Vector normalized = shifted;
    for (Scalar &entry : normalized)
        entry /= scale;

    // For N = A - lambda*I, dim ker(N^k) - dim ker(N^(k-1))
    // equals the number of blocks of size at least k.
    std::vector<Basis> kernels;
    std::vector<size_t> increments;
    Vector power = normalized;
    Vector absolute, bounds;
    if (equilibrate) {
        absolute = normalized;
        for (Scalar &entry : absolute)
            entry = std::abs(entry);
        bounds = absolute;
    }
    size_t nullity = 0;
    for (size_t k = 1; k <= cluster.multiplicity; ++k) {
        Basis kernel;
        if (!null_space(power, equilibrate ? &bounds : nullptr, a.rows, tolerance,
                        16 * k * n * roundoff, kernel) ||
            kernel.size() <= nullity || kernel.size() > cluster.multiplicity)
            return false;
        const size_t increment = kernel.size() - nullity;
        if (!increments.empty() && increment > increments.back())
            return false;
        nullity = kernel.size();
        kernels.push_back(std::move(kernel));
        increments.push_back(increment);
        if (nullity == cluster.multiplicity)
            break;
        power = multiply(power, normalized, n);
        if (equilibrate)
            bounds = multiply(bounds, absolute, n);
    }
    if (nullity != cluster.multiplicity)
        return false;

    Basis heads;
    std::vector<Chain> group;
    increments.push_back(0);
    for (size_t length = kernels.size(); length > 0; --length) {
        const Basis &kernel = kernels[length - 1];
        Basis candidates;
        double max_norm = 0;
        for (const Vector &top : kernel) {
            Vector head = top;
            for (size_t k = 1; k < length; ++k)
                head = apply(normalized, head, n);
            max_norm = std::max(max_norm, vector_norm(head));
            candidates.push_back(std::move(head));
        }

        const size_t count = increments[length - 1] - increments[length];
        for (size_t taken = 0; taken < count; ++taken) {
            size_t best = 0;
            double best_norm = 0;
            Vector best_head;
            for (size_t i = 0; i < candidates.size(); ++i) {
                Vector head = candidates[i];
                remove_projections(head, heads);
                remove_projections(head, heads);
                const double norm = vector_norm(head);
                if (norm > best_norm) {
                    best = i;
                    best_norm = norm;
                    best_head = std::move(head);
                }
            }
            if (best_norm <= tolerance * max_norm)
                return false;
            for (Scalar &entry : best_head)
                entry /= best_norm;
            heads.push_back(std::move(best_head));

            Chain chain{cluster.center, Basis(length)};
            chain.vectors.back() = kernel[best];
            for (size_t k = length - 1; k > 0; --k) {
                chain.vectors[k - 1] = apply(shifted, chain.vectors[k], n);
                // Scale the entire chain together so N*p[k] = p[k-1] holds.
                const double norm = vector_norm(chain.vectors[k - 1]);
                if (norm > 1)
                    for (size_t col = k - 1; col < length; ++col)
                        for (Scalar &entry : chain.vectors[col])
                            entry /= norm;
            }
            if (!chain_residual(a, chain, tolerance, 32 * n * roundoff))
                return false;
            group.push_back(std::move(chain));
        }
    }
    for (Chain &chain : group)
        chains.push_back(std::move(chain));
    return true;
}

std::vector<Cluster> cluster_tree(const Vector &eigenvalues)
{
    std::vector<Cluster> tree;
    std::vector<size_t> active;
    for (Scalar value : eigenvalues) {
        active.push_back(tree.size());
        tree.push_back({value, 1, 0, 0, 0});
    }
    while (active.size() > 1) {
        size_t first = 0, second = 1;
        double nearest = std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < active.size(); ++i) {
            for (size_t j = i + 1; j < active.size(); ++j) {
                const double distance = std::abs(tree[active[i]].center - tree[active[j]].center);
                if (distance < nearest) {
                    first = i;
                    second = j;
                    nearest = distance;
                }
            }
        }
        const Cluster &left = tree[active[first]], &right = tree[active[second]];
        const size_t multiplicity = left.multiplicity + right.multiplicity;
        const Scalar center = left.center == right.center ? left.center :
            (double(left.multiplicity) * left.center +
             double(right.multiplicity) * right.center) / double(multiplicity);
        const double radius = std::max(left.radius + std::abs(left.center - center),
                                       right.radius + std::abs(right.center - center));
        tree.push_back({center, multiplicity, active[first], active[second], radius});
        active[first] = tree.size() - 1;
        active.erase(active.begin() + second);
    }
    return tree;
}

Chain eigenvector(const Vector &vectors, Scalar value, size_t j, size_t n)
{
    Vector column(n);
    for (size_t i = 0; i < n; ++i)
        column[i] = vectors[i * n + j];
    return {value, {std::move(column)}};
}

void build_chains(const matrix &a, const std::vector<Cluster> &tree, size_t index,
                  const Vector &vectors, double scale, double tolerance, bool triangular,
                  std::vector<Chain> &chains)
{
    const Cluster &cluster = tree[index];
    if (cluster.multiplicity == 1) {
        chains.push_back(eigenvector(vectors, cluster.center, index, a.rows));
        return;
    }
    // A length-k Jordan block can split by O(epsilon^(1/k)) in the
    // eigensolver. Only accept a cluster if its chains pass the rank and
    // residual checks at the requested tolerance.
    const double split = 8 * std::pow(roundoff, 1.0 / cluster.multiplicity);
    const double radius_limit = triangular ? 0 : scale * (tolerance + split);
    if (cluster.radius <= radius_limit &&
        (append_chains(a, cluster, tolerance, false, chains) ||
         append_chains(a, cluster, tolerance, true, chains)))
        return;
    build_chains(a, tree, cluster.left, vectors, scale, tolerance, triangular, chains);
    build_chains(a, tree, cluster.right, vectors, scale, tolerance, triangular, chains);
}

bool is_exported_form_valid(const matrix &a, const complex_matrix &jordan,
                            const complex_matrix &basis, const std::vector<Chain> &chains,
                            double tolerance)
{
    const size_t n = a.rows;
    const double float_roundoff = std::numeric_limits<float>::epsilon();
    Vector columns(n * n);
    for (size_t i = 0; i < columns.size(); ++i)
        columns[i] = Scalar(basis.data[i].real, basis.data[i].imag);
    if (!independent(columns, a.rows, tolerance))
        return false;

    size_t first = 0;
    for (const Chain &chain : chains) {
        const Complex diagonal = jordan.data[first * n + first];
        Chain rounded{Scalar(diagonal.real, diagonal.imag), Basis(chain.vectors.size(), Vector(n))};
        for (size_t j = 0; j < rounded.vectors.size(); ++j)
            for (size_t i = 0; i < n; ++i)
                rounded.vectors[j][i] = columns[i * n + first + j];
        if (!chain_residual(a, rounded, tolerance, 4 * n * float_roundoff))
            return false;
        first += chain.vectors.size();
    }
    return true;
}
} // namespace

bool Jordan_Form(const matrix *input, complex_matrix *jordan, complex_matrix *basis,
                 double tolerance)
{
    if (!jordan || !basis || jordan == basis ||
        !std::isfinite(tolerance) || tolerance <= 0 || tolerance >= 1)
        return false;

    Vector values, vectors;
    if (!spectral_detail::compute_eigenpairs(input, values, &vectors))
        return false;
    const size_t n = values.size();

    std::vector<Chain> chains;
    // A well-conditioned eigenbasis already gives a diagonal Jordan form.
    // Try resolving chains when the eigenvectors are numerically dependent.
    if (independent(vectors, input->rows, std::sqrt(tolerance))) {
        for (size_t j = 0; j < n; ++j)
            chains.push_back(eigenvector(vectors, values[j], j, n));
    } else {
        double scale = 0;
        bool upper = true, lower = true;
        for (size_t i = 0; i < n; ++i) {
            for (size_t j = 0; j < n; ++j) {
                const double entry = input->data[i * n + j];
                scale = std::max(scale, std::abs(entry));
                if (entry != 0 && i > j)
                    upper = false;
                if (entry != 0 && j > i)
                    lower = false;
            }
        }
        // A triangular matrix already has exact eigenvalues on its diagonal.
        const bool triangular = upper || lower;
        auto tree = cluster_tree(values);
        if (n > 1 && !triangular) {
            // The trace gives a more accurate center for a candidate
            // cluster containing the entire spectrum.
            long double trace = 0;
            for (size_t i = 0; i < n; ++i)
                trace += input->data[i * n + i];
            Cluster &root = tree.back();
            const double center = static_cast<double>(trace / n);
            root.radius += std::abs(root.center - center);
            root.center = center;
        }
        build_chains(*input, tree, tree.size() - 1, vectors, scale, tolerance, triangular, chains);
    }

    Vector j(n * n), p(n * n);
    size_t column = 0;
    for (const Chain &chain : chains) {
        if (chain.vectors.size() > n - column)
            return false;
        for (size_t k = 0; k < chain.vectors.size(); ++k, ++column) {
            j[column * n + column] = chain.eigenvalue;
            if (k > 0)
                j[(column - 1) * n + column] = 1;
            for (size_t i = 0; i < n; ++i)
                p[i * n + column] = chain.vectors[k][i];
        }
    }

    if (column != n)
        return false;

    complex_matrix new_j, new_p;
    if (!spectral_detail::export_complex_matrix(input->rows, input->cols, j, &new_j) ||
        !spectral_detail::export_complex_matrix(input->rows, input->cols, p, &new_p) ||
        !is_exported_form_valid(*input, new_j, new_p, chains, tolerance))
        return false;
    *jordan = std::move(new_j);
    *basis = std::move(new_p);
    return true;
}
