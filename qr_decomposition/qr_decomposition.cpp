#include <algorithm>
#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

class Matrix
{
public:
    Matrix(std::size_t rows, std::size_t columns)
        : rows_{rows},
          columns_{columns},
          data_(rows * columns, 0.0)
    {
    }

    Matrix(
        std::size_t rows,
        std::size_t columns,
        std::initializer_list<double> values)
        : rows_{rows},
          columns_{columns},
          data_{values}
    {
        if (data_.size() != rows_ * columns_)
        {
            throw std::invalid_argument{
                "Incorrect number of matrix elements."
            };
        }
    }

    [[nodiscard]]
    std::size_t rows() const noexcept
    {
        return rows_;
    }

    [[nodiscard]]
    std::size_t columns() const noexcept
    {
        return columns_;
    }

    double& operator()(
        std::size_t row,
        std::size_t column) noexcept
    {
        assert(row < rows_);
        assert(column < columns_);

        return data_[row * columns_ + column];
    }

    const double& operator()(
        std::size_t row,
        std::size_t column) const noexcept
    {
        assert(row < rows_);
        assert(column < columns_);

        return data_[row * columns_ + column];
    }

    [[nodiscard]]
    static Matrix identity(std::size_t size)
    {
        Matrix result(size, size);

        for (std::size_t i = 0; i < size; ++i)
        {
            result(i, i) = 1.0;
        }

        return result;
    }

private:
    std::size_t rows_;
    std::size_t columns_;
    std::vector<double> data_;
};

class QRDecomposition
{
public:
    explicit QRDecomposition(
        const Matrix& matrix,
        double relative_tolerance =
            100.0 * std::numeric_limits<double>::epsilon())
        : q_{Matrix::identity(matrix.rows())},
          r_{matrix},
          matrix_scale_{maximum_absolute_value(matrix)},
          relative_tolerance_{relative_tolerance}
    {
        if (!(relative_tolerance >= 0.0) ||
            !std::isfinite(relative_tolerance))
        {
            throw std::invalid_argument{
                "The relative tolerance must be finite and non-negative."
            };
        }

        validate_finite(matrix);
        factorize();
    }

    [[nodiscard]]
    const Matrix& Q() const noexcept
    {
        return q_;
    }

    [[nodiscard]]
    const Matrix& R() const noexcept
    {
        return r_;
    }

    [[nodiscard]]
    bool has_full_column_rank() const noexcept
    {
        if (r_.rows() < r_.columns())
        {
            return false;
        }

        const double threshold =
            relative_tolerance_ * matrix_scale_;

        for (std::size_t i = 0; i < r_.columns(); ++i)
        {
            if (std::abs(r_(i, i)) <= threshold)
            {
                return false;
            }
        }

        return true;
    }

    /*
     * Solves the least-squares problem
     *
     *     min_x ||Ax - b||_2
     *
     * for a matrix with m >= n and full column rank.
     */
    [[nodiscard]]
    std::vector<double> solve_least_squares(
        std::span<const double> right_hand_side) const
    {
        const std::size_t m = r_.rows();
        const std::size_t n = r_.columns();

        if (right_hand_side.size() != m)
        {
            throw std::invalid_argument{
                "The right-hand side has an incorrect dimension."
            };
        }

        if (m < n)
        {
            throw std::invalid_argument{
                "The system is underdetermined."
            };
        }

        if (!has_full_column_rank())
        {
            throw std::runtime_error{
                "The matrix does not have full column rank."
            };
        }

        /*
         * Since A = QR,
         *
         *     ||Ax - b||_2
         *       = ||QRx - b||_2
         *       = ||Rx - Q^T b||_2.
         *
         * First compute y = Q^T b.
         */
        std::vector<double> y(m, 0.0);

        for (std::size_t i = 0; i < m; ++i)
        {
            double sum = 0.0;

            for (std::size_t j = 0; j < m; ++j)
            {
                sum += q_(j, i) * right_hand_side[j];
            }

            y[i] = sum;
        }

        /*
         * Solve the leading n-by-n upper-triangular system
         *
         *     R_1 x = y_1.
         */
        std::vector<double> solution(n, 0.0);

        for (std::size_t i = n; i-- > 0;)
        {
            double value = y[i];

            for (std::size_t j = i + 1; j < n; ++j)
            {
                value -= r_(i, j) * solution[j];
            }

            solution[i] = value / r_(i, i);
        }

        return solution;
    }

private:
    Matrix q_;
    Matrix r_;
    double matrix_scale_;
    double relative_tolerance_;

    static void validate_finite(const Matrix& matrix)
    {
        for (std::size_t i = 0; i < matrix.rows(); ++i)
        {
            for (std::size_t j = 0; j < matrix.columns(); ++j)
            {
                if (!std::isfinite(matrix(i, j)))
                {
                    throw std::invalid_argument{
                        "Matrix elements must be finite."
                    };
                }
            }
        }
    }

    [[nodiscard]]
    static double maximum_absolute_value(
        const Matrix& matrix)
    {
        double maximum = 0.0;

        for (std::size_t i = 0; i < matrix.rows(); ++i)
        {
            for (std::size_t j = 0; j < matrix.columns(); ++j)
            {
                maximum = std::max(
                    maximum,
                    std::abs(matrix(i, j)));
            }
        }

        return maximum;
    }

    void factorize()
    {
        const std::size_t m = r_.rows();
        const std::size_t n = r_.columns();
        const std::size_t number_of_reflections =
            std::min(m, n);

        for (std::size_t column = 0;
             column < number_of_reflections;
             ++column)
        {
            /*
             * Consider the subvector
             *
             *     x = R[column:m, column].
             *
             * Scaling prevents unnecessary overflow or underflow
             * during the construction of the Householder vector.
             */
            double scale = 0.0;

            for (std::size_t row = column; row < m; ++row)
            {
                scale = std::max(
                    scale,
                    std::abs(r_(row, column)));
            }

            if (scale == 0.0)
            {
                // This part of the column is already zero.
                continue;
            }

            const std::size_t vector_size = m - column;
            std::vector<double> householder(vector_size);

            for (std::size_t i = 0; i < vector_size; ++i)
            {
                householder[i] =
                    r_(column + i, column) / scale;
            }

            double norm = 0.0;

            for (const double value : householder)
            {
                norm = std::hypot(norm, value);
            }

            /*
             * Choosing alpha with the opposite sign of x_0 avoids
             * subtractive cancellation in x_0 - alpha.
             */
            const double alpha =
                -std::copysign(norm, householder[0]);

            householder[0] -= alpha;

            double householder_norm = 0.0;

            for (const double value : householder)
            {
                householder_norm =
                    std::hypot(householder_norm, value);
            }

            if (householder_norm == 0.0)
            {
                continue;
            }

            for (double& value : householder)
            {
                value /= householder_norm;
            }

            /*
             * The normalized Householder reflector is
             *
             *     H = I - 2vv^T.
             *
             * Apply R <- HR.
             */
            for (std::size_t j = column; j < n; ++j)
            {
                double projection = 0.0;

                for (std::size_t i = 0;
                     i < vector_size;
                     ++i)
                {
                    projection +=
                        householder[i]
                        * r_(column + i, j);
                }

                for (std::size_t i = 0;
                     i < vector_size;
                     ++i)
                {
                    r_(column + i, j) -=
                        2.0
                        * householder[i]
                        * projection;
                }
            }

            /*
             * Remove residual floating-point values below the
             * diagonal and set the diagonal to its theoretical value.
             */
            r_(column, column) = alpha * scale;

            for (std::size_t row = column + 1;
                 row < m;
                 ++row)
            {
                r_(row, column) = 0.0;
            }

            /*
             * Accumulate Q by right multiplication:
             *
             *     Q <- QH.
             *
             * After all reflections,
             *
             *     Q = H_0 H_1 ... H_(p-1).
             */
            for (std::size_t row = 0; row < m; ++row)
            {
                double projection = 0.0;

                for (std::size_t i = 0;
                     i < vector_size;
                     ++i)
                {
                    projection +=
                        q_(row, column + i)
                        * householder[i];
                }

                for (std::size_t i = 0;
                     i < vector_size;
                     ++i)
                {
                    q_(row, column + i) -=
                        2.0
                        * projection
                        * householder[i];
                }
            }
        }
    }
};

void print_matrix(const Matrix& matrix)
{
    for (std::size_t i = 0; i < matrix.rows(); ++i)
    {
        for (std::size_t j = 0; j < matrix.columns(); ++j)
        {
            std::cout
                << std::setw(14)
                << matrix(i, j);
        }

        std::cout << '\n';
    }
}

void print_vector(std::span<const double> vector)
{
    for (const double value : vector)
    {
        std::cout << std::setw(14) << value;
    }

    std::cout << '\n';
}
int main()
{
    /*
     * Least-squares line through (0, 1), (1, 2), (2, 2), (3, 4):
     * each row of A is [1, x], b holds the y values, and the solution
     * is [intercept, slope].  The exact answer is 0.9 + 0.9 x.
     */
    const Matrix A{
        4,
        2,
        {
            1.0, 0.0,
            1.0, 1.0,
            1.0, 2.0,
            1.0, 3.0
        }
    };

    const std::vector<double> b{1.0, 2.0, 2.0, 4.0};

    const QRDecomposition decomposition{A};

    std::cout << std::setprecision(10);

    std::cout << "Q:\n";
    print_matrix(decomposition.Q());

    std::cout << "\nR:\n";
    print_matrix(decomposition.R());

    // Q should be orthogonal: Q^T Q = I.
    const Matrix& Q = decomposition.Q();
    double max_deviation = 0.0;

    for (std::size_t i = 0; i < Q.columns(); ++i)
    {
        for (std::size_t j = 0; j < Q.columns(); ++j)
        {
            double dot = 0.0;

            for (std::size_t k = 0; k < Q.rows(); ++k)
            {
                dot += Q(k, i) * Q(k, j);
            }

            max_deviation = std::max(
                max_deviation,
                std::abs(dot - (i == j ? 1.0 : 0.0)));
        }
    }

    std::cout
        << "\nmax |Q^T Q - I| = "
        << max_deviation
        << '\n';

    const std::vector<double> x =
        decomposition.solve_least_squares(b);

    std::cout << "\nLeast-squares solution [intercept, slope]:\n";
    print_vector(x);

    // The residual r = Ax - b is what least squares minimises.
    double residual_norm = 0.0;

    for (std::size_t i = 0; i < A.rows(); ++i)
    {
        double value = -b[i];

        for (std::size_t j = 0; j < A.columns(); ++j)
        {
            value += A(i, j) * x[j];
        }

        residual_norm = std::hypot(residual_norm, value);
    }

    std::cout
        << "\n||Ax - b|| = "
        << residual_norm
        << '\n';
}
