#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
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
          data_(values)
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
        assert(row < rows_ && column < columns_);
        return data_[row * columns_ + column];
    }

    const double& operator()(
        std::size_t row,
        std::size_t column) const noexcept
    {
        assert(row < rows_ && column < columns_);
        return data_[row * columns_ + column];
    }

    void swap_rows(std::size_t first, std::size_t second) noexcept
    {
        assert(first < rows_ && second < rows_);

        if (first == second)
        {
            return;
        }

        /*
         * Rows are contiguous in memory (row-major storage):
         * row r occupies [r * columns_, (r + 1) * columns_).
         */
        const auto row_begin = [this](std::size_t row)
        {
            return data_.begin()
                 + static_cast<std::ptrdiff_t>(row * columns_);
        };

        std::swap_ranges(
            row_begin(first),
            row_begin(first)
                + static_cast<std::ptrdiff_t>(columns_),
            row_begin(second));
    }

private:
    std::size_t rows_;
    std::size_t columns_;
    std::vector<double> data_;
};

class LUDecomposition
{
public:
    explicit LUDecomposition(
        const Matrix& matrix,
        double relative_tolerance =
            100.0 * std::numeric_limits<double>::epsilon())
        : lu_{validated_square(matrix)},
          permutation_(matrix.rows()),
          relative_tolerance_{relative_tolerance}
    {
        if (relative_tolerance < 0.0)
        {
            throw std::invalid_argument{
                "Tolerance cannot be negative."
            };
        }

        std::iota(
            permutation_.begin(),
            permutation_.end(),
            std::size_t{0});

        factorize();
    }

    [[nodiscard]]
    std::vector<double> solve(
        std::span<const double> right_hand_side) const
    {
        const std::size_t n = lu_.rows();

        if (right_hand_side.size() != n)
        {
            throw std::invalid_argument{
                "Right-hand side has an incorrect dimension."
            };
        }

        /*
         * Because PA = LU, the original system Ax = b becomes:
         *
         *     LUx = Pb.
         *
         * First solve Ly = Pb.
         */
        std::vector<double> y(n, 0.0);

        for (std::size_t i = 0; i < n; ++i)
        {
            double value = right_hand_side[permutation_[i]];

            for (std::size_t j = 0; j < i; ++j)
            {
                value -= lu_(i, j) * y[j];
            }

            // L has an implicit unit diagonal.
            y[i] = value;
        }

        // Then solve Ux = y by backward substitution.
        std::vector<double> x(n, 0.0);

        for (std::size_t i = n; i-- > 0;)
        {
            double value = y[i];

            for (std::size_t j = i + 1; j < n; ++j)
            {
                value -= lu_(i, j) * x[j];
            }

            x[i] = value / lu_(i, i);
        }

        return x;
    }

    [[nodiscard]]
    Matrix lower() const
    {
        const std::size_t n = lu_.rows();
        Matrix lower_matrix(n, n);

        for (std::size_t i = 0; i < n; ++i)
        {
            lower_matrix(i, i) = 1.0;

            for (std::size_t j = 0; j < i; ++j)
            {
                lower_matrix(i, j) = lu_(i, j);
            }
        }

        return lower_matrix;
    }

    [[nodiscard]]
    Matrix upper() const
    {
        const std::size_t n = lu_.rows();
        Matrix upper_matrix(n, n);

        for (std::size_t i = 0; i < n; ++i)
        {
            for (std::size_t j = i; j < n; ++j)
            {
                upper_matrix(i, j) = lu_(i, j);
            }
        }

        return upper_matrix;
    }

    [[nodiscard]]
    const std::vector<std::size_t>& permutation() const noexcept
    {
        return permutation_;
    }

    [[nodiscard]]
    double determinant() const noexcept
    {
        double result =
            permutation_sign_ > 0 ? 1.0 : -1.0;

        for (std::size_t i = 0; i < lu_.rows(); ++i)
        {
            result *= lu_(i, i);
        }

        return result;
    }

private:
    Matrix lu_;
    std::vector<std::size_t> permutation_;
    int permutation_sign_{1};
    double relative_tolerance_;

    /*
     * Validates during member initialization, i.e. before the
     * expensive copy into lu_ takes place.  The returned reference
     * refers to the constructor argument, which outlives the call.
     */
    static const Matrix& validated_square(const Matrix& matrix)
    {
        if (matrix.rows() != matrix.columns())
        {
            throw std::invalid_argument{
                "LU decomposition requires a square matrix."
            };
        }

        return matrix;
    }

    void factorize()
    {
        const std::size_t n = lu_.rows();

        if (n == 0)
        {
            return;
        }

        /*
         * One scale for the whole matrix, computed before the
         * elimination starts.  Comparing pivots against
         * relative_tolerance_ * matrix_scale makes the singularity
         * test invariant under A -> c * A.
         */
        double matrix_scale = 0.0;

        for (std::size_t i = 0; i < n; ++i)
        {
            for (std::size_t j = 0; j < n; ++j)
            {
                matrix_scale = std::max(
                    matrix_scale,
                    std::abs(lu_(i, j)));
            }
        }

        if (matrix_scale == 0.0)
        {
            throw std::runtime_error{
                "Matrix is singular (zero matrix)."
            };
        }

        const double threshold =
            relative_tolerance_ * matrix_scale;

        for (std::size_t column = 0;
             column < n;
             ++column)
        {
            /*
             * Select the row containing the largest absolute pivot
             * candidate in the current column.
             */
            std::size_t pivot_row = column;
            double pivot_magnitude = std::abs(lu_(column, column));

            for (std::size_t row = column + 1;
                 row < n;
                 ++row)
            {
                const double candidate =
                    std::abs(lu_(row, column));

                if (candidate > pivot_magnitude)
                {
                    pivot_magnitude = candidate;
                    pivot_row = row;
                }
            }

            if (pivot_magnitude <= threshold)
            {
                throw std::runtime_error{
                    "Matrix is singular or numerically singular."
                };
            }

            if (pivot_row != column)
            {
                lu_.swap_rows(pivot_row, column);

                std::swap(
                    permutation_[pivot_row],
                    permutation_[column]);

                permutation_sign_ *= -1;
            }

            const double pivot = lu_(column, column);

            /*
             * Gaussian elimination.
             *
             * The multiplier is stored below the diagonal, where the
             * corresponding element of L belongs.
             */
            for (std::size_t row = column + 1;
                 row < n;
                 ++row)
            {
                lu_(row, column) /= pivot;

                const double multiplier = lu_(row, column);

                for (std::size_t j = column + 1; j < n; ++j)
                {
                    lu_(row, j) -=
                        multiplier * lu_(column, j);
                }
            }
        }
    }
};

void print_vector(std::span<const double> vector)
{
    for (const double value : vector)
    {
        std::cout << std::setw(16) << value;
    }

    std::cout << '\n';
}

void print_matrix(const Matrix& matrix)
{
    for (std::size_t i = 0; i < matrix.rows(); ++i)
    {
        for (std::size_t j = 0; j < matrix.columns(); ++j)
        {
            std::cout
                << std::setw(16)
                << matrix(i, j);
        }

        std::cout << '\n';
    }
}

int main()
{
    const Matrix A{
        3,
        3,
        {
             0.0,  2.0,  1.0,
             1.0, -2.0, -3.0,
             2.0,  3.0,  1.0
        }
    };

    const std::vector<double> b{
        3.0,
        0.0,
        7.0
    };

    const LUDecomposition decomposition{A};
    const std::vector<double> x =
        decomposition.solve(b);

    std::cout << std::setprecision(10);

    std::cout << "L:\n";
    print_matrix(decomposition.lower());

    std::cout << "\nU:\n";
    print_matrix(decomposition.upper());

    std::cout << "\nSolution x:\n";
    print_vector(x);

    std::cout
        << "\ndet(A) = "
        << decomposition.determinant()
        << '\n';

    /*
     * Regression test for the tolerance fix: a perfectly
     * conditioned but tiny matrix must not be rejected.
     */
    const Matrix tiny{
        3,
        3,
        {
            1e-14, 0.0,   0.0,
            0.0,   1e-14, 0.0,
            0.0,   0.0,   1e-14
        }
    };

    const std::vector<double> b_tiny{1e-14, 2e-14, 3e-14};
    const LUDecomposition tiny_decomposition{tiny};

    std::cout << "\nSolution of the scaled system:\n";
    print_vector(tiny_decomposition.solve(b_tiny));
}