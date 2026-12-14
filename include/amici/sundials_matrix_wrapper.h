#ifndef AMICI_SUNDIALS_MATRIX_WRAPPER_H
#define AMICI_SUNDIALS_MATRIX_WRAPPER_H

#include <sunmatrix/sunmatrix_band.h>   // SUNMatrix_Band
#include <sunmatrix/sunmatrix_dense.h>  // SUNMatrix_Dense
#include <sunmatrix/sunmatrix_sparse.h> // SUNMatrix_Sparse

#include <gsl/gsl-lite.hpp>

#include <algorithm>
#include <ostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <cassert>

#include "amici/vector.h"

namespace amici {

/**
 * @brief A RAII wrapper for SUNMatrix structs.
 *
 * This can create dense, sparse, or banded matrices using the respective
 * constructor.
 */
class SUNMatrixWrapper {
  public:
    SUNMatrixWrapper() = default;

    /**
     * @brief Create sparse matrix. See SUNSparseMatrix in sunmatrix_sparse.h
     *
     * @param M Number of rows
     * @param N Number of columns
     * @param NNZ Number of nonzeros
     * @param sparsetype Sparse type
     * @param sunctx SUNDIALS context
     */
    explicit SUNMatrixWrapper(
        sunindextype M, sunindextype N, sunindextype NNZ, int sparsetype,
        SUNContext sunctx
    );

    /**
     * @brief Create dense matrix. See SUNDenseMatrix in sunmatrix_dense.h
     *
     * @param M Number of rows
     * @param N Number of columns
     * @param sunctx SUNDIALS context
     */
    SUNMatrixWrapper(sunindextype M, sunindextype N, SUNContext sunctx);

    /**
     * @brief Create banded matrix. See SUNBandMatrix in sunmatrix_band.h
     *
     * @param M Number of rows and columns
     * @param ubw Upper bandwidth
     * @param lbw Lower bandwidth
     * @param sunctx SUNDIALS context
     */
    SUNMatrixWrapper(
        sunindextype M, sunindextype ubw, sunindextype lbw, SUNContext sunctx
    );

    /**
     * @brief Create sparse matrix from dense or banded matrix.
     *
     * See SUNSparseFromDenseMatrix and SUNSparseFromBandMatrix in
     * sunmatrix_sparse.h
     *
     * @param A Wrapper for dense matrix
     * @param droptol tolerance for dropping entries
     * @param sparsetype Sparse type
     */
    SUNMatrixWrapper(
        SUNMatrixWrapper const& A, realtype droptol, int sparsetype
    );

    /**
     * @brief Wrap existing SUNMatrix
     *
     * @param mat
     */
    explicit SUNMatrixWrapper(SUNMatrix mat);

    ~SUNMatrixWrapper();

    /**
     * @brief Conversion function.
     */
    operator SUNMatrix() { return get(); }

    /**
     * @brief Copy constructor
     *
     * @param other
     */
    SUNMatrixWrapper(SUNMatrixWrapper const& other);

    /**
     * @brief Move constructor
     *
     * @param other
     */
    SUNMatrixWrapper(SUNMatrixWrapper&& other);

    /**
     * @brief Copy assignment
     *
     * @param other
     * @return
     */
    SUNMatrixWrapper& operator=(SUNMatrixWrapper const& other);

    /**
     * @brief Move assignment
     *
     * @param other
     * @return
     */
    SUNMatrixWrapper& operator=(SUNMatrixWrapper&& other);

    /**
     * @brief Reallocate space for sparse matrix according to specified nnz
     *
     * @param nnz new number of nonzero entries
     */
    void reallocate(sunindextype nnz);

    /**
     * @brief Reallocate space for sparse matrix to used space according to last
     * entry in indexptrs
     */
    void realloc();

    /**
     * @brief Get the wrapped SUNMatrix
     *
     * @return raw SunMatrix object
     * @note Even though the returned matrix_ pointer is const qualified,
     * matrix_->content will not be const. This is a shortcoming in the
     * underlying C library, which we cannot address and it is not intended that
     * any of those values are modified externally. If matrix_->content is
     * manipulated, cpp:meth:SUNMatrixWrapper:`refresh` needs to be called.
     */
    SUNMatrix get() const;

    /**
     * @brief Get the number of rows
     *
     * @return number of rows
     */
    sunindextype rows() const {
        assert(
            !matrix_
            || (matrix_id() == SUNMATRIX_SPARSE
                    ? num_rows_ == SM_ROWS_S(matrix_)
                    : num_rows_ == SM_ROWS_D(matrix_))
        );
        return num_rows_;
    }

    /**
     * @brief Get the number of columns
     *
     * @return number of columns
     */
    sunindextype columns() const {
        assert(
            !matrix_
            || (matrix_id() == SUNMATRIX_SPARSE
                    ? num_columns_ == SM_COLUMNS_S(matrix_)
                    : num_columns_ == SM_COLUMNS_D(matrix_))
        );
        return num_columns_;
    }

    /**
     * @brief Get the number of specified non-zero elements (sparse matrices
     * only)
     *
     * @note value will be 0 before indexptrs are set.
     * @return number of nonzero entries
     */
    sunindextype num_nonzeros() const;

    /**
     * @brief Get the number of indexptrs that can be specified (sparse matrices
     * only)
     *
     * @return number of indexptrs
     */
    sunindextype num_indexptrs() const;

    /**
     * @brief Get the number of allocated data elements
     *
     * @return number of allocated entries
     */
    sunindextype capacity() const;

    /**
     * @brief Get  raw data of a sparse matrix
     *
     * @return pointer to first data entry
     */
    realtype* data();

    /**
     * @brief Get const raw data of a sparse matrix
     *
     * @return pointer to first data entry
     */
    realtype const* data() const;

    /**
     * @brief Get data of a sparse matrix
     *
     * @param idx data index
     * @return idx-th data entry
     */
    realtype get_data(sunindextype const idx) const {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(idx < capacity());
        assert(SM_DATA_S(matrix_) == data_);
        return data_[idx];
    }

    /**
     * @brief Get data entry for a dense matrix
     *
     * @param irow row
     * @param icol col
     * @return A(irow,icol)
     */
    realtype get_data(sunindextype const irow, sunindextype const icol) const {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_DENSE);
        assert(irow < rows());
        assert(icol < columns());
        return SM_ELEMENT_D(matrix_, irow, icol);
    }

    /**
     * @brief Set data entry for a sparse matrix
     *
     * @param idx data index
     * @param data data for idx-th entry
     */
    void set_data(sunindextype const idx, realtype const data) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(idx < capacity());
        assert(SM_DATA_S(matrix_) == data_);
        data_[idx] = data;
    }

    /**
     * @brief Set data entry for a dense matrix
     *
     * @param irow row
     * @param icol col
     * @param data data for idx-th entry
     */
    void set_data(
        sunindextype const irow, sunindextype const icol, realtype const data
    ) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_DENSE);
        assert(irow < rows());
        assert(icol < columns());
        SM_ELEMENT_D(matrix_, irow, icol) = data;
    }

    /**
     * @brief Get the index value of a sparse matrix
     *
     * @param idx data index
     * @return row (CSC) or column (CSR) for idx-th data entry
     */
    sunindextype get_indexval(sunindextype const idx) const {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(idx < capacity());
        assert(indexvals_ == SM_INDEXVALS_S(matrix_));
        return indexvals_[idx];
    }

    /**
     * @brief Set the index value of a sparse matrix
     *
     * @param idx data index
     * @param val row (CSC) or column (CSR) for idx-th data entry
     */
    void set_indexval(sunindextype const idx, sunindextype const val) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(idx < capacity());
        assert(indexvals_ == SM_INDEXVALS_S(matrix_));
        indexvals_[idx] = val;
    }

    /**
     * @brief Set the index values of a sparse matrix
     *
     * Sets the index values of the num_nonzeros() entries that the index
     * pointers account for, so set_indexptrs() must be called first. Any
     * further entries of `vals`, e.g., padding, are ignored.
     *
     * @param vals rows (CSC) or columns (CSR) for data entries
     */
    void set_indexvals(gsl::span<sunindextype const> const vals) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(indexvals_ == SM_INDEXVALS_S(matrix_));
        assert(num_nonzeros() <= capacity());
        if (gsl::narrow<sunindextype>(vals.size()) < num_nonzeros())
            throw std::invalid_argument(
                "Expected an index value for each of the "
                + std::to_string(num_nonzeros()) + " nonzero entries, got "
                + std::to_string(vals.size()) + "."
            );
        std::copy_n(vals.begin(), num_nonzeros(), indexvals_);
    }

    /**
     * @brief Get the index pointer of a sparse matrix
     *
     * @param ptr_idx pointer index
     * @return index where the ptr_idx-th column (CSC) or row (CSR) starts
     */
    sunindextype get_indexptr(sunindextype const ptr_idx) const {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(ptr_idx <= num_indexptrs());
        assert(indexptrs_ == SM_INDEXPTRS_S(matrix_));
        return indexptrs_[ptr_idx];
    }

    /**
     * @brief Set the index pointer of a sparse matrix
     *
     * @param ptr_idx pointer index
     * @param ptr data-index where the ptr_idx-th column (CSC) or row (CSR)
     * starts
     */
    void set_indexptr(sunindextype const ptr_idx, sunindextype const ptr) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(ptr_idx <= num_indexptrs());
        assert(ptr <= capacity());
        assert(indexptrs_ == SM_INDEXPTRS_S(matrix_));
        indexptrs_[ptr_idx] = ptr;
        if (ptr_idx == num_indexptrs())
            num_nonzeros_ = ptr;
    }

    /**
     * @brief Set the index pointers of a sparse matrix
     *
     * @param ptrs starting data-indices where the columns (CSC) or rows (CSR)
     * start
     */
    void set_indexptrs(gsl::span<sunindextype const> const ptrs) {
        assert(matrix_);
        assert(matrix_id() == SUNMATRIX_SPARSE);
        assert(gsl::narrow<sunindextype>(ptrs.size()) == num_indexptrs() + 1);
        assert(indexptrs_ == SM_INDEXPTRS_S(matrix_));
        std::copy_n(ptrs.begin(), num_indexptrs() + 1, indexptrs_);
        num_nonzeros_ = indexptrs_[num_indexptrs()];
    }

    /**
     * @brief Get the type of sparse matrix
     *
     * @return matrix type
     */
    int sparsetype() const;

    /**
     * @brief multiply with a scalar (in-place)
     *
     * @param a scalar value to multiply matrix
     */
    void scale(realtype a);

    /**
     * @brief N_Vector interface for multiply
     *
     * @param c output vector, may already contain values
     * @param b multiplication vector
     * @param alpha scalar coefficient for matrix
     */
    void multiply(N_Vector c, const_N_Vector b, realtype alpha = 1.0) const;

    /**
     * @brief AmiVector interface for multiply
     *
     * @param c output vector, may already contain values
     * @param b multiplication vector
     * @param alpha scalar coefficient for matrix
     */
    void multiply(
        AmiVector& c, AmiVector const& b, realtype const alpha = 1.0
    ) const {
        multiply(c.get_nvector(), b.get_nvector(), alpha);
    }

    /**
     * @brief Perform matrix vector multiplication c += alpha * A*b
     *
     * For dense matrices and sparse matrices in CSC or CSR format.
     *
     * @param c output vector, may already contain values
     * @param b multiplication vector
     * @param alpha scalar coefficient
     */
    void multiply(
        gsl::span<realtype> c, gsl::span<realtype const> b, realtype alpha = 1.0
    ) const;

    /**
     * @brief Perform transposed matrix vector multiplication c += A^T*b, or
     * c += A[:,cols]^T*b
     *
     * Only implemented for sparse matrices in CSC format. All entries of A
     * are used, also where `b` is zero: a non-finite entry of A always gives
     * a non-finite result. Rows of A can be left out with `use_rows`, as if
     * they were structurally zero. Non-finite values in these rows do not
     * propagate to `c`.
     *
     * @param c output vector (length: number of columns, or of `cols` if
     * given), may already contain values
     * @param b multiplication vector (length: number of rows)
     * @param cols columns of A to multiply with (all columns if empty)
     * @param use_rows for each row of A, whether its entries are used (length:
     * number of rows; all rows are used if empty)
     */
    void transpose_multiply(
        gsl::span<realtype> c, gsl::span<realtype const> b,
        gsl::span<int const> cols = {}, gsl::span<char const> use_rows = {}
    ) const;

    /**
     * @brief Perform reordered matrix vector multiplication c += A[:,cols]*b
     *
     * @param c output vector, may already contain values
     * @param b multiplication vector
     * @param cols int vector for column reordering
     * @param transpose bool transpose A before multiplication
     */
    void multiply(
        N_Vector c, const_N_Vector b, gsl::span<int const> cols, bool transpose
    ) const;

    /**
     * @brief Perform reordered matrix vector multiplication c += A[:,cols]*b
     *
     * @param c output vector, may already contain values
     * @param b multiplication vector
     * @param cols int vector for column reordering
     * @param transpose bool transpose A before multiplication
     */
    void multiply(
        gsl::span<realtype> c, gsl::span<realtype const> b,
        gsl::span<int const> cols, bool transpose
    ) const;

    /**
     * @brief Add this sparse matrix to a dense matrix:
     * dense[:, column_map[j]] += A[:, j]
     *
     * Takes time proportional to the number of index pointers and nonzero
     * entries.
     *
     * @param dense dense matrix with `rows()` rows as a column-major array,
     * e.g., of a `std::vector`; values are added
     * @param column_map column of `dense` for each column of this matrix, or
     * a negative value to skip that column; the identity if empty
     */
    void add_to_dense(
        gsl::span<realtype> dense, gsl::span<int const> column_map = {}
    ) const;

    /**
     * @brief Perform matrix matrix multiplication C = A * B for sparse A, B, C
     *
     * A, B and C must all be in CSC or all be in CSR format. The time is
     * proportional to the number of index pointers of C plus the number of
     * multiplications, not to the size of the matrices.
     *
     * @param C output matrix,
     * @param B multiplication matrix
     * @note will overwrite existing data, indexptrs, indexvals for C, but will
     * use preallocated space for these vars, and C's workspace
     */
    void sparse_multiply(SUNMatrixWrapper& C, SUNMatrixWrapper const& B) const;

    /**
     * @brief Perform sparse matrix matrix addition C = alpha * A +  beta * B
     *
     * A, B and C must all be in CSC or all be in CSR format. The time is
     * proportional to the number of index pointers plus the number of nonzero
     * entries of A and B, not to the size of the matrices.
     *
     * @param A addition matrix
     * @param alpha scalar A
     * @param B addition matrix
     * @param beta scalar B
     * @note will overwrite existing data, indexptrs, indexvals for C, but will
     * use preallocated space for these vars, and C's workspace
     */
    void sparse_add(
        SUNMatrixWrapper const& A, realtype alpha, SUNMatrixWrapper const& B,
        realtype beta
    );

    /**
     * @brief Perform matrix-matrix addition A = sum(mats(0)...mats(len(mats)))
     *
     * @param mats vector of sparse matrices
     * @note will overwrite existing data, indexptrs, indexvals for A, but will
     * use preallocated space for these vars
     */
    void sparse_sum(std::vector<SUNMatrixWrapper> const& mats);

    /**
     * @brief Compute x = x + beta * A(:,k), where x is a dense vector and
     * A(:,k) is sparse, and update the sparsity pattern for C(:,j) if
     * applicable
     *
     * This function currently has two purposes:
     *   - perform parts of sparse matrix-matrix multiplication
     * C(:,j)=A(:,k)*B(k,j) enabled by passing beta=B(k,j), x=C(:,j), C=C,
     * w=sparsity of C(:,j) from B(k,0...j-1), nnz=nnz(C(:,0...j-1)
     *   - add the k-th column of the sparse matrix A multiplied by beta to the
     * dense vector x. enabled by passing beta=*, x=x, C=nullptr, w=nullptr,
     * nnz=*
     *
     * @param k column index
     * @param beta scaling factor
     * @param w index workspace, (w[i]<mark) indicates non-zeroness of C(i,j)
     * (dimension: m), if this is a nullptr, sparsity pattern of C will not be
     * updated (if applicable).
     * @param x dense output vector (dimension: m)
     * @param mark marker for w to indicate nonzero pattern
     * @param C sparse output matrix, if this is a nullptr, sparsity pattern of
     * C will not be updated
     * @param nnz number of nonzeros that were already written to C
     * @return updated number of nonzeros in C
     */
    sunindextype scatter(
        sunindextype k, realtype beta, sunindextype* w, gsl::span<realtype> x,
        sunindextype mark, SUNMatrixWrapper* C, sunindextype nnz
    ) const;

    /**
     * @brief Compute transpose A' of sparse matrix A and writes it to the
     * matrix C = alpha * A'
     *
     * @param C output matrix (sparse or dense)
     * @param alpha scalar multiplier
     * @param blocksize blocksize for transposition. For full matrix transpose
     * set to ncols/nrows
     */
    void transpose(
        SUNMatrixWrapper& C, realtype alpha, sunindextype blocksize
    ) const;

    /**
     * @brief Writes a sparse matrix A to a dense matrix D.
     *
     * @param D dense output matrix
     */
    void to_dense(SUNMatrixWrapper& D) const;

    /**
     * @brief Writes the diagonal of sparse matrix A to a dense vector v.
     *
     * @param v dense output vector
     */
    void to_diag(N_Vector v) const;

    /**
     * @brief Set to 0.0, for sparse matrices also resets indexptr/indexvals
     */
    void zero();

    /**
     * @brief Get matrix id
     *
     * @return SUNMatrix_ID
     */
    [[nodiscard]] SUNMatrix_ID matrix_id() const { return id_; }

    /**
     * @brief Update internal cache, needs to be called after external
     * manipulation of matrix_->content
     */
    void refresh();

    /**
     * @brief Get SUNDIALS context
     *
     * @return SUNDIALS context or nullptr if the matrix is empty
     */
    [[nodiscard]] SUNContext get_ctx() const;

    /**
     * @brief Set SUNContext
     *
     * Update the SUNContext of the wrapped SUNMatrix.
     *
     * @param ctx SUNDIALS context to set
     */
    void set_ctx(SUNContext ctx) {
        if (matrix_) {
            matrix_->sunctx = ctx;
        }
    }

  private:
    /**
     * @brief Prepare the workspace of sparse_multiply and sparse_add, which
     * accumulate one compressed vector (column for CSC, row for CSR) of this
     * matrix at a time
     *
     * The workspace persists across calls. Instead of clearing the marks for
     * every call, each call uses new marks.
     *
     * @param num_marks number of marks needed (one per compressed vector)
     * @return first mark to use
     */
    sunindextype prepare_workspace(sunindextype num_marks);

    /**
     * @brief Number of entries of a compressed vector (rows for CSC, columns
     * for CSR)
     * @return number of entries
     */
    [[nodiscard]] sunindextype num_minor() const;

    /**
     * @brief Index workspace of sparse_multiply and sparse_add:
     * work_marks_[i] equals the mark of the current compressed vector if
     * entry i is nonzero in it (dimension: num_minor())
     */
    std::vector<sunindextype> work_marks_;

    /**
     * @brief Value workspace of sparse_multiply and sparse_add
     * (dimension: num_minor())
     */
    std::vector<realtype> work_values_;

    /**
     * @brief Last mark used in work_marks_
     */
    sunindextype work_mark_{0};

    /**
     * @brief SUNMatrix to which all methods are applied
     */
    SUNMatrix matrix_{nullptr};

    /**
     * @brief cache for SUNMatrixGetId(matrix_)
     */
    SUNMatrix_ID id_{SUNMATRIX_CUSTOM};

    /**
     * @brief cache for SUNMatrixGetId(matrix_)
     */
    int sparsetype_{CSC_MAT};

    /**
     * @brief cache for SM_INDEXPTRS_S(matrix_)[SM_NP_S(matrix_)]
     */
    sunindextype num_nonzeros_{0};
    /**
     * @brief cache for SM_NNZ_S(matrix_)
     */
    sunindextype capacity_{0};

    /**
     * @brief cache for SM_DATA_S(matrix_)
     */
    realtype* data_{nullptr};
    /**
     * @brief cache for SM_INDEXPTRS_S(matrix_)
     */
    sunindextype* indexptrs_{nullptr};
    /**
     * @brief cache for SM_INDEXVALS_S(matrix_)
     */
    sunindextype* indexvals_{nullptr};

    /**
     * @brief cache for SM_ROWS_X(matrix_)
     */
    sunindextype num_rows_{0};
    /**
     * @brief cache for SM_COLUMS_X(matrix_)
     */
    sunindextype num_columns_{0};
    /**
     * @brief cache for SM_NP_S(matrix_)
     */
    sunindextype num_indexptrs_{0};

    /**
     * @brief call update_ptrs & update_size
     */
    void finish_init();
    /**
     * @brief update data_, indexptrs_, indexvals_ if applicable
     */
    void update_ptrs();
    /**
     * @brief update num_rows_, num_columns_, num_indexptrs if applicable
     */
    void update_size();
    /**
     * @brief indicator whether this wrapper allocated matrix_ and is
     * responsible for deallocation
     */
    bool ownmat_ = true;
};

/**
 * @brief Output formatter for SUNMatrixWrapper.
 *
 * @param os output stream
 * @param mat SUNMatrixWrapper to output
 * @return os
 */
inline std::ostream& operator<<(std::ostream& os, SUNMatrixWrapper const& mat) {
    // convert sparse to dense for easy printing
    if (mat.matrix_id() == SUNMATRIX_SPARSE) {
        SUNMatrixWrapper dense_mat(mat.rows(), mat.columns(), mat.get_ctx());
        mat.to_dense(dense_mat);
        return os << dense_mat;
    }

    os << "[";
    for (sunindextype i = 0; i < mat.rows(); ++i) {
        if (i > 0)
            os << ", ";
        os << "[";
        for (sunindextype j = 0; j < mat.columns(); ++j) {
            if (j > 0)
                os << ", ";
            os << mat.get_data(i, j);
        }
        os << "]";
    }
    os << "]";
    return os;
}

/**
 * @brief Convert a flat index to a pair of row/column indices.
 *
 * @param i flat index
 * @param m referred to matrix
 * @return row index, column index
 */
auto unravel_index(sunindextype i, SUNMatrix m)
    -> std::pair<sunindextype, sunindextype>;

} // namespace amici

namespace gsl {
/**
 * @brief Create span from SUNMatrix
 *
 * @param m SUNMatrix (may be `nullptr`, for an empty matrix)
 * @return Created span
 */
inline span<amici::realtype> make_span(SUNMatrix const m) {
    if (!m)
        return {};
    switch (SUNMatGetID(m)) {
    case SUNMATRIX_DENSE:
        return span(SM_DATA_D(m), SM_LDATA_D(m));
    case SUNMATRIX_SPARSE:
        return span(SM_DATA_S(m), SM_NNZ_S(m));
    default:
        throw amici::AmiException("Unimplemented SUNMatrix type for make_span");
    }
}
} // namespace gsl

#endif // AMICI_SUNDIALS_MATRIX_WRAPPER_H
