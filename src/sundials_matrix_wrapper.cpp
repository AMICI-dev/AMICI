#include <amici/sundials_matrix_wrapper.h>
#include <sundials/sundials_matrix.h> // return codes

#include <amici/cblas.h>

#include <algorithm>
#include <limits>
#include <new>       // bad_alloc
#include <stdexcept> // invalid_argument and domain_error
#include <utility>

namespace amici {

SUNMatrixWrapper::SUNMatrixWrapper(
    sunindextype M, sunindextype N, sunindextype NNZ, int sparsetype,
    SUNContext sunctx
)
    : matrix_(
          M * N != 0 ? SUNSparseMatrix(M, N, NNZ, sparsetype, sunctx) : nullptr
      )
    , id_(SUNMATRIX_SPARSE)
    , sparsetype_(sparsetype) {

    if (sparsetype != CSC_MAT && sparsetype != CSR_MAT)
        throw std::invalid_argument(
            "Invalid sparsetype. Must be CSC_MAT or "
            "CSR_MAT"
        );

    if (NNZ && M && N && !matrix_)
        throw std::bad_alloc();

    finish_init();
    assert(num_nonzeros() == 0);
    assert(NNZ == capacity() || !matrix_);
    assert(M == rows() || !matrix_);
    assert(N == columns() || !matrix_);
}

SUNMatrixWrapper::SUNMatrixWrapper(
    sunindextype M, sunindextype N, SUNContext sunctx
)
    : matrix_(M * N != 0 ? SUNDenseMatrix(M, N, sunctx) : nullptr)
    , id_(SUNMATRIX_DENSE) {
    if (M && N && !matrix_)
        throw std::bad_alloc();

    finish_init();
    assert(M == rows() || !matrix_);
    assert(N == columns() || !matrix_);
}

SUNMatrixWrapper::SUNMatrixWrapper(
    sunindextype M, sunindextype ubw, sunindextype lbw, SUNContext sunctx
)
    : matrix_(SUNBandMatrix(M, ubw, lbw, sunctx))
    , id_(SUNMATRIX_BAND) {
    if (M && !matrix_)
        throw std::bad_alloc();
    finish_init();
}

SUNMatrixWrapper::SUNMatrixWrapper(
    SUNMatrixWrapper const& A, realtype droptol, int sparsetype
)
    : id_(SUNMATRIX_SPARSE)
    , sparsetype_(sparsetype) {
    if (sparsetype != CSC_MAT && sparsetype != CSR_MAT)
        throw std::invalid_argument(
            "Invalid sparsetype. Must be CSC_MAT or "
            "CSR_MAT"
        );

    switch (A.matrix_id()) {
    case SUNMATRIX_DENSE:
        matrix_ = SUNSparseFromDenseMatrix(A.get(), droptol, sparsetype);
        break;
    case SUNMATRIX_BAND:
        matrix_ = SUNSparseFromBandMatrix(A.get(), droptol, sparsetype);
        break;
    default:
        throw std::invalid_argument(
            "Invalid Matrix. Must be SUNMATRIX_DENSE or"
            " SUNMATRIX_BAND"
        );
    }
    if (!matrix_)
        throw std::bad_alloc();
    finish_init();
}

static SUNMatrix_ID get_sparse_id_w_default(SUNMatrix mat) {
    if (mat)
        return SUNMatGetID(mat);
    return SUNMATRIX_CUSTOM;
}

static int get_sparse_type_w_default(SUNMatrix mat) {
    if (mat && SUNMatGetID(mat) == SUNMATRIX_SPARSE)
        return SM_SPARSETYPE_S(mat);
    return CSC_MAT;
}

SUNMatrixWrapper::SUNMatrixWrapper(SUNMatrix mat)
    : matrix_(mat)
    , id_(get_sparse_id_w_default(mat))
    , sparsetype_(get_sparse_type_w_default(mat))
    , ownmat_(false) {
    finish_init();
}

SUNMatrixWrapper::~SUNMatrixWrapper() {
    if (matrix_ && ownmat_)
        SUNMatDestroy(matrix_);
}

SUNMatrixWrapper::SUNMatrixWrapper(SUNMatrixWrapper const& other)
    : id_(get_sparse_id_w_default(other.matrix_))
    , sparsetype_(get_sparse_type_w_default(other.matrix_)) {
    if (!other.matrix_)
        return;

    matrix_ = SUNMatClone(other.matrix_);
    if (!matrix_)
        throw std::bad_alloc();

    SUNMatCopy(other.matrix_, matrix_);
    finish_init();
}

SUNMatrixWrapper::SUNMatrixWrapper(SUNMatrixWrapper&& other)
    : id_(get_sparse_id_w_default(other.matrix_))
    , sparsetype_(get_sparse_type_w_default(other.matrix_)) {
    std::swap(matrix_, other.matrix_);
    finish_init();
}

SUNMatrixWrapper& SUNMatrixWrapper::operator=(SUNMatrixWrapper const& other) {
    if (&other == this)
        return *this;
    return *this = SUNMatrixWrapper(other);
}

SUNMatrixWrapper& SUNMatrixWrapper::operator=(SUNMatrixWrapper&& other) {
    std::swap(matrix_, other.matrix_);
    id_ = other.id_;
    sparsetype_ = other.sparsetype_;
    finish_init();
    return *this;
}

void SUNMatrixWrapper::reallocate(sunindextype nnz) {
    if (sparsetype() != CSC_MAT && sparsetype() != CSR_MAT)
        throw std::invalid_argument(
            "Invalid sparsetype. Must be CSC_MAT or "
            "CSR_MAT."
        );

    if (int ret = SUNSparseMatrix_Reallocate(matrix_, nnz) != SUN_SUCCESS)
        throw std::runtime_error(
            "SUNSparseMatrix_Reallocate failed with error code "
            + std::to_string(ret) + "."
        );

    update_ptrs();
    capacity_ = nnz;
    assert((nnz && columns() && rows()) || !matrix_);
}

void SUNMatrixWrapper::realloc() {
    if (sparsetype() != CSC_MAT && sparsetype() != CSR_MAT)
        throw std::invalid_argument(
            "Invalid sparsetype. Must be CSC_MAT or "
            "CSR_MAT."
        );
    if (int ret = SUNSparseMatrix_Realloc(matrix_) != SUN_SUCCESS)
        throw std::runtime_error(
            "SUNSparseMatrix_Realloc failed with error code "
            + std::to_string(ret) + "."
        );

    update_ptrs();
    capacity_ = num_nonzeros_;
    assert(capacity() || !matrix_);
}

sunindextype SUNMatrixWrapper::num_indexptrs() const {
    assert(matrix_id() == SUNMATRIX_SPARSE);
    assert(
        !matrix_
        || (sparsetype() == CSC_MAT ? num_indexptrs_ == num_columns_
                                    : num_indexptrs_ == num_rows_)
    );
    assert(!matrix_ || num_indexptrs_ == SM_NP_S(matrix_));
    return num_indexptrs_;
}

sunindextype SUNMatrixWrapper::capacity() const {
    assert(matrix_id() == SUNMATRIX_SPARSE);
    assert(!matrix_ || capacity_ == SM_NNZ_S(matrix_));
    return capacity_;
}

sunindextype SUNMatrixWrapper::num_nonzeros() const {
    assert(matrix_id() == SUNMATRIX_SPARSE);
    assert(
        !matrix_ || num_nonzeros_ == SM_INDEXPTRS_S(matrix_)[SM_NP_S(matrix_)]
    );
    return num_nonzeros_;
}

realtype const* SUNMatrixWrapper::data() const { return data_; }

realtype* SUNMatrixWrapper::data() { return data_; }

int SUNMatrixWrapper::sparsetype() const {
    assert(matrix_);
    assert(matrix_id() == SUNMATRIX_SPARSE);
    return sparsetype_;
}

void SUNMatrixWrapper::scale(realtype a) {
    if (matrix_) {
        auto const cap = capacity();
        for (sunindextype idx = 0; idx < cap; ++idx)
            data_[idx] *= a;
    }
}

void SUNMatrixWrapper::multiply(
    N_Vector c, const_N_Vector b, realtype const alpha
) const {
    multiply(
        gsl::make_span<realtype>(NV_DATA_S(c), NV_LENGTH_S(c)),
        gsl::make_span<realtype const>(NV_DATA_S(b), NV_LENGTH_S(b)), alpha
    );
}

#ifndef NDEBUG
static void check_csc(SUNMatrixWrapper const* mat) {
    assert(mat->matrix_id() == SUNMATRIX_SPARSE);
    assert(mat->sparsetype() == CSC_MAT);
}
#else
// avoid "unused parameter" warning
static void check_csc(SUNMatrixWrapper const* /*mat*/) {}
#endif

void SUNMatrixWrapper::multiply(
    gsl::span<realtype> c, gsl::span<realtype const> b, realtype const alpha
) const {

    if (!matrix_)
        return;

    assert(rows() == gsl::narrow<sunindextype>(c.size()));
    assert(columns() == gsl::narrow<sunindextype>(b.size()));

    switch (matrix_id()) {
    case SUNMATRIX_DENSE:
        amici_dgemv(
            BLASLayout::colMajor, BLASTranspose::noTrans,
            gsl::narrow<int>(rows()), gsl::narrow<int>(columns()), alpha,
            data(), gsl::narrow<int>(rows()), b.data(), 1, 1.0, c.data(), 1
        );
        break;
    case SUNMATRIX_SPARSE:
        if (!num_nonzeros()) {
            return;
        }
        if (sparsetype() == CSR_MAT) {
            for (sunindextype irow = 0; irow < rows(); ++irow) {
                auto const idx_next_row = get_indexptr(irow + 1);
                for (auto idx = get_indexptr(irow); idx < idx_next_row; ++idx)
                    c[irow] += alpha * get_data(idx) * b[get_indexval(idx)];
            }
            break;
        }
        check_csc(this);
        {
            // c += (alpha * b[icol]) * A(:, icol)
            auto* const c_data = c.data();
            for (sunindextype icol = 0; icol < columns(); ++icol) {
                auto const b_icol = b[icol] * alpha;
                auto const idx_next_col = get_indexptr(icol + 1);
                for (auto idx = get_indexptr(icol); idx < idx_next_col; ++idx) {
                    assert(
                        get_indexval(idx) >= 0 && get_indexval(idx) < rows()
                    );
                    c_data[get_indexval(idx)] += b_icol * get_data(idx);
                }
            }
        }
        break;
    default:
        throw std::domain_error("Not Implemented.");
    }
}

void SUNMatrixWrapper::transpose_multiply(
    gsl::span<realtype> c, gsl::span<realtype const> b,
    gsl::span<int const> cols, gsl::span<char const> use_rows
) const {
    if (!matrix_)
        return;

    if (matrix_id() != SUNMATRIX_SPARSE || sparsetype() != CSC_MAT)
        throw std::domain_error("Not Implemented.");

    assert(rows() == gsl::narrow<sunindextype>(b.size()));
    assert(
        cols.empty() ? columns() == gsl::narrow<sunindextype>(c.size())
                     : cols.size() == c.size()
    );

    assert(
        use_rows.empty() || rows() == gsl::narrow<sunindextype>(use_rows.size())
    );

    if (!num_nonzeros())
        return;

    // A[:,icol]^T * b, without the rows that are not used
    auto const column_product = [this, b, use_rows](sunindextype const icol) {
        realtype product = 0.0;
        auto const idx_next_col = get_indexptr(icol + 1);
        for (auto idx = get_indexptr(icol); idx < idx_next_col; ++idx) {
            auto const row = get_indexval(idx);
            if (use_rows.empty() || use_rows[row])
                product += get_data(idx) * b[row];
        }
        return product;
    };

    if (cols.empty()) {
        for (sunindextype icol = 0; icol < columns(); ++icol)
            c[icol] += column_product(icol);
    } else {
        for (std::size_t icols = 0; icols < cols.size(); ++icols)
            c[icols] += column_product(cols[icols]);
    }
}

void SUNMatrixWrapper::multiply(
    N_Vector c, const_N_Vector b, gsl::span<int const> cols, bool transpose
) const {
    multiply(
        gsl::make_span<realtype>(NV_DATA_S(c), NV_LENGTH_S(c)),
        gsl::make_span<realtype const>(NV_DATA_S(b), NV_LENGTH_S(b)), cols,
        transpose
    );
}

void SUNMatrixWrapper::multiply(
    gsl::span<realtype> c, gsl::span<realtype const> b,
    gsl::span<int const> cols, bool transpose
) const {
    if (!matrix_)
        return;

    if (transpose) {
        assert(cols.size() == c.size());
        assert(rows() == gsl::narrow<sunindextype>(b.size()));
    } else {
        assert(rows() == gsl::narrow<sunindextype>(c.size()));
        assert(columns() == gsl::narrow<sunindextype>(b.size()));
    }

    check_csc(this);

    if (!num_nonzeros())
        return;

    /* Carry out actual multiplication */
    auto c_ptr = c.data();
    auto b_ptr = b.data();

    if (transpose) {
        auto cols_size = cols.size();
        for (std::size_t icols = 0; icols < cols_size; ++icols) {
            auto idx_next_col = get_indexptr(cols[icols] + 1);
            for (sunindextype idx = get_indexptr(cols[icols]);
                 idx < idx_next_col; ++idx) {

                auto idx_val = get_indexval(idx);
                assert(icols < c.size());
                assert(gsl::narrow<std::size_t>(idx_val) < b.size());

                c_ptr[icols] += get_data(idx) * b_ptr[idx_val];
            }
        }
    } else {
        auto num_cols = gsl::narrow<std::size_t>(columns());
        for (std::size_t icols = 0; icols < num_cols; ++icols) {
            auto idx_next_col = get_indexptr(cols[icols] + 1);

            for (sunindextype idx = get_indexptr(cols[icols]);
                 idx < idx_next_col; ++idx) {
                auto idx_val = get_indexval(idx);

                assert(icols < b.size());
                assert(gsl::narrow<std::size_t>(idx_val) < c.size());

                c_ptr[idx_val] += get_data(idx) * b_ptr[icols];
            }
        }
    }
}

void SUNMatrixWrapper::add_to_dense(
    gsl::span<realtype> dense, gsl::span<int const> column_map
) const {
    if (!matrix_)
        return;
    if (matrix_id() != SUNMATRIX_SPARSE)
        throw std::domain_error("Not Implemented.");
    if (!num_nonzeros())
        return;

    assert(
        column_map.empty()
        || column_map.size() == gsl::narrow<std::size_t>(columns())
    );

    auto const nrows = rows();
    auto const num_vectors = num_indexptrs();
    // column of `dense` for a column of this matrix, negative to skip it
    auto const dense_column
        = [column_map](sunindextype const col) -> sunindextype {
        return column_map.empty() ? col
                                  : column_map[gsl::narrow<std::size_t>(col)];
    };

    if (sparsetype() == CSC_MAT) {
        for (sunindextype col = 0; col < num_vectors; ++col) {
            auto const dense_col = dense_column(col);
            if (dense_col < 0)
                continue;
            auto const offset = dense_col * nrows;
            auto const idx_end = get_indexptr(col + 1);
            for (auto idx = get_indexptr(col); idx < idx_end; ++idx)
                dense[gsl::narrow<std::size_t>(get_indexval(idx) + offset)]
                    += get_data(idx);
        }
    } else {
        for (sunindextype row = 0; row < num_vectors; ++row) {
            auto const idx_end = get_indexptr(row + 1);
            for (auto idx = get_indexptr(row); idx < idx_end; ++idx) {
                auto const dense_col = dense_column(get_indexval(idx));
                if (dense_col < 0)
                    continue;
                dense[gsl::narrow<std::size_t>(row + dense_col * nrows)]
                    += get_data(idx);
            }
        }
    }
}

sunindextype SUNMatrixWrapper::num_minor() const {
    return sparsetype() == CSC_MAT ? rows() : columns();
}

sunindextype SUNMatrixWrapper::prepare_workspace(sunindextype const num_marks) {
    auto const size = gsl::narrow<std::size_t>(num_minor());
    if (work_marks_.size() != size) {
        work_marks_.assign(size, 0);
        work_values_.assign(size, 0.0);
        work_mark_ = 0;
    } else if (
        work_mark_ > std::numeric_limits<sunindextype>::max() - num_marks
    ) {
        std::ranges::fill(work_marks_, 0);
        work_mark_ = 0;
    }
    auto const first_mark = work_mark_ + 1;
    work_mark_ += num_marks;
    return first_mark;
}

#ifndef NDEBUG
static void check_same_sparsetype(
    SUNMatrixWrapper const* a, SUNMatrixWrapper const* b,
    SUNMatrixWrapper const* c
) {
    assert(a->matrix_id() == SUNMATRIX_SPARSE);
    assert(a->sparsetype() == CSC_MAT || a->sparsetype() == CSR_MAT);
    assert(b->matrix_id() == SUNMATRIX_SPARSE);
    assert(b->sparsetype() == a->sparsetype());
    assert(c->matrix_id() == SUNMATRIX_SPARSE);
    assert(c->sparsetype() == a->sparsetype());
}
#else
// avoid "unused parameter" warning
static void check_same_sparsetype(
    SUNMatrixWrapper const* /*a*/, SUNMatrixWrapper const* /*b*/,
    SUNMatrixWrapper const* /*c*/
) {}
#endif

void SUNMatrixWrapper::sparse_multiply(
    SUNMatrixWrapper& C, SUNMatrixWrapper const& B
) const {
    if (!matrix_ || !B.matrix_ || !C.matrix_)
        return;

    check_same_sparsetype(this, &B, &C);

    assert(rows() == gsl::narrow<sunindextype>(C.rows()));
    assert(C.columns() == B.columns());
    assert(gsl::narrow<sunindextype>(B.rows()) == columns());

    if (columns() == 0 || rows() == 0 || B.columns() == 0 || num_nonzeros() == 0
        || B.num_nonzeros() == 0) {
        C.zero();
        return;
    }

    /* see
     * https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_multiply.c
     * modified such that we don't need to use CSparse memory structure and can
     * work with preallocated C. This should minimize number of necessary
     * reallocations as we can assume that C doesn't change size.
     *
     * The algorithm is formulated for CSC: column j of C is the sum of the
     * columns k of A, scaled by B(k, j). The arrays of a CSR matrix are those
     * of its transpose in CSC, so for CSR, C^T = B^T * A^T is computed: row j
     * of C is the sum of the rows k of B, scaled by A(j, k).
     */
    auto const& scattered = sparsetype() == CSC_MAT ? *this : B;
    auto const& scaling = sparsetype() == CSC_MAT ? B : *this;

    auto const num_vectors = C.num_indexptrs();
    auto const first_mark = C.prepare_workspace(num_vectors);
    auto& x = C.work_values_;

    sunindextype nnz = 0; // this keeps track of the nonzero index in C
    for (sunindextype j = 0; j < num_vectors; ++j) {
        C.set_indexptr(j, nnz); /* vector j of C starts here */

        // reallocate if the vector might not fit
        sunindextype max_nnz = 0;
        for (auto idx = scaling.get_indexptr(j);
             idx < scaling.get_indexptr(j + 1); ++idx) {
            auto const k = scaling.get_indexval(idx);
            max_nnz
                += scattered.get_indexptr(k + 1) - scattered.get_indexptr(k);
        }
        if (nnz + max_nnz > C.capacity()) {
            /*
             * if memory usage becomes a concern, remove the factor two here,
             * as it effectively trades memory efficiency against less
             * reallocations
             */
            C.reallocate(std::max(2 * C.capacity(), nnz + max_nnz));
        }

        for (auto idx = scaling.get_indexptr(j);
             idx < scaling.get_indexptr(j + 1); ++idx) {
            nnz = scattered.scatter(
                scaling.get_indexval(idx), scaling.get_data(idx),
                C.work_marks_.data(), gsl::make_span(x), first_mark + j, &C, nnz
            );
        }
        for (sunindextype cidx = C.get_indexptr(j); cidx < nnz; cidx++)
            C.set_data(cidx, x[C.get_indexval(cidx)]); // copy data to C
    }
    C.set_indexptr(num_vectors, nnz);

    /*
     * do not reallocate here since we rather keep a matrix that is a bit
     * bigger than repeatedly resizing this matrix.
     */
}

void SUNMatrixWrapper::sparse_add(
    SUNMatrixWrapper const& A, realtype alpha, SUNMatrixWrapper const& B,
    realtype beta
) {
    // matrix_ == nullptr is allowed on the first call
    if (!A.matrix_ || !B.matrix_)
        return;

    check_same_sparsetype(&A, &B, this);

    assert(rows() == gsl::narrow<sunindextype>(A.rows()));
    assert(rows() == gsl::narrow<sunindextype>(B.rows()));
    assert(columns() == gsl::narrow<sunindextype>(A.columns()));
    assert(columns() == gsl::narrow<sunindextype>(B.columns()));

    if (columns() == 0 || rows() == 0
        || (A.num_nonzeros() + B.num_nonzeros() == 0)) {
        zero();
        return; // nothing to do
    }

    /* see
     * https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_add.c
     * modified such that we don't need to use CSparse memory structure and can
     * work with preallocated C. This should minimize number of necessary
     * reallocations as we can assume that C doesn't change size.
     * The compressed vectors are columns for CSC and rows for CSR.
     */

    sunindextype nnz = 0; // this keeps track of the nonzero index in C

    // first call, make sure that matrix is initialized with no capacity
    if (!capacity())
        reallocate(A.num_nonzeros() + B.num_nonzeros());

    auto const num_vectors = num_indexptrs();
    auto const first_mark = prepare_workspace(num_vectors);
    auto& x = work_values_;

    for (sunindextype j = 0; j < num_vectors; j++) {
        set_indexptr(j, nnz); /* vector j of C starts here */
        auto const mark = first_mark + j;
        // Reallocate if the vector does not fit. All entries of A are new to
        //  it, those of B only if A does not have them.
        auto num_new = A.get_indexptr(j + 1) - A.get_indexptr(j);
        if (nnz + num_new > capacity())
            reallocate(std::max(2 * capacity(), nnz + num_new));
        nnz = A.scatter(
            j, alpha, work_marks_.data(), gsl::make_span(x), mark, this, nnz
        );
        num_new = B.get_indexptr(j + 1) - B.get_indexptr(j);
        if (nnz + num_new > capacity()) {
            // Count the new entries, so that a matrix that exactly fits the
            //  sum, as after the first call, is not reallocated.
            num_new = 0;
            for (auto idx = B.get_indexptr(j); idx < B.get_indexptr(j + 1);
                 ++idx)
                num_new += work_marks_[B.get_indexval(idx)] < mark;
            if (nnz + num_new > capacity())
                reallocate(std::max(2 * capacity(), nnz + num_new));
        }
        nnz = B.scatter(
            j, beta, work_marks_.data(), gsl::make_span(x), mark, this, nnz
        );
        for (sunindextype cidx = get_indexptr(j); cidx < nnz; cidx++) {
            auto x_idx = get_indexval(cidx);
            assert(x_idx >= 0 && gsl::narrow<std::size_t>(x_idx) < x.size());
            set_data(cidx, x[x_idx]); // copy data to C
        }
    }
    set_indexptr(num_vectors, nnz);
    if (capacity() == A.num_nonzeros() + B.num_nonzeros())
        // resize if necessary, will have correct size in future calls
        realloc();
}

void SUNMatrixWrapper::sparse_sum(std::vector<SUNMatrixWrapper> const& mats) {
    // matrix_ == nullptr is allowed on the first call
    auto all_empty = std::ranges::all_of(mats, [](SUNMatrixWrapper const& m) {
        return !m.matrix_;
    });
    if (all_empty)
        return;

    check_csc(this);
    int max_total_nonzero = 0;
    for (auto& mat : mats) {
        check_csc(&mat);
        assert(rows() == mat.rows());
        assert(columns() == mat.columns());
        max_total_nonzero += mat.num_nonzeros();
    }

    zero();

    if (columns() == 0 || rows() == 0 || max_total_nonzero == 0)
        return; // nothing to do

    /* see
     * https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_add.c
     * modified such that we don't need to use CSparse memory structure and can
     * work with preallocated C. This should minimize number of necessary
     * reallocations as we can assume that C doesn't change size.
     */

    sunindextype nnz = 0; // this keeps track of the nonzero index in C

    // first call, make sure that matrix is initialized with no capacity
    if (!capacity())
        reallocate(max_total_nonzero);

    auto w = std::vector<sunindextype>(rows());
    auto x = std::vector<realtype>(rows());

    for (sunindextype acol = 0; acol < columns(); acol++) {
        set_indexptr(acol, nnz); /* column j of A starts here */
        for (auto const& mat : mats)
            nnz = mat.scatter(
                acol, 1.0, w.data(), gsl::make_span(x), acol + 1, this, nnz
            );
        // no reallocation should happen here
        for (sunindextype aidx = get_indexptr(acol); aidx < nnz; aidx++) {
            auto x_idx = get_indexval(aidx);
            assert(x_idx >= 0 && gsl::narrow<std::size_t>(x_idx) < x.size());
            set_data(aidx, x[x_idx]); // copy data to C
        }
    }
    set_indexptr(num_indexptrs(), nnz);
    if (capacity() == max_total_nonzero)
        // resize if necessary
        realloc();
}

sunindextype SUNMatrixWrapper::scatter(
    sunindextype const acol, realtype const beta, sunindextype* w,
    gsl::span<realtype> x, sunindextype const mark, SUNMatrixWrapper* C,
    sunindextype nnz
) const {
    if (!matrix_)
        return nnz;

    // CSC: scatter column acol; CSR: scatter row acol
    assert(!C || !C->matrix_ || C->sparsetype() == sparsetype());

    if (!num_nonzeros())
        return nnz;

    auto x_data = x.data();
    /* see
     * https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_scatter.c
     */

    for (sunindextype aidx = get_indexptr(acol); aidx < get_indexptr(acol + 1);
         aidx++) {
        auto arow = get_indexval(aidx); /* A(arow,acol) is nonzero */
        assert(arow >= 0 && gsl::narrow<std::size_t>(arow) <= x.size());
        if (w && w[arow] < mark) {
            w[arow] = mark; /* arow is new entry in C(:,*) */
            if (C)
                C->set_indexval(
                    nnz++, arow
                ); /* add arow to pattern of C(:,*) */
            x_data[arow]
                = beta * get_data(aidx); /* x(arow) = beta*A(arow,acol) */
        } else {
            x_data[arow]
                += beta * get_data(aidx); /* arow exists in C(:,*) already */
        }
    }
    assert(!C || nnz <= C->capacity());
    return nnz;
}

// https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_cumsum.c
/* p [0..n] = cumulative sum of c[0..n-1], and then copy p [0..n-1] into c */
static void cumsum(gsl::span<sunindextype> p, std::vector<sunindextype>& c) {
    sunindextype nz = 0;
    assert(p.size() == c.size() + 1);
    for (sunindextype i = 0; i < gsl::narrow<sunindextype>(c.size()); i++) {
        p[i] = nz;
        nz += c[i];
        c[i] = p[i]; /* also copy p[0..n-1] back into c[0..n-1]*/
    }
    p[c.size()] = nz;
}

void SUNMatrixWrapper::transpose(
    SUNMatrixWrapper& C, realtype const alpha, sunindextype blocksize
) const {
    if (!matrix_ || !C.matrix_)
        return;

    auto C_matrix_id = C.matrix_id();
    if (!((C_matrix_id == SUNMATRIX_SPARSE && C.sparsetype() == CSC_MAT)
          || C_matrix_id == SUNMATRIX_DENSE))
        throw std::domain_error("Not Implemented.");

    check_csc(this);
    assert(rows() == C.rows());
    assert(columns() == C.columns());
    if (C_matrix_id == SUNMATRIX_SPARSE) {
        if (!C.capacity() && num_nonzeros())
            C.reallocate(num_nonzeros());
        assert(C.capacity() >= num_nonzeros());
    }

    assert(columns() % blocksize == 0);
    assert(rows() % blocksize == 0);
    C.zero();

    if (!num_nonzeros() || !columns() || !rows())
        return;

    // see
    // https://github.com/DrTimothyAldenDavis/SuiteSparse/blob/master/CSparse/Source/cs_transpose.c

    auto nrows = rows();

    if (C_matrix_id == SUNMATRIX_SPARSE) {
        std::vector<sunindextype> w(columns());
        auto w_data = w.data();

        for (sunindextype acol = 0; acol < nrows; acol++) { /* row counts */
            auto next_indexptr = get_indexptr(acol + 1);
            auto widx_offset = (acol / blocksize) * blocksize;
            for (sunindextype aidx = get_indexptr(acol); aidx < next_indexptr;
                 aidx++) {
                sunindextype widx
                    = widx_offset + get_indexval(aidx) % blocksize;
                assert(widx >= 0 && widx < (sunindextype)w.size());
                w_data[widx]++;
                assert(w_data[widx] <= nrows);
            }
        }
        /* row pointers */
        cumsum(gsl::make_span(C.indexptrs_, C.columns() + 1), w);
        C.num_nonzeros_ = C.indexptrs_[C.columns()];

        for (sunindextype acol = 0; acol < nrows; acol++) {
            auto next_indexptr = get_indexptr(acol + 1);
            auto ccol_offset = (acol / blocksize) * blocksize;
            auto crow_offset = acol % blocksize;
            for (sunindextype aidx = get_indexptr(acol); aidx < next_indexptr;
                 aidx++) {
                auto indexval_aidx = get_indexval(aidx);
                sunindextype ccol = ccol_offset + indexval_aidx % blocksize;
                sunindextype crow
                    = (indexval_aidx / blocksize) * blocksize + crow_offset;
                assert(crow < nrows);
                assert(ccol < columns());
                assert(aidx < capacity());
                assert(ccol >= 0 && ccol < (sunindextype)w.size());
                sunindextype cidx = w_data[ccol]++;
                C.set_indexval(cidx, crow); /* place A(i,j) as entry C(j,i) */
                C.set_data(cidx, alpha * get_data(aidx));
            }
        }
    } else {

        for (sunindextype acol = 0; acol < nrows; acol++) {
            auto next_indexptr = get_indexptr(acol + 1);

            for (sunindextype aidx = get_indexptr(acol); aidx < next_indexptr;
                 aidx++) {
                sunindextype ccol = (acol / blocksize) * blocksize
                                    + get_indexval(aidx) % blocksize;
                sunindextype crow = (get_indexval(aidx) / blocksize) * blocksize
                                    + acol % blocksize;
                assert(crow < nrows);
                assert(ccol < columns());
                C.set_data(crow, ccol, alpha * get_data(aidx));
            }
        }
    }
}

void SUNMatrixWrapper::to_dense(SUNMatrixWrapper& D) const {
    if (!matrix_ || !D.matrix_)
        return;
    check_csc(this);
    assert(rows() == D.rows());
    assert(columns() == D.columns());

    D.zero();
    if (!num_nonzeros())
        return;

    for (sunindextype icol = 0; icol < columns(); ++icol)
        for (sunindextype idx = get_indexptr(icol);
             idx < get_indexptr(icol + 1); ++idx) {
            D.set_data(get_indexval(idx), icol, get_data(idx));
        }
}

void SUNMatrixWrapper::to_diag(N_Vector v) const {
    if (!matrix_ || !v)
        return;
    check_csc(this);
    assert(rows() == columns());
    assert(rows() == NV_LENGTH_S(v));

    N_VConst(0.0, v);
    if (!num_nonzeros())
        return;

    for (sunindextype icol = 0; icol < columns(); ++icol)
        for (sunindextype idx = get_indexptr(icol);
             idx < get_indexptr(icol + 1); ++idx)
            if (get_indexval(idx) == icol)
                NV_Ith_S(v, icol) = get_data(idx);
}

void SUNMatrixWrapper::zero() {
    if (!matrix_)
        return;
    if (int res = SUNMatZero(matrix_))
        throw std::runtime_error(
            "SUNMatrixWrapper::zero() failed with " + std::to_string(res) + "."
        );
    // SUNMatZero also resets the index pointers of a sparse matrix
    if (matrix_id() == SUNMATRIX_SPARSE)
        num_nonzeros_ = 0;
}

void SUNMatrixWrapper::finish_init() {
    update_ptrs();
    update_size();
    // the matrix may have entries, e.g., a copied, moved or wrapped one
    num_nonzeros_ = matrix_ && matrix_id() == SUNMATRIX_SPARSE
                        ? indexptrs_[num_indexptrs_]
                        : 0;
}

void SUNMatrixWrapper::update_ptrs() {
    if (!matrix_) {
        data_ = nullptr;
        indexptrs_ = nullptr;
        indexvals_ = nullptr;
        return;
    }

    switch (matrix_id()) {
    case SUNMATRIX_DENSE:
        data_ = SM_DATA_D(matrix_);
        break;
    case SUNMATRIX_SPARSE:
        data_ = SM_DATA_S(matrix_);
        indexptrs_ = SM_INDEXPTRS_S(matrix_);
        indexvals_ = SM_INDEXVALS_S(matrix_);
        break;
    default:
        throw std::domain_error("Not Implemented.");
    }
}

void SUNMatrixWrapper::update_size() {
    num_indexptrs_ = 0;
    if (!matrix_) {
        num_rows_ = 0;
        num_columns_ = 0;
        return;
    }

    switch (matrix_id()) {
    case SUNMATRIX_DENSE:
        num_rows_ = SM_ROWS_D(matrix_);
        num_columns_ = SM_COLUMNS_D(matrix_);
        capacity_ = num_rows_ * num_columns_;
        break;
    case SUNMATRIX_SPARSE:
        num_rows_ = SM_ROWS_S(matrix_);
        num_columns_ = SM_COLUMNS_S(matrix_);
        capacity_ = SM_NNZ_S(matrix_);
        num_indexptrs_ = SM_NP_S(matrix_);
        break;
    default:
        throw std::domain_error("Not Implemented.");
    }
}

void SUNMatrixWrapper::refresh() {
    update_ptrs();
    update_size();
    if (matrix_id() == SUNMATRIX_SPARSE)
        num_nonzeros_ = SM_INDEXPTRS_S(matrix_)[SM_NP_S(matrix_)];
}

SUNContext SUNMatrixWrapper::get_ctx() const {
    if (matrix_)
        return matrix_->sunctx;
    return nullptr;
}

SUNMatrix SUNMatrixWrapper::get() const { return matrix_; }

std::pair<sunindextype, sunindextype>
unravel_index(sunindextype i, SUNMatrix m) {
    gsl_ExpectsDebug(i >= 0);
    auto mat_id = SUNMatGetID(m);
    if (mat_id == SUNMATRIX_DENSE) {
        gsl_ExpectsDebug(i < SM_COLUMNS_D(m) * SM_ROWS_D(m));

        auto num_rows = SM_ROWS_D(m);
        // col-major
        sunindextype row = i % num_rows;
        sunindextype col = i / num_rows;

        gsl_EnsuresDebug(row >= 0);
        gsl_EnsuresDebug(row < SM_ROWS_D(m));
        gsl_EnsuresDebug(col >= 0);
        gsl_EnsuresDebug(col < SM_COLUMNS_D(m));

        return {row, col};
    }

    if (mat_id == SUNMATRIX_SPARSE && SM_SPARSETYPE_S(m) == CSR_MAT) {
        auto nrows = SM_ROWS_S(m);
        auto index_vals = SM_INDEXVALS_S(m);
        auto index_ptrs = SM_INDEXPTRS_S(m);
        gsl_ExpectsDebug(i < SM_NNZ_S(m));
        sunindextype col = index_vals[i];
        sunindextype row = 0;
        while (row < nrows && index_ptrs[row + 1] <= i)
            ++row;

        // This can happen if indexvals / indexptrs haven't been set.
        if (row == nrows)
            return {-1, -1};

        gsl_EnsuresDebug(col >= 0);
        gsl_EnsuresDebug(col < SM_COLUMNS_S(m));
        return {row, col};
    }

    if (mat_id == SUNMATRIX_SPARSE) {
        auto nnz = SM_NNZ_S(m);
        auto ncols = SM_COLUMNS_S(m);
        auto index_vals = SM_INDEXVALS_S(m);
        auto index_ptrs = SM_INDEXPTRS_S(m);
        gsl_ExpectsDebug(i < nnz);
        sunindextype row = index_vals[i];
        sunindextype col = 0;
        while (col < ncols && index_ptrs[col + 1] <= i)
            ++col;

        // This can happen if indexvals / indexptrs haven't been set.
        if (col == ncols)
            return {-1, -1};

        gsl_EnsuresDebug(row >= 0);
        gsl_EnsuresDebug(row < SM_ROWS_S(m));
        gsl_EnsuresDebug(col >= 0);
        gsl_EnsuresDebug(col < ncols);
        return {row, col};
    }

    throw AmiException("Unimplemented SUNMatrix type for unravel_index");
}

} // namespace amici
