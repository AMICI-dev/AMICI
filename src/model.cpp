#include <amici/amici.h>
#include <amici/cblas.h>
#include <amici/exception.h>
#include <amici/misc.h>
#include <amici/model.h>
#include <amici/symbolic_functions.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>
#include <functional>
#include <numeric>
#include <optional>
#include <regex>
#include <sstream>
#include <utility>

namespace amici {

/**
 * @brief Maps ModelQuantity items to their string value
 */
std::map<ModelQuantity, std::string> const model_quantity_to_str{
    {ModelQuantity::J, "J"},
    {ModelQuantity::JB, "JB"},
    {ModelQuantity::Jv, "Jv"},
    {ModelQuantity::JvB, "JvB"},
    {ModelQuantity::JDiag, "JDiag"},
    {ModelQuantity::sx, "sx"},
    {ModelQuantity::sy, "sy"},
    {ModelQuantity::sz, "sz"},
    {ModelQuantity::srz, "srz"},
    {ModelQuantity::ssigmay, "ssigmay"},
    {ModelQuantity::ssigmaz, "ssigmaz"},
    {ModelQuantity::xdot, "xdot"},
    {ModelQuantity::sxdot, "sxdot"},
    {ModelQuantity::xBdot, "xBdot"},
    {ModelQuantity::x0, "x0"},
    {ModelQuantity::x0_rdata, "x0_rdata"},
    {ModelQuantity::x, "x"},
    {ModelQuantity::x_rdata, "x_rdata"},
    {ModelQuantity::dwdw, "dwdw"},
    {ModelQuantity::dwdx, "dwdx"},
    {ModelQuantity::dwdp, "dwdp"},
    {ModelQuantity::y, "y"},
    {ModelQuantity::dydp, "dydp"},
    {ModelQuantity::dydx, "dydx"},
    {ModelQuantity::w, "w"},
    {ModelQuantity::ws, "ws"},
    {ModelQuantity::sws, "sws"},
    {ModelQuantity::root, "root"},
    {ModelQuantity::qBdot, "qBdot"},
    {ModelQuantity::qBdot_ss, "qBdot_ss"},
    {ModelQuantity::xBdot_ss, "xBdot_ss"},
    {ModelQuantity::JSparseB_ss, "JSparseB_ss"},
    {ModelQuantity::deltax, "deltax"},
    {ModelQuantity::deltasx, "deltasx"},
    {ModelQuantity::deltaxB, "deltaxB"},
    {ModelQuantity::k, "k"},
    {ModelQuantity::p, "p"},
    {ModelQuantity::ts, "ts"},
    {ModelQuantity::dJydy, "dJydy"},
    {ModelQuantity::deltaqB, "deltaqB"},
    {ModelQuantity::dsigmaydp, "dsigmaydp"},
    {ModelQuantity::dsigmaydy, "dsigmaydy"},
    {ModelQuantity::dsigmazdp, "dsigmazdp"},
    {ModelQuantity::dJydsigmay, "dJydsigmay"},
    {ModelQuantity::dJydx, "dJydx"},
    {ModelQuantity::dJrzdx, "dJrzdx"},
    {ModelQuantity::dJzdx, "dJzdx"},
    {ModelQuantity::dzdp, "dzdp"},
    {ModelQuantity::dzdx, "dzdx"},
    {ModelQuantity::dzdt, "dzdt"},
    {ModelQuantity::dJrzdsigmaz, "dJrzdsigmaz"},
    {ModelQuantity::dJrzdrz, "dJrzdrz"},
    {ModelQuantity::dJzdsigmaz, "dJzdsigmaz"},
    {ModelQuantity::dJzdz, "dJzdz"},
    {ModelQuantity::drzdp, "drzdp"},
    {ModelQuantity::drzdx, "drzdx"},
    {ModelQuantity::deltaxB_at_trigger, "deltaxB_at_trigger"},
    {ModelQuantity::stauB, "stauB"},
    {ModelQuantity::dtaudx, "dtaudx"},
    {ModelQuantity::dtaudp, "dtaudp"},

};

static void set_nan_to_zero(gsl::span<realtype> values) {
    std::ranges::for_each(values, [](double& val) {
        if (std::isnan(val)) {
            val = 0.0;
        }
    });
}

/**
 * @brief Column of a column-major matrix
 * @param matrix column-major matrix
 * @param icol column index
 * @param nrows number of rows
 * @return the column
 */
template <typename T>
static gsl::span<T> column(gsl::span<T> matrix, int icol, int nrows) {
    return matrix.subspan(
        gsl::narrow<std::size_t>(icol) * gsl::narrow<std::size_t>(nrows),
        gsl::narrow<std::size_t>(nrows)
    );
}

template <typename T>
static gsl::span<T> column(std::vector<T>& matrix, int icol, int nrows) {
    return column(gsl::make_span(matrix), icol, nrows);
}

/**
 * @brief Entries of a compressed vector (row for CSR, column for CSC) of a
 * sparse matrix
 * @param matrix sparse matrix
 * @param i index of the compressed vector
 * @return the entries
 */
static gsl::span<realtype> compressed_vector(SUNMatrixWrapper& matrix, int i) {
    auto const begin = matrix.get_indexptr(i);
    return gsl::make_span(
        matrix.data() + begin,
        gsl::narrow<std::size_t>(matrix.get_indexptr(i + 1) - begin)
    );
}

/**
 * @brief Append the indices of the nonzero entries of the compressed vectors
 * (column indices for CSR, row indices for CSC) of a sparse matrix
 * @param indices indices to append to
 * @param matrix sparse matrix
 */
static void append_indexvals(
    std::vector<sunindextype>& indices, SUNMatrixWrapper const& matrix
) {
    for (sunindextype idx = 0; idx < matrix.num_nonzeros(); ++idx)
        indices.push_back(matrix.get_indexval(idx));
}

/**
 * @brief local helper function to get parameters
 * @param ids span of name/ids of (fixed)Parameters
 * @param values values of the (fixed)Parameters
 * @param id name/id to look for in the vector
 * @param variable_name string indicating what variable we are looking at
 * @param id_name string indicating whether name or id was specified
 * @return value of the selected parameter
 */
static realtype get_value_by_id(
    std::span<std::string_view const> const& ids,
    std::vector<realtype> const& values, std::string const& id,
    char const* variable_name, char const* id_name
) {
    auto it = std::ranges::find(ids, id);
    if (it != ids.end())
        return values.at(it - ids.begin());

    throw AmiException(
        "Could not find %s with specified %s", variable_name, id_name
    );
}

/**
 * @brief local helper function to set parameters
 * @param ids span of names/ids of (fixed)Parameters
 * @param values values of the (fixed)Parameters
 * @param value for the selected parameter
 * @param id name/id to look for in the vector
 * @param variable_name string indicating what variable we are looking at
 * @param id_name string indicating whether name or id was specified
 */
static void set_value_by_id(
    std::span<std::string_view const> const& ids, std::vector<realtype>& values,
    realtype const value, std::string const& id, char const* variable_name,
    char const* id_name
) {
    auto it = std::ranges::find(ids, id);
    if (it != ids.end())
        values.at(it - ids.begin()) = value;
    else
        throw AmiException(
            "Could not find %s with specified %s", variable_name, id_name
        );
}

/**
 * @brief local helper function to set parameters via regex
 * @param ids span of names/ids of (fixed)Parameters
 * @param values values of the (fixed)Parameters
 * @param value for the selected parameter
 * @param regex string according to which names/ids are to be matched
 * @param variable_name string indicating what variable we are looking at
 * @param id_name string indicating whether name or id was specified
 * @return number of matched names/ids
 */

static int set_value_by_id_regex(
    std::span<std::string_view const> const& ids, std::vector<realtype>& values,
    realtype value, std::string const& regex, char const* variable_name,
    char const* id_name
) {
    try {
        std::regex pattern(regex);
        int n_found = 0;
        std::match_results<std::string_view::const_iterator> m;
        for (auto const& id : ids) {
            if (std::regex_match(id.begin(), id.end(), m, pattern)) {
                values.at(&id - &ids[0]) = value;
                ++n_found;
            }
        }

        if (n_found == 0)
            throw AmiException(
                "Could not find %s with specified %s (%s)", variable_name,
                id_name, regex.c_str()
            );

        return n_found;
    } catch (std::regex_error const& e) {
        auto err_string = regex_error_to_string(e.code());
        throw AmiException(
            "Specified regex pattern %s could not be compiled:"
            " %s (%s)",
            regex.c_str(), e.what(), err_string.c_str()
        );
    }
}

Model::Model(
    ModelDimensions const& model_dimensions,
    SimulationParameters simulation_parameters, SecondOrderMode const o2mode,
    std::vector<realtype> idlist, std::vector<int> z2event,
    std::vector<Event> events
)
    : ModelDimensions(model_dimensions)
    , state_(*this)
    , derived_state_(*this)
    , z2event_(std::move(z2event))
    , state_is_non_negative_(nx_solver, false)
    , o2_mode_(o2mode)
    , id_list_(std::move(idlist))
    , simulation_parameters_(std::move(simulation_parameters))
    , events_(std::move(events)) {
    model_dimensions.validate();
    Expects(
        model_dimensions.np
        == gsl::narrow<int>(simulation_parameters_.free_parameters.size())
    );
    Expects(
        model_dimensions.nk
        == gsl::narrow<int>(simulation_parameters_.fixed_parameters.size())
    );

    Expects((events_.size() == (unsigned long)ne));

    simulation_parameters_.pscale = std::vector<ParameterScaling>(
        model_dimensions.np, ParameterScaling::none
    );

    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
    state_.fixed_parameters = simulation_parameters_.fixed_parameters;
    state_.plist = simulation_parameters_.plist;

    require_sensitivities_for_all_parameters();
}

bool operator==(Model const& a, Model const& b) {
    if (typeid(a) != typeid(b))
        return false;

    return (static_cast<ModelDimensions const&>(a)
            == static_cast<ModelDimensions const&>(b))
           && (a.o2_mode_ == b.o2_mode_) && (a.z2event_ == b.z2event_)
           && (a.id_list_ == b.id_list_)
           && (a.simulation_parameters_ == b.simulation_parameters_)
           && (a.x0data_ == b.x0data_) && (a.sx0data_ == b.sx0data_)
           && (a.nmaxevent_ == b.nmaxevent_)
           && (a.state_is_non_negative_ == b.state_is_non_negative_)
           && (a.sigma_res_ == b.sigma_res_) && (a.min_sigma_ == b.min_sigma_)
           && (a.state_ == b.state_)
           && (a.steadystate_mask_ == b.steadystate_mask_);
}

bool operator==(ModelDimensions const& a, ModelDimensions const& b) {
    if (typeid(a) != typeid(b))
        return false;
    return (a.nx_rdata == b.nx_rdata) && (a.nxtrue_rdata == b.nxtrue_rdata)
           && (a.nx_solver == b.nx_solver)
           && (a.nxtrue_solver == b.nxtrue_solver)
           && (a.nx_reinit == b.nx_reinit) && (a.np == b.np) && (a.nk == b.nk)
           && (a.ny == b.ny) && (a.nytrue == b.nytrue) && (a.nz == b.nz)
           && (a.nztrue == b.nztrue) && (a.ne == b.ne)
           && (a.ne_solver == b.ne_solver) && (a.nspl == b.nspl)
           && (a.nw == b.nw) && (a.nws == b.nws) && (a.ndwdx == b.ndwdx)
           && (a.ndwdp == b.ndwdp) && (a.ndwdw == b.ndwdw)
           && (a.ndxdotdw == b.ndxdotdw) && (a.ndJydy == b.ndJydy)
           && (a.ndJydsigmay == b.ndJydsigmay) && (a.ndsigmaydy == b.ndsigmaydy)
           && (a.ndydx == b.ndydx) && (a.ndydp == b.ndydp)
           && (a.ndsigmaydp == b.ndsigmaydp) && (a.nnz == b.nnz)
           && (a.nJ == b.nJ) && (a.ubw == b.ubw) && (a.lbw == b.lbw);
}

bool Model::has_algebraic_states() const {
    return std::ranges::any_of(id_list_, [](realtype const id) {
        return id == 0.0;
    });
}

void Model::initialize(
    realtype t, AmiVector& x, AmiVector& dx, AmiVectorArray& sx,
    AmiVectorArray& sdx, bool const computeSensitivities,
    std::vector<int>& roots_found
) {
    fws(t, state_.ws);
    check_finite(state_.ws, ModelQuantity::ws, t);
    if (computeSensitivities) {
        fsws(t, state_.ws, state_.sws);
        check_finite(state_.sws, ModelQuantity::sws, t);
    }
    initialize_state(t, x);
    initialize_splines();
    if (computeSensitivities) {
        initialize_state_sensitivities(t, sx, x);
        initialize_spline_sensitivities();
    }

    if (ne)
        initialize_events(t, x, dx, roots_found);

    // evaluate time-independent expressions once
    auto x_pos = compute_x_pos(x);
    fw(t, x_pos, true);
    fdwdw(t, x_pos, true);
    fdwdx(t, x_pos, true);
    if (computeSensitivities) {
        fdwdp(t, x_pos, true);
    }

    // requires the time-independent expressions
    initialize_state_derivatives(t, x, dx, sx, sdx, computeSensitivities);
}

void Model::initialize_state_derivatives(
    realtype const /*t*/, AmiVector& x, AmiVector& dx,
    AmiVectorArray const& /*sx*/, AmiVectorArray& /*sdx*/,
    bool const computeSensitivities
) {
    fdx0(x, dx);
    if (computeSensitivities)
        fsdx0();
}

void Model::reinitialize(
    realtype const t, AmiVector& x, AmiVectorArray& sx,
    bool const computeSensitivities
) {
    fx0_fixedParameters(t, x);

    // re-evaluate time-independent expressions once
    auto x_pos = compute_x_pos(x);
    fw(t, x_pos, true);
    fdwdw(t, x_pos, true);
    fdwdx(t, x_pos, true);
    if (computeSensitivities) {
        fsx0_fixedParameters(t, sx, x);
        fdwdp(t, x_pos, true);
    }
}

void Model::initialize_b(
    AmiVector& xB, AmiVector& dxB, AmiVector& xQB, bool posteq
) const {
    xB.zero();
    dxB.zero();
    if (!posteq)
        xQB.zero();
}

void Model::reinitialize_b(
    realtype const t, AmiVector const& x, AmiVector& xB, AmiVector& xQB
) {
    if (!get_reinitialize_fixed_parameter_initial_states() || nx_reinit() == 0)
        return;

    auto const& idxs = simulation_parameters_.reinitialization_state_idxs_sim;
    auto const* p = state_.unscaled_parameters.data();
    auto const* k = state_.fixed_parameters.data();
    auto const* ws = state_.ws.data();
    auto const* sws = state_.sws.data();
    auto const* x_pos = compute_x_pos(x);

    // xQB += (dx0/dp)^T xB for the reinitialized states. `xB` refers to the
    // solver states, `fsx0_fixedParameters` writes x_rdata. Reinitialized
    // states that were eliminated via conservation laws enter via the
    // sensitivities of the conserved totals during the main simulation.
    std::vector<realtype> sx0_rdata(nx_rdata);
    std::vector<realtype> sx0_solver(nx_solver);
    for (int ip = 0; ip < nplist(); ++ip) {
        std::ranges::fill(sx0_rdata, 0.0);
        fsx0_fixedParameters(
            sx0_rdata.data(), t, x_pos, p, k, ws, sws, plist(ip), idxs
        );
        fsx_solver(sx0_solver.data(), sx0_rdata.data());
        xQB.at(ip) += std::inner_product(
            sx0_solver.cbegin(), sx0_solver.cend(), xB.get_vector().cbegin(),
            0.0
        );
    }

    // xB <- P xB, the reinitialized states don't depend on the previous ones.
    // fx0_fixedParameters only writes the reinitialized states.
    std::vector<realtype> x0_rdata(nx_rdata, NAN);
    fx0_fixedParameters(x0_rdata.data(), t, p, k, ws, idxs);
    std::vector<realtype> x0_solver(nx_solver);
    fx_solver(x0_solver.data(), x0_rdata.data());
    for (int ix = 0; ix < nx_solver; ++ix) {
        if (!std::isnan(x0_solver[ix]))
            xB.at(ix) = 0.0;
    }
}

void Model::check_reinitialize_b_supported() {
    if (!get_reinitialize_fixed_parameter_initial_states() || nx_reinit() == 0)
        return;

    if (ncl() > 0) {
        // Reinitializing a state that shares a conservation law with other
        // states would make the conserved total depend on the other states
        // at the end of pre-equilibration, which would require the adjoint
        // of the conserved totals.
        auto& dtcldx = derived_state_.dtotal_cldx_rdata;
        fdtotal_cldx_rdata_colptrs(dtcldx);
        fdtotal_cldx_rdata_rowvals(dtcldx);
        std::vector<int> n_members(ncl(), 0);
        for (sunindextype inz = 0; inz < dtcldx.get_indexptr(nx_rdata); ++inz)
            ++n_members.at(dtcldx.get_indexval(inz));
        // `reinitialization_state_idxs_sim` may include states whose initial
        // values don't depend on the fixed parameters. Only those written by
        // fx0_fixedParameters are actually reinitialized.
        // Only the written entries matter, not their values. They are
        // detected by evaluating into a NaN-filled and a zero-filled buffer,
        // as the written values may be NaN. This may be called before
        // `initialize`, with stale static expressions.
        std::vector<realtype> x0_nan(nx_rdata, NAN);
        std::vector<realtype> x0_zero(nx_rdata, 0.0);
        for (auto* x0_rdata : {&x0_nan, &x0_zero}) {
            fx0_fixedParameters(
                x0_rdata->data(), t0(), state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                simulation_parameters_.reinitialization_state_idxs_sim
            );
        }
        for (int ix = 0; ix < nx_rdata; ++ix) {
            if (std::isnan(x0_nan[ix]) && x0_zero[ix] == 0.0)
                continue;
            for (auto inz = dtcldx.get_indexptr(ix);
                 inz < dtcldx.get_indexptr(ix + 1); ++inz) {
                if (n_members.at(dtcldx.get_indexval(inz)) > 1)
                    throw AmiException(
                        "Adjoint pre-equilibration with reinitialization "
                        "of non-constant states is not supported for "
                        "states that share a conservation law with other "
                        "states (here: %s).",
                        std::string(get_state_ids()[ix]).c_str()
                    );
            }
        }
    }
    if (has_algebraic_states())
        throw AmiException(
            "Adjoint pre-equilibration with reinitialization of non-constant "
            "states is not supported for DAE models."
        );
    if (nJ != 1)
        throw AmiException(
            "Adjoint pre-equilibration with reinitialization of non-constant "
            "states is not supported for nJ != 1."
        );
}

void Model::initialize_state(realtype t, AmiVector& x) {
    if (x0data_.empty()) {
        fx0(t, x);
    } else {
        std::vector<realtype> x0_solver(nx_solver, 0.0);
        ftotal_cl(
            state_.total_cl.data(), x0data_.data(),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data()
        );
        fx_solver(x0_solver.data(), x0data_.data());
        std::copy(x0_solver.cbegin(), x0_solver.cend(), x.data());
    }

    check_finite(x.get_vector(), ModelQuantity::x0, t);
}

void Model::initialize_splines() {
    splines_ = fcreate_splines(
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data()
    );
    derived_state_.spl_.resize(splines_.size(), 0.0);
    for (auto& spline : splines_) {
        spline.compute_coefficients();
    }
    spline_sensitivities_initialized_ = false;
}

void Model::update_splines() {
    if (splines_.empty())
        return;

    auto const sensitivities = spline_sensitivities_initialized_;
    initialize_splines();
    if (sensitivities)
        initialize_spline_sensitivities();
}

void Model::initialize_spline_sensitivities() {
    derived_state_.sspl_
        = SUNMatrixWrapper(splines_.size(), np(), derived_state_.sunctx_);
    int allnodes = 0;
    for (auto const& spline : splines_) {
        allnodes += spline.n_nodes();
    }

    std::vector<realtype> dspline_valuesdp(allnodes * nplist(), 0.0);
    std::vector<realtype> dspline_slopesdp(allnodes * nplist(), 0.0);
    std::vector<realtype> tmp_dvalues(allnodes, 0.0);
    std::vector<realtype> tmp_dslopes(allnodes, 0.0);
    for (int ip = 0; ip < nplist(); ip++) {
        std::ranges::fill(tmp_dvalues, 0.0);
        std::ranges::fill(tmp_dslopes, 0.0);
        fdspline_valuesdp(
            tmp_dvalues.data(), state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(), state_.sws.data(),
            plist(ip)
        );
        fdspline_slopesdp(
            tmp_dslopes.data(), state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(), state_.sws.data(),
            plist(ip)
        );
        /* NB dspline_valuesdp/dspline_slopesdp must be filled
         * using the following order for the indices
         * (from slower to faster): spline, node, parameter.
         * That is what the current spline implementation expects.
         */
        int k = 0;
        int offset = ip;
        for (auto const& spline : splines_) {
            for (int n = 0; n < spline.n_nodes(); n++) {
                dspline_valuesdp[offset] = tmp_dvalues[k];
                dspline_slopesdp[offset] = tmp_dslopes[k];
                offset += nplist();
                k += 1;
            }
        }
        assert(k == allnodes);
    }

    int spline_offset = 0;
    for (auto& spline : splines_) {
        spline.compute_coefficients_sensi(
            nplist(), spline_offset, dspline_valuesdp, dspline_slopesdp
        );
        spline_offset += spline.n_nodes() * nplist();
    }
    spline_sensitivities_initialized_ = true;
}

void Model::initialize_state_sensitivities(
    realtype t, AmiVectorArray& sx, AmiVector const& x
) {
    if (sx0data_.empty()) {
        fsx0(t, sx, x);
    } else {
        realtype* stcl = nullptr;
        std::vector<realtype> sx0_solver_slice(nx_solver, 0.0);
        for (int ip = 0; ip < nplist(); ip++) {
            if (ncl() > 0)
                stcl = &state_.stotal_cl.at(plist(ip) * ncl());
            fstotal_cl(
                stcl, &sx0data_.at(ip * nx_rdata), plist(ip),
                derived_state_.x_rdata_.data(),
                state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                state_.sws.data(), state_.total_cl.data()
            );
            fsx_solver(sx0_solver_slice.data(), &sx0data_.at(ip * nx_rdata));
            for (int ix = 0; ix < nx_solver; ix++) {
                sx.at(ix, ip) = sx0_solver_slice.at(ix);
            }
        }
    }
}

void Model::initialize_events(
    realtype t, AmiVector const& x, AmiVector const& dx,
    std::vector<int>& roots_found
) {
    // construct "old" Heaviside vector from initial values
    std::vector<realtype> h_old(ne, 1.0);
    for (int ie = 0; ie < ne; ie++) {
        if (events_.at(ie).get_initial_value() == false)
            h_old.at(ie) = 0.0;
    }

    reinit_events(t, x, dx, h_old, roots_found);
}

void Model::reinit_events(
    realtype t, AmiVector const& x, AmiVector const& dx,
    std::vector<realtype> const& h_old, std::vector<int>& roots_found
) {
    // Root functions may themselves depend on Heaviside variables, e.g., for
    // a piecewise expression occurring inside the condition of another
    // piecewise expression. In that case, a single pass would evaluate the
    // outer root function using stale Heaviside variables. Therefore, iterate
    // until `h` is consistent with the root function values.
    // Each iteration resolves at least one more level of the dependency
    // hierarchy, so `ne` iterations always suffice for acyclic dependencies.
    // The iteration count is bounded to avoid infinite loops in case of
    // (pathological) cyclic dependencies.
    std::vector<realtype> rootvals(ne, 0.0);
    for (int iter = 0; iter <= ne; ++iter) {
        froot(t, x, dx, rootvals);
        bool h_changed = false;
        for (int ie = 0; ie < ne; ie++) {
            realtype const h_new = rootvals.at(ie) < 0.0 ? 0.0 : 1.0;
            if (h_new != state_.h.at(ie)) {
                state_.h.at(ie) = h_new;
                h_changed = true;
            }
        }
        if (!h_changed) {
            break;
        }
    }

    h_old_ = h_old;
    std::ranges::fill(roots_found, 0);
    for (int ie = 0; ie < ne; ie++) {
        if (state_.h.at(ie) > 0.0 && h_old.at(ie) <= 0.0) {
            // only false->true triggers event
            roots_found.at(ie) = 1;
        }
    }

    // re-compute the roots that don't require root-finding
    reinit_explicit_roots(x);
}

void Model::reinit_explicit_roots(AmiVector const& x) {
    explicit_roots_.clear();

    // Evaluate event trigger timepoints.
    // This assumes that `fw` was called before, as the trigger timepoints
    // may depend on time-independent expressions.
    // That happens during model initialization or pre-equilibration.
    auto const exp_roots = fexplicit_roots(
        compute_x_pos(x), state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(),
        derived_state_.w_.data()
    );
    Expects(exp_roots.size() == gsl::narrow<size_t>(ne - ne_solver));

    // group events by timepoints
    for (decltype(exp_roots)::size_type iee = 0; iee < exp_roots.size();
         ++iee) {
        // index within all events / root functions (not just explicit ones)
        int const ie = ne_solver + gsl::narrow<int>(iee);
        auto const& cur_roots = exp_roots[iee];
        Expects(!cur_roots.empty());
        for (auto const& root : cur_roots) {
            if (!std::isfinite(root)) {
                // the event does not trigger at any finite time for the
                // current parameters and state, e.g., `time * k >= 1` for
                // `k = 0`
                if (std::isnan(root) && logger_) {
                    logger_->log(
                        LogSeverity::warning, "AMICI:NaN",
                        "The trigger time of event %s is NaN. The event will "
                        "not trigger.",
                        events_.at(ie).get_id().c_str()
                    );
                }
                continue;
            }
            auto it = explicit_roots_.find(root);
            if (it != explicit_roots_.end()) {
                it->second.push_back(ie);
            } else {
                explicit_roots_[root] = {ie};
            }
        }
    }
}

int Model::nplist() const { return gsl::narrow<int>(state_.plist.size()); }

int Model::np() const {
    return gsl::narrow<int>(static_cast<ModelDimensions const&>(*this).np);
}

int Model::nk() const {
    return gsl::narrow<int>(state_.fixed_parameters.size());
}

int Model::ncl() const { return nx_rdata - nx_solver; }

int Model::nx_reinit() const { return ModelDimensions::nx_reinit; }

double const* Model::k() const { return state_.fixed_parameters.data(); }

int Model::n_max_event() const { return nmaxevent_; }

void Model::set_n_max_event(int nmaxevent) { nmaxevent_ = nmaxevent; }

int Model::nt() const {
    return gsl::narrow<int>(simulation_parameters_.timepoints.size());
}

std::vector<ParameterScaling> const& Model::get_parameter_scale() const {
    return simulation_parameters_.pscale;
}

void Model::set_parameter_scale(ParameterScaling pscale) {
    simulation_parameters_.pscale.assign(
        simulation_parameters_.pscale.size(), pscale
    );
    scale_parameters(
        state_.unscaled_parameters, simulation_parameters_.pscale,
        simulation_parameters_.free_parameters
    );
    sx0data_.clear();
}

void Model::set_parameter_scale(
    std::vector<ParameterScaling> const& pscaleVec
) {
    if (pscaleVec.size() != simulation_parameters_.free_parameters.size())
        throw AmiException(
            "Dimension mismatch. Size of parameter scaling does "
            "not match number of model parameters."
        );
    simulation_parameters_.pscale = pscaleVec;
    scale_parameters(
        state_.unscaled_parameters, simulation_parameters_.pscale,
        simulation_parameters_.free_parameters
    );
    sx0data_.clear();
}

std::vector<realtype> const& Model::get_unscaled_parameters() const {
    return state_.unscaled_parameters;
}

std::vector<realtype> const& Model::get_free_parameters() const {
    return simulation_parameters_.free_parameters;
}

realtype Model::get_free_parameter_by_id(std::string const& par_id) const {
    if (!has_free_parameter_ids())
        throw AmiException(
            "Could not access parameters by id as they are not set"
        );
    return get_value_by_id(
        get_free_parameter_ids(), simulation_parameters_.free_parameters,
        par_id, "parameters", "id"
    );
}

realtype Model::get_free_parameter_by_name(std::string const& par_name) const {
    if (!has_free_parameter_names())
        throw AmiException(
            "Could not access parameters by name as they are not set"
        );
    return get_value_by_id(
        get_free_parameter_names(), simulation_parameters_.free_parameters,
        par_name, "parameters", "name"
    );
}

void Model::set_free_parameters(std::vector<realtype> const& p) {
    if (p.size() != (unsigned)np())
        throw AmiException(
            "Dimension mismatch. Size of parameters does not "
            "match number of model parameters."
        );
    simulation_parameters_.free_parameters = p;
    state_.unscaled_parameters.resize(
        simulation_parameters_.free_parameters.size()
    );
    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
}

void Model::set_free_parameter_by_id(
    std::map<std::string, realtype> const& p, bool const ignoreErrors
) {
    for (auto const& [parameter_id, value] : p) {
        try {
            set_free_parameter_by_id(parameter_id, value);
        } catch (AmiException const&) {
            if (!ignoreErrors)
                throw;
        }
    }
}

void Model::set_free_parameter_by_id(
    std::string const& par_id, realtype const value
) {
    if (!has_free_parameter_ids())
        throw AmiException(
            "Could not access parameters by id as they are not set"
        );

    set_value_by_id(
        get_free_parameter_ids(), simulation_parameters_.free_parameters, value,
        par_id, "parameter", "id"
    );
    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
}

int Model::set_free_parameters_by_id_regex(
    std::string const& par_id_regex, realtype const value
) {
    if (!has_free_parameter_ids())
        throw AmiException(
            "Could not access parameters by id as they are not set"
        );
    int n_found = set_value_by_id_regex(
        get_free_parameter_ids(), simulation_parameters_.free_parameters, value,
        par_id_regex, "parameter", "id"
    );
    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
    return n_found;
}

void Model::set_free_parameter_by_name(
    std::string const& par_name, realtype const value
) {
    if (!has_free_parameter_names())
        throw AmiException(
            "Could not access parameters by name as they are not set"
        );

    set_value_by_id(
        get_free_parameter_names(), simulation_parameters_.free_parameters,
        value, par_name, "parameter", "name"
    );
    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
}

void Model::set_free_parameter_by_name(
    std::map<std::string, realtype> const& p, bool ignoreErrors
) {
    for (auto const& [name, value] : p) {
        try {
            set_free_parameter_by_name(name, value);
        } catch (AmiException const&) {
            if (!ignoreErrors)
                throw;
        }
    }
}

int Model::set_free_parameters_by_name_regex(
    std::string const& par_name_regex, realtype value
) {
    if (!has_free_parameter_names())
        throw AmiException(
            "Could not access parameters by name as they are not set"
        );

    int n_found = set_value_by_id_regex(
        get_free_parameter_names(), simulation_parameters_.free_parameters,
        value, par_name_regex, "parameter", "name"
    );

    unscale_parameters(
        simulation_parameters_.free_parameters, simulation_parameters_.pscale,
        state_.unscaled_parameters
    );
    return n_found;
}

std::vector<realtype> const& Model::get_fixed_parameters() const {
    return state_.fixed_parameters;
}

realtype Model::get_fixed_parameter_by_id(std::string const& par_id) const {
    if (!has_fixed_parameter_ids())
        throw AmiException(
            "Could not access fixed parameters by id as they are not set"
        );

    return get_value_by_id(
        get_fixed_parameter_ids(), state_.fixed_parameters, par_id,
        "fixedParameters", "id"
    );
}

realtype Model::get_fixed_parameter_by_name(std::string const& par_name) const {
    if (!has_fixed_parameter_names())
        throw AmiException(
            "Could not access fixed parameters by name as they are not set"
        );

    return get_value_by_id(
        get_fixed_parameter_names(), state_.fixed_parameters, par_name,
        "fixedParameters", "name"
    );
}

void Model::set_fixed_parameters(std::vector<realtype> const& k) {
    if (k.size() != (unsigned)nk())
        throw AmiException(
            "Dimension mismatch. Size of fixedParameters does "
            "not match number of fixed model parameters."
        );
    if (k == state_.fixed_parameters)
        return;
    state_.fixed_parameters = k;
    update_splines();
}

void Model::set_fixed_parameter_by_id(
    std::string const& par_id, realtype value
) {
    if (!has_fixed_parameter_ids())
        throw AmiException(
            "Could not access fixed parameters by id as they are not set"
        );

    set_value_by_id(
        get_fixed_parameter_ids(), state_.fixed_parameters, value, par_id,
        "fixedParameters", "id"
    );
    update_splines();
}

int Model::set_fixed_parameters_by_id_regex(
    std::string const& par_id_regex, realtype value
) {
    if (!has_fixed_parameter_ids())
        throw AmiException(
            "Could not access fixed parameters by id as they are not set"
        );

    auto const n_changed = set_value_by_id_regex(
        get_fixed_parameter_ids(), state_.fixed_parameters, value, par_id_regex,
        "fixedParameters", "id"
    );
    update_splines();
    return n_changed;
}

void Model::set_fixed_parameter_by_name(
    std::string const& par_name, realtype value
) {
    if (!has_fixed_parameter_names())
        throw AmiException(
            "Could not access fixed parameters by name as they are not set"
        );

    set_value_by_id(
        get_fixed_parameter_names(), state_.fixed_parameters, value, par_name,
        "fixedParameters", "name"
    );
    update_splines();
}

int Model::set_fixed_parameters_by_name_regex(
    std::string const& par_name_regex, realtype value
) {
    if (!has_fixed_parameter_names())
        throw AmiException(
            "Could not access fixed parameters by name as they are not set"
        );

    auto const n_changed = set_value_by_id_regex(
        get_fixed_parameter_ids(), state_.fixed_parameters, value,
        par_name_regex, "fixedParameters", "name"
    );
    update_splines();
    return n_changed;
}

std::string Model::get_name() const { return ""; }

bool Model::has_free_parameter_names() const {
    return np() == 0 || !get_free_parameter_names().empty();
}

std::span<std::string_view const> Model::get_free_parameter_names() const {
    return {};
}

bool Model::has_state_names() const {
    return nx_rdata == 0 || !get_state_names().empty();
}

std::span<std::string_view const> Model::get_state_names() const { return {}; }

std::span<std::string_view const> Model::get_state_names_solver() const {
    return {};
}

bool Model::has_fixed_parameter_names() const {
    return nk() == 0 || !get_fixed_parameter_names().empty();
}

std::span<std::string_view const> Model::get_fixed_parameter_names() const {
    return {};
}

bool Model::has_observable_names() const {
    return ny == 0 || !get_observable_names().empty();
}

std::span<std::string_view const> Model::get_observable_names() const {
    return {};
}

bool Model::has_expression_names() const {
    return ny == 0 || !get_expression_names().empty();
}

std::span<std::string_view const> Model::get_expression_names() const {
    return {};
}

bool Model::has_free_parameter_ids() const {
    return np() == 0 || !get_free_parameter_ids().empty();
}

std::span<std::string_view const> Model::get_free_parameter_ids() const {
    return {};
}

bool Model::has_state_ids() const {
    return nx_rdata == 0 || !get_state_ids().empty();
}

std::span<std::string_view const> Model::get_state_ids() const { return {}; }

std::span<std::string_view const> Model::get_state_ids_solver() const {
    return {};
}

bool Model::has_fixed_parameter_ids() const {
    return nk() == 0 || !get_fixed_parameter_ids().empty();
}

std::span<std::string_view const> Model::get_fixed_parameter_ids() const {
    return {};
}

bool Model::has_observable_ids() const {
    return ny == 0 || !get_observable_ids().empty();
}

std::span<std::string_view const> Model::get_observable_ids() const {
    return {};
}

bool Model::has_expression_ids() const {
    return ny == 0 || !get_expression_ids().empty();
}

std::span<std::string_view const> Model::get_expression_ids() const {
    return {};
}

NoiseDistribution Model::get_noise_distribution(int /*iy*/) const {
    return NoiseDistribution::normal;
}

NoiseDistribution Model::get_event_noise_distribution(int /*iz*/) const {
    return NoiseDistribution::normal;
}

bool Model::is_quadratic_llh(ExpData const* edata) const {
    if (!edata) {
        for (int iy = 0; iy < nytrue; ++iy) {
            if (!has_quadratic_residual_llh(get_noise_distribution(iy)))
                return false;
        }
        return true;
    }

    // Dimensions of edata are not validated here. Out-of-range indices are
    // ignored, as for mismatching data elsewhere.

    // res, sres, FIM, and chi2 do not include event data
    for (int ie = 0; ie < std::min(nmaxevent_, edata->nmaxevent()); ++ie) {
        for (int iz = 0; iz < std::min(nztrue, edata->nztrue()); ++iz) {
            if (edata->is_set_event_measurement(ie, iz))
                return false;
        }
    }

    for (int iy = 0; iy < std::min(nytrue, edata->nytrue()); ++iy) {
        if (has_quadratic_residual_llh(get_noise_distribution(iy)))
            continue;
        for (int it = 0; it < edata->nt(); ++it) {
            if (edata->is_set_measurement(it, iy))
                return false;
        }
    }
    return true;
}

bool Model::has_quadratic_llh() const { return is_quadratic_llh(nullptr); }

std::vector<realtype> const& Model::get_timepoints() const {
    return simulation_parameters_.timepoints;
}

double Model::get_timepoint(int const it) const {
    return simulation_parameters_.timepoints.at(it);
}

void Model::set_timepoints(std::vector<realtype> const& ts) {
    if (!std::ranges::is_sorted(ts))
        throw AmiException(
            "Encountered non-monotonic timepoints, please order"
            " timepoints such that they are monotonically"
            " increasing!"
        );
    simulation_parameters_.timepoints = ts;
}

double Model::t0() const { return simulation_parameters_.t_start; }

void Model::set_t0(double t0) { simulation_parameters_.t_start = t0; }

double Model::t0_preeq() const { return simulation_parameters_.t_start_preeq; }

void Model::set_t0_preeq(double t0_preeq) {
    simulation_parameters_.t_start_preeq = t0_preeq;
}

std::vector<bool> const& Model::get_state_is_non_negative() const {
    return state_is_non_negative_;
}

void Model::set_state_is_non_negative(std::vector<bool> const& nonNegative) {
    auto any_state_non_negative
        = std::ranges::any_of(nonNegative, [](bool x) { return x; });
    if (nx_solver != nx_rdata) {
        if (any_state_non_negative)
            throw AmiException(
                "Non-negative states are not supported with"
                " conservation laws enabled."
            );
        // nothing to do, as `state_is_non_negative_` will always be all-false
        // in case of conservation laws
        return;
    }
    if (nonNegative.size() != gsl::narrow<unsigned long>(nx_rdata)) {
        throw AmiException(
            "Dimension of input stateIsNonNegative (%u) does "
            "not agree with number of state variables (%d)",
            nonNegative.size(), nx_rdata
        );
    }
    state_is_non_negative_ = nonNegative;
    any_state_non_negative_ = any_state_non_negative;
}

void Model::set_all_states_non_negative() {
    set_state_is_non_negative(std::vector<bool>(nx_solver, true));
}

std::vector<int> const& Model::get_parameter_list() const {
    return state_.plist;
}

int Model::plist(int pos) const { return state_.plist.at(pos); }

void Model::set_parameter_list(std::vector<int> const& plist) {
    int np = this->np(); // cannot capture 'this' in lambda expression
    if (std::ranges::any_of(plist, [&np](int idx) {
            return idx < 0 || idx >= np;
        })) {
        throw AmiException("Indices in plist must be in [0..np]");
    }
    std::vector<bool> selected(np, false);
    for (auto const idx : plist) {
        if (selected[idx])
            throw AmiException(
                "Indices in plist must be unique, but %i occurs more than "
                "once",
                idx
            );
        selected[idx] = true;
    }
    state_.plist = plist;

    initialize_vectors();
}

std::vector<realtype> Model::get_initial_state(realtype t0) {
    if (!x0data_.empty()) {
        return x0data_;
    }

    /* Initial states have not been set explicitly on this instance, so we
     * compute it, but don't save it, as this would have to be invalidated upon
     * changing parameters etc.
     */
    // static expressions for the current parameters, which may differ from
    // those in the model state
    std::vector<realtype> ws;
    fws(t0, ws);
    std::vector<realtype> x0(nx_rdata, 0.0);
    fx0(x0.data(), t0, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), ws.data());
    return x0;
}

void Model::set_initial_state(std::vector<realtype> const& x0) {
    if (x0.size() != (unsigned)nx_rdata && !x0.empty())
        throw AmiException(
            "Dimension mismatch. Size of x0 does not match "
            "number of model states."
        );

    if (x0.empty()) {
        x0data_.clear();
        return;
    }

    x0data_ = x0;
}

bool Model::has_custom_initial_state() const { return !x0data_.empty(); }

std::vector<realtype> Model::get_initial_state_sensitivities(realtype t0) {
    if (!sx0data_.empty()) {
        return sx0data_;
    }

    /* Initial state sensitivities have not been set explicitly on this
     * instance, so we compute it, but don't save it, as this would have to be
     * invalidated upon changing parameters etc.
     */
    std::vector<realtype> sx0(nx_rdata * nplist(), 0.0);
    auto x0 = get_initial_state(t0);
    std::vector<realtype> ws;
    std::vector<realtype> sws;
    fws(t0, ws);
    fsws(t0, ws, sws);
    for (int ip = 0; ip < nplist(); ip++) {
        fsx0(
            &sx0.at(ip * nx_rdata), t0, x0.data(),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            ws.data(), sws.data(), plist(ip)
        );
    }
    return sx0;
}

void Model::set_initial_state_sensitivities(std::vector<realtype> const& sx0) {
    if (sx0.size() != (unsigned)nx_rdata * nplist() && !sx0.empty())
        throw AmiException(
            "Dimension mismatch. Size of sx0 does not match "
            "number of model states * number of parameter "
            "selected for sensitivities."
        );

    if (sx0.empty()) {
        sx0data_.clear();
        return;
    }

    realtype chainrulefactor = 1.0;
    std::vector<realtype> sx0_rdata(nx_rdata * nplist(), 0.0);
    for (int ip = 0; ip < nplist(); ip++) {

        // revert chainrule
        switch (simulation_parameters_.pscale.at(plist(ip))) {
        case ParameterScaling::log10:
            chainrulefactor
                = state_.unscaled_parameters.at(plist(ip)) * log(10);
            break;
        case ParameterScaling::ln:
            chainrulefactor = state_.unscaled_parameters.at(plist(ip));
            break;
        case ParameterScaling::none:
            chainrulefactor = 1.0;
            break;
        }

        for (int ix = 0; ix < nx_rdata; ++ix) {
            sx0_rdata.at(ip * nx_rdata + ix)
                = sx0.at(ip * nx_rdata + ix) / chainrulefactor;
        }
    }
    set_unscaled_initial_state_sensitivities(sx0_rdata);
}

bool Model::has_custom_initial_state_sensitivities() const {
    return !sx0data_.empty();
}

void Model::set_unscaled_initial_state_sensitivities(
    std::vector<realtype> const& sx0
) {
    if (sx0.size() != (unsigned)nx_rdata * nplist() && !sx0.empty())
        throw AmiException(
            "Dimension mismatch. Size of sx0 does not match "
            "number of model states * number of parameter "
            "selected for sensitivities."
        );

    if (sx0.empty()) {
        sx0data_.clear();
        return;
    }

    sx0data_ = sx0;
}

void Model::set_steady_state_computation_mode(
    SteadyStateComputationMode const mode
) {
    if (mode != SteadyStateComputationMode::integrationOnly && ne && logger_) {
        logger_->log(
            LogSeverity::warning, "WARNING",
            "Non-initial events will not be handled if Newton's method is used "
            "for steady state computation."
        );
    }
    steadystate_computation_mode_ = mode;
}

SteadyStateComputationMode Model::get_steady_state_computation_mode() const {
    return steadystate_computation_mode_;
}

void Model::set_steady_state_sensitivity_mode(
    SteadyStateSensitivityMode const mode
) {
    steadystate_sensitivity_mode_ = mode;
}

SteadyStateSensitivityMode Model::get_steady_state_sensitivity_mode() const {
    return steadystate_sensitivity_mode_;
}

void Model::set_reinitialize_fixed_parameter_initial_states(bool flag) {
    if (flag && !is_fixed_parameter_state_reinitialization_allowed())
        throw AmiException(
            "State reinitialization cannot be enabled for this model "
            "as this feature was disabled at compile time. Most likely,"
            " this was because some initial states depending on "
            "fixedParameters also depended on parameters."
        );
    simulation_parameters_.reinitialize_fixed_parameter_initial_states = flag;

    if (flag) {
        simulation_parameters_
            .reinitialize_all_fixed_parameter_dependent_initial_states_for_simulation(
                nx_rdata
            );
    } else {
        simulation_parameters_.reinitialization_state_idxs_sim.clear();
    }
}

bool Model::get_reinitialize_fixed_parameter_initial_states() const {
    return simulation_parameters_.reinitialize_fixed_parameter_initial_states
           || !simulation_parameters_.reinitialization_state_idxs_sim.empty();
}

void Model::require_sensitivities_for_all_parameters() {
    state_.plist.resize(np());
    std::iota(state_.plist.begin(), state_.plist.end(), 0);
    initialize_vectors();
}

void Model::get_expression(
    gsl::span<realtype> w, realtype const t, AmiVector const& x
) {
    fw(t, compute_x_pos(x), false);
    write_slice(derived_state_.w_, w.subspan(0, nw));
    write_slice(state_.ws, w.subspan(nw));
}

void Model::get_observable(
    gsl::span<realtype> y, realtype const t, AmiVector const& x
) {
    fy(t, x);
    write_slice(derived_state_.y_, y);
}

ObservableScaling Model::get_observable_scaling(int iy) const {
    return to_observable_scaling(get_noise_distribution(iy));
}

void Model::get_observable_sensitivity(
    gsl::span<realtype> sy, realtype const t, AmiVector const& x,
    AmiVectorArray const& sx
) {
    if (!ny)
        return;

    fdydx(t, x, derived_state_.all_observables_);
    fdydp(t, x, derived_state_.all_observables_);

    derived_state_.sx_.resize(nx_solver * nplist());
    sx.flatten_to_vector(derived_state_.sx_);
    set_nan_to_zero(derived_state_.sx_);
    set_nan_to_zero(gsl::make_span(derived_state_.dydx_.get()));

    // sy = dydx * sx + dydp
    std::ranges::fill(sy, 0.0);
    for (int ip = 0; ip < nplist(); ++ip) {
        derived_state_.dydx_.multiply(
            column(sy, ip, ny), column(derived_state_.sx_, ip, nx_solver)
        );
    }
    derived_state_.dydp_.add_to_dense(sy, plist_index());

    if (always_check_finite_)
        check_finite(sy, ModelQuantity::sy, nplist());
}

void Model::get_observable_sigma(
    gsl::span<realtype> sigmay, int const it, ExpData const* edata
) {
    fsigmay(it, edata);
    write_slice(derived_state_.sigmay_, sigmay);
}

void Model::get_observable_sigma_sensitivity(
    gsl::span<realtype> ssigmay, gsl::span<realtype const> sy, int const it,
    ExpData const* edata
) {
    fdsigmaydp(it, edata, derived_state_.all_observables_);
    std::ranges::fill(ssigmay, 0.0);
    derived_state_.dsigmaydp_.add_to_dense(ssigmay, plist_index());

    // ssigmay = dsigmaydy*(dydx_solver*sx+dydp)+dsigmaydp
    //         = dsigmaydy*sy+dsigmaydp

    fdsigmaydy(it, edata);

    // ssigmay = dsigmaydp + dsigmaydy * sy
    derived_state_.sy_.assign(sy.begin(), sy.end());
    set_nan_to_zero(derived_state_.sy_);
    for (int ip = 0; ip < nplist(); ++ip) {
        derived_state_.dsigmaydy_.multiply(
            column(ssigmay, ip, ny), column(derived_state_.sy_, ip, ny)
        );
    }

    if (always_check_finite_)
        check_finite(ssigmay, ModelQuantity::ssigmay, nplist());
}

void Model::add_observable_objective(
    realtype& Jy, int const it, AmiVector const& x, ExpData const& edata
) {
    fy(edata.get_timepoint(it), x);
    fsigmay(it, &edata);

    std::vector<realtype> nllh(nJ, 0.0);
    auto const my = measurements_at(it, edata);
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        std::ranges::fill(nllh, 0.0);
        fJy(nllh.data(), iyt, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(),
            derived_state_.y_.data(), derived_state_.sigmay_.data(), my);
        Jy -= nllh.at(0);
    });
}

void Model::add_observable_objective_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const it,
    AmiVector const& x, AmiVectorArray const& sx, ExpData const& edata
) {

    if (!ny)
        return;

    fdJydx(it, x, edata);
    fdJydp(it, x, edata);
    // Compute dJydx*sx for current 'it'
    // dJydx        rdata->nt x nJ        x nx_solver
    // sx           rdata->nt x nx_solver x nplist()
    derived_state_.sx_.resize(nx_solver * nplist());
    sx.flatten_to_vector(derived_state_.sx_);

    // C := alpha*op(A)*op(B) + beta*C,
    set_nan_to_zero(derived_state_.dJydx_);
    set_nan_to_zero(derived_state_.sx_);
    amici_dgemm(
        BLASLayout::colMajor, BLASTranspose::noTrans, BLASTranspose::noTrans,
        nJ, nplist(), nx_solver, 1.0, derived_state_.dJydx_.data(), nJ,
        derived_state_.sx_.data(), nx_solver, 1.0, derived_state_.dJydp_.data(),
        nJ
    );

    write_llh_sensitivity_slice(derived_state_.dJydp_, sllh, s2llh);
}

void Model::add_partial_observable_objective_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const it,
    AmiVector const& x, ExpData const& edata
) {
    if (!ny)
        return;

    fdJydp(it, x, edata);
    if (has_algebraic_states()) {
        // DAEs: measurements of algebraic states depend on the parameters
        // via the algebraic equations
        fdJydx(it, x, edata);
        project_algebraic_objective_derivatives(
            get_timepoint(it), x, derived_state_.dJydx_, derived_state_.dJydp_
        );
    }

    write_llh_sensitivity_slice(derived_state_.dJydp_, sllh, s2llh);
}

void Model::get_adjoint_state_observable_update(
    gsl::span<realtype> dJydx, int const it, AmiVector const& x,
    ExpData const& edata
) {
    fdJydx(it, x, edata);
    project_algebraic_objective_derivatives(
        get_timepoint(it), x, derived_state_.dJydx_, {}
    );
    write_slice(derived_state_.dJydx_, dJydx);
}

void Model::get_event(
    gsl::span<realtype> z, int const ie, realtype const t, AmiVector const& x
) {
    fz(ie, t, x);
    write_slice_event(derived_state_.z_, z, ie);
}

void Model::get_event_sensitivity(
    gsl::span<realtype> sz, int const ie, realtype const t, AmiVector const& x,
    AmiVectorArray const& sx, AmiVector const& dx,
    std::vector<realtype> const& stau
) {
    if (!nz)
        return;

    fdzdp(ie, t, x);
    // also computes dzdx
    fdzdt(ie, t, x, dx);

    // event-time dependence: dzdp -= dzdt * stau
    Expects(gsl::narrow<int>(stau.size()) == nplist());
    for (int ip = 0; ip < nplist(); ++ip)
        for (int iz = 0; iz < nz; ++iz)
            derived_state_.dzdp_[iz + ip * nz]
                -= derived_state_.dzdt_[iz] * stau[ip];

    derived_state_.sx_.resize(nx_solver * nplist());
    sx.flatten_to_vector(derived_state_.sx_);

    // compute sz = 1.0*dzdx*sx + 1.0*dzdp
    // dzdx A[nz,nx_solver] * sx B[nx_solver,nplist] = sz C[nz,nplist]
    //        M  K                 K  N                     M  N
    //        lda                  ldb                      ldc
    set_nan_to_zero(derived_state_.dzdx_);
    set_nan_to_zero(derived_state_.sx_);
    amici_dgemm(
        BLASLayout::colMajor, BLASTranspose::noTrans, BLASTranspose::noTrans,
        nz, nplist(), nx_solver, 1.0, derived_state_.dzdx_.data(), nz,
        derived_state_.sx_.data(), nx_solver, 1.0, derived_state_.dzdp_.data(),
        nz
    );

    add_slice(derived_state_.dzdp_, sz);

    if (always_check_finite_)
        check_finite(sz, ModelQuantity::sz, nplist());
}

void Model::get_event_regularization(
    gsl::span<realtype> rz, int const ie, realtype const t, AmiVector const& x
) {
    frz(ie, t, x);
    write_slice_event(derived_state_.rz_, rz, ie);
}

void Model::get_event_regularization_sensitivity(
    gsl::span<realtype> srz, int const ie, realtype const t, AmiVector const& x,
    AmiVectorArray const& sx
) {

    if (!nz)
        return;

    fdrzdx(ie, t, x);
    fdrzdp(ie, t, x);

    derived_state_.sx_.resize(nx_solver * nplist());
    sx.flatten_to_vector(derived_state_.sx_);

    // compute srz = 1.0*drzdx*sx + 1.0*drzdp
    // drzdx A[nz,nx_solver] * sx B[nx_solver,nplist] = srz C[nz,nplist]
    //         M  K                 K  N                      M  N
    //         lda                  ldb                       ldc
    set_nan_to_zero(derived_state_.drzdx_);
    set_nan_to_zero(derived_state_.sx_);
    amici_dgemm(
        BLASLayout::colMajor, BLASTranspose::noTrans, BLASTranspose::noTrans,
        nz, nplist(), nx_solver, 1.0, derived_state_.drzdx_.data(), nz,
        derived_state_.sx_.data(), nx_solver, 1.0, derived_state_.drzdp_.data(),
        nz
    );

    add_slice(derived_state_.drzdp_, srz);

    if (always_check_finite_)
        check_finite(srz, ModelQuantity::srz, nplist());
}

void Model::get_event_sigma(
    gsl::span<realtype> sigmaz, int const ie, int const nroots,
    realtype const t, ExpData const* edata
) {
    fsigmaz(ie, nroots, t, edata);
    write_slice_event(derived_state_.sigmaz_, sigmaz, ie);
}

void Model::get_event_sigma_sensitivity(
    gsl::span<realtype> ssigmaz, int const ie, int const nroots,
    realtype const t, ExpData const* edata
) {
    fdsigmazdp(ie, nroots, t, edata);
    write_sensitivity_slice_event(derived_state_.dsigmazdp_, ssigmaz, ie);
}

void Model::add_event_objective(
    realtype& Jz, int const ie, int const nroots, realtype const t,
    AmiVector const& x, ExpData const& edata
) {
    fz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    std::vector<realtype> nllh(nJ, 0.0);
    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (z2event_.at(iztrue) == ie
            && edata.is_set_event_measurement(nroots, iztrue)) {
            std::ranges::fill(nllh, 0.0);
            fJz(nllh.data(), iztrue, state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.z_.data(), derived_state_.sigmaz_.data(),
                edata.get_event_measurements_ptr(nroots));
            Jz -= nllh.at(0);
        }
    }
}

void Model::add_event_objective_regularization(
    realtype& Jrz, int const ie, int const nroots, realtype const t,
    AmiVector const& x, ExpData const& edata
) {
    frz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    std::vector<realtype> nllh(nJ, 0.0);
    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (z2event_.at(iztrue) == ie
            && edata.is_set_event_measurement(nroots, iztrue)) {
            std::ranges::fill(nllh, 0.0);
            fJrz(
                nllh.data(), iztrue, state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.rz_.data(), derived_state_.sigmaz_.data()
            );
            Jrz -= nllh.at(0);
        }
    }
}

void Model::add_event_objective_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const ie,
    int const nroots, realtype const t, AmiVector const& x,
    AmiVectorArray const& sx, AmiVector const& dx,
    std::vector<realtype> const& stau, ExpData const& edata
) {

    if (!nz)
        return;

    fdJzdx(ie, nroots, t, x, edata);
    fdJzdp(ie, nroots, t, x, edata);
    fdJzdt(ie, nroots, t, x, dx, edata);

    // event-time dependence: dJzdp -= dJzdt * stau
    Expects(gsl::narrow<int>(stau.size()) == nplist());
    for (int ip = 0; ip < nplist(); ++ip)
        for (int iJ = 0; iJ < nJ; ++iJ)
            derived_state_.dJzdp_[iJ + ip * nJ]
                -= derived_state_.dJzdt_[iJ] * stau[ip];

    write_event_objective_sensitivity(sx, sllh, s2llh);
}

void Model::write_event_objective_sensitivity(
    AmiVectorArray const& sx, std::vector<realtype>& sllh,
    std::vector<realtype>& s2llh
) {
    // dJzdp         nJ x nplist()
    // dJzdx         nJ x nx_solver
    // sx            nx_solver x nplist()
    sx.flatten_to_vector(derived_state_.sx_);
    set_nan_to_zero(derived_state_.dJzdx_);
    set_nan_to_zero(derived_state_.sx_);
    amici_dgemm(
        BLASLayout::colMajor, BLASTranspose::noTrans, BLASTranspose::noTrans,
        nJ, nplist(), nx_solver, 1.0, derived_state_.dJzdx_.data(), nJ,
        derived_state_.sx_.data(), nx_solver, 1.0, derived_state_.dJzdp_.data(),
        nJ
    );
    write_llh_sensitivity_slice(derived_state_.dJzdp_, sllh, s2llh);
}

void Model::add_event_objective_regularization_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const ie,
    int const nroots, realtype const t, AmiVector const& x,
    AmiVectorArray const& sx, ExpData const& edata
) {
    if (!nz)
        return;

    fdJrzdx(ie, nroots, t, x, edata);
    fdJrzdp(ie, nroots, t, x, edata);
    write_event_objective_sensitivity(sx, sllh, s2llh);
}

void Model::get_adjoint_state_event_update(
    gsl::span<realtype> dJzdx, gsl::span<realtype> dJzdt, int const ie,
    int const nroots, realtype const t, AmiVector const& x, AmiVector const& dx,
    ExpData const& edata
) {
    fdJzdx(ie, nroots, t, x, edata);
    project_algebraic_objective_derivatives(t, x, derived_state_.dJzdx_, {});
    write_slice(derived_state_.dJzdx_, dJzdx);
    fdJzdt(ie, nroots, t, x, dx, edata);
    write_slice(derived_state_.dJzdt_, dJzdt);
}

void Model::add_adjoint_state_event_regularization_update(
    gsl::span<realtype> dJrzdx, int const ie, int const nroots,
    realtype const t, AmiVector const& x, ExpData const& edata
) {
    if (!nz)
        return;

    check_buffer_size(dJrzdx, nJ * nx_solver);
    fdJrzdx(ie, nroots, t, x, edata);
    project_algebraic_objective_derivatives(t, x, derived_state_.dJzdx_, {});
    for (int i = 0; i < nJ * nx_solver; ++i)
        dJrzdx[i] += derived_state_.dJzdx_[i];
}

void Model::add_partial_event_objective_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const ie,
    int const nroots, realtype const t, AmiVector const& x, ExpData const& edata
) {
    if (!nz)
        return;

    fdJzdp(ie, nroots, t, x, edata);
    if (has_algebraic_states()) {
        // DAEs: event outputs of algebraic states depend on the parameters
        // via the algebraic equations
        fdJzdx(ie, nroots, t, x, edata);
        project_algebraic_objective_derivatives(
            t, x, derived_state_.dJzdx_, derived_state_.dJzdp_
        );
    }

    write_llh_sensitivity_slice(derived_state_.dJzdp_, sllh, s2llh);
}

void Model::add_partial_event_objective_regularization_sensitivity(
    std::vector<realtype>& sllh, std::vector<realtype>& s2llh, int const ie,
    int const nroots, realtype const t, AmiVector const& x, ExpData const& edata
) {
    if (!nz)
        return;

    fdJrzdp(ie, nroots, t, x, edata);
    if (has_algebraic_states()) {
        // DAEs: root function values of algebraic states depend on the
        // parameters via the algebraic equations
        fdJrzdx(ie, nroots, t, x, edata);
        project_algebraic_objective_derivatives(
            t, x, derived_state_.dJzdx_, derived_state_.dJzdp_
        );
    }

    write_llh_sensitivity_slice(derived_state_.dJzdp_, sllh, s2llh);
}

void Model::get_event_time_sensitivity(
    std::vector<realtype>& stau, realtype const t, int const ie,
    AmiVector const& x, AmiVectorArray const& sx, AmiVector const& dx
) {

    std::ranges::fill(stau, 0.0);

    for (int ip = 0; ip < nplist(); ip++) {
        fstau(
            &stau.at(ip), t, compute_x_pos(x),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), state_.h.data(),
            derived_state_.w_.data(), dx.data(), state_.total_cl.data(),
            state_.stotal_cl.data(), sx.data(ip), plist(ip), ie
        );
    }
}

void Model::fdrootdt_total_or_nan(
    realtype const t, AmiVector const& x, AmiVector const& dx,
    std::vector<realtype>& drootdt
) {
    auto const* x_pos = compute_x_pos(x);
    fw(t, x_pos, false);
    drootdt.assign(ne, 0.0);
    fdrootdt_total_or_nan(
        drootdt.data(), t, x_pos, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
        derived_state_.w_.data(), dx.data(), state_.total_cl.data(),
        derived_state_.spl_.data()
    );
}

void Model::fdrootdx(
    realtype const t, AmiVector const& x, AmiVector const& dx,
    std::vector<realtype>& drootdx
) {
    auto const* x_pos = compute_x_pos(x);
    fw(t, x_pos, false);
    drootdx.assign(ne * nx_solver, 0.0);
    fdrootdx(
        drootdx.data(), t, x_pos, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
        derived_state_.w_.data(), dx.data(), state_.total_cl.data(),
        derived_state_.spl_.data()
    );
}

void Model::fdxdt(
    realtype const t, AmiVector const& x, AmiVector const& dx, AmiVector& dxdt
) {
    fxdot(t, x, dx, dxdt);
}

void Model::add_state_event_update(
    AmiVector& x, int const ie, realtype const t, AmiVector const& xdot,
    AmiVector const& xdot_eval, AmiVector const& x_eval, ModelState const& state
) {

    derived_state_.deltax_.assign(nx_solver, 0.0);

    std::copy_n(compute_x_pos(x), nx_solver, x.data());

    // compute update
    fdeltax(
        derived_state_.deltax_.data(), t, x.data(),
        state.unscaled_parameters.data(), state.fixed_parameters.data(),
        state.ws.data(), state.h.data(), state.total_cl.data(), ie, xdot.data(),
        xdot_eval.data(), x_eval.data()
    );

    if (always_check_finite_) {
        check_finite(derived_state_.deltax_, ModelQuantity::deltax, t);
    }

    // update
    amici_daxpy(nx_solver, 1.0, derived_state_.deltax_.data(), 1, x.data(), 1);
}

void Model::add_state_sensitivity_event_update(
    AmiVectorArray& sx, int const ie, realtype const t, AmiVector const& x,
    AmiVector const& x_eval, AmiVector const& xdot, AmiVector const& xdot_eval,
    AmiVector const& xdot_pre, AmiVectorArray const& sx_eval,
    std::vector<realtype> const& stau, std::vector<realtype> const& h_assign
) {
    fspl(t);
    // evaluated for other Heaviside variables, not cached (see `fw`)
    derived_state_.w_inputs_.valid = false;
    fw(derived_state_.w_.data(), t, x_eval.data(),
       state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
       state_.ws.data(), h_assign.data(), state_.total_cl.data(),
       derived_state_.spl_.data(), false);
    if (always_check_finite_) {
        check_finite(derived_state_.w_, ModelQuantity::w, t);
    }

    for (int ip = 0; ip < nplist(); ip++) {

        derived_state_.deltasx_.assign(nx_solver, 0.0);

        // compute update
        fdeltasx(
            derived_state_.deltasx_.data(), t, x.data(),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), h_assign.data(),
            derived_state_.w_.data(), plist(ip), ie, xdot.data(),
            xdot_eval.data(), xdot_pre.data(), sx.data(ip), sx_eval.data(ip),
            &stau.at(ip), state_.total_cl.data(), state_.stotal_cl.data(),
            x_eval.data()
        );
        if (always_check_finite_) {
            check_finite(
                derived_state_.deltasx_, ModelQuantity::deltasx, nplist()
            );
        }

        amici_daxpy(
            nx_solver, 1.0, derived_state_.deltasx_.data(), 1, sx.data(ip), 1
        );
    }
}

void Model::add_adjoint_event_update(
    AmiVector& xB, AmiVector& xQB, AmiVector& xB_at_trigger,
    std::vector<realtype>& stauB, int const ie, realtype const t,
    AmiVector const& x, AmiVector const& xdot, AmiVector const& xdot_eval,
    AmiVector const& xdot_pre, AmiVector const& x_eval,
    std::vector<realtype> const& h_assign, AmiVector const& dx,
    std::vector<realtype> const& h_eval
) {
    auto const* x_pos = compute_x_pos(x);

    // The post-event algebraic states and their sensitivities are determined
    // by the post-event differential states, so only the differential
    // components of the adjoint state are propagated through the event.
    // `xB` is only updated at the end.
    std::optional<AmiVector> xB_diff_buffer;
    if (has_algebraic_states()) {
        xB_diff_buffer.emplace(xB);
        auto const& id = get_id_list();
        for (int ix = 0; ix < nxtrue_solver; ++ix)
            if (id[ix] == 0.0)
                for (int iJ = 0; iJ < nJ; ++iJ)
                    (*xB_diff_buffer)[ix + iJ * nxtrue_solver] = 0.0;
    }
    AmiVector const& xB_diff = xB_diff_buffer ? *xB_diff_buffer : xB;

    // all updates use the adjoint state after the event, and the Heaviside
    // variables with which the event assignments were evaluated
    for (int ip = 0; ip < nplist(); ip++) {
        derived_state_.deltaqB_.assign(nJ, 0.0);
        fdeltaqB(
            derived_state_.deltaqB_.data(), t, x_pos,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), h_assign.data(), dx.data(),
            state_.total_cl.data(), state_.stotal_cl.data(), plist(ip), ie,
            x_eval.data(), xB_diff.data()
        );
        if (always_check_finite_) {
            check_finite(derived_state_.deltaqB_, ModelQuantity::deltaqB, t);
        }
        for (int iJ = 0; iJ < nJ; ++iJ)
            xQB.at(ip * nJ + iJ) += derived_state_.deltaqB_.at(iJ);
    }

    std::vector<realtype> stauB_ie(nJ, 0.0);
    fstauB(
        stauB_ie.data(), t, x_pos, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), h_assign.data(),
        dx.data(), ie, xdot.data(), xdot_eval.data(), xdot_pre.data(),
        x_eval.data(), xB_diff.data(), state_.total_cl.data()
    );
    if (always_check_finite_) {
        check_finite(stauB_ie, ModelQuantity::stauB, t);
    }
    for (int iJ = 0; iJ < nJ; ++iJ)
        stauB.at(iJ) += stauB_ie.at(iJ);

    // only non-zero for events using values from the trigger time
    if (get_event(ie).uses_values_from_trigger_time()) {
        derived_state_.deltaxB_.assign(nxtrue_solver * nJ, 0.0);
        fdeltaxB_at_trigger(
            derived_state_.deltaxB_.data(), t, x_pos,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), h_assign.data(), dx.data(), ie, x_eval.data(),
            xB_diff.data(), state_.total_cl.data()
        );
        if (always_check_finite_) {
            check_finite(
                derived_state_.deltaxB_, ModelQuantity::deltaxB_at_trigger, t
            );
        }
        project_algebraic_adjoint_event_update(
            t, x_eval, h_eval, derived_state_.deltaxB_, xQB
        );
        for (int i = 0; i < nxtrue_solver * nJ; ++i)
            xB_at_trigger.at(i) += derived_state_.deltaxB_.at(i);
    }

    derived_state_.deltaxB_.assign(nxtrue_solver * nJ, 0.0);
    fdeltaxB(
        derived_state_.deltaxB_.data(), t, x_pos,
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), h_assign.data(), dx.data(), ie, x_eval.data(),
        xB_diff.data(), state_.total_cl.data()
    );
    if (always_check_finite_) {
        check_finite(derived_state_.deltaxB_, ModelQuantity::deltaxB, t);
    }
    project_algebraic_adjoint_event_update(
        t, x_eval, h_eval, derived_state_.deltaxB_, xQB
    );
    for (int i = 0; i < nxtrue_solver * nJ; ++i)
        xB.at(i) += derived_state_.deltaxB_.at(i);
}

void Model::add_adjoint_event_time_update(
    AmiVector& xB, AmiVector& xQB, std::vector<realtype> const& stauB,
    int const ie, realtype const t, AmiVector const& x, AmiVector const& dx
) {
    if (std::ranges::all_of(stauB, [](realtype v) { return v == 0.0; }))
        return;

    auto const* x_pos = compute_x_pos(x);
    fw(t, x_pos, false);

    std::vector<realtype> dtaudx(nx_solver, 0.0);
    fdtaudx(
        dtaudx.data(), t, x_pos, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
        derived_state_.w_.data(), dx.data(), state_.total_cl.data(), ie
    );
    if (always_check_finite_) {
        check_finite(dtaudx, ModelQuantity::dtaudx, t);
    }
    derived_state_.deltaxB_.assign(nxtrue_solver * nJ, 0.0);
    for (int ix = 0; ix < nxtrue_solver; ++ix)
        for (int iJ = 0; iJ < nJ; ++iJ)
            derived_state_.deltaxB_.at(ix + iJ * nxtrue_solver)
                = stauB.at(iJ) * dtaudx.at(ix);
    // For algebraic-state-dependent triggers, `dtaudx` has nonzero
    // algebraic components.
    project_algebraic_adjoint_event_update(
        t, x, state_.h, derived_state_.deltaxB_, xQB
    );
    for (int i = 0; i < nxtrue_solver * nJ; ++i)
        xB.at(i) += derived_state_.deltaxB_.at(i);

    for (int ip = 0; ip < nplist(); ip++) {
        realtype dtaudp = 0.0;
        fdtaudp(
            &dtaudp, t, x_pos, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(), state_.sws.data(),
            state_.h.data(), derived_state_.w_.data(), dx.data(),
            state_.total_cl.data(), state_.stotal_cl.data(), plist(ip), ie
        );
        if (always_check_finite_) {
            check_finite(
                gsl::span<realtype const>(&dtaudp, 1), ModelQuantity::dtaudp, t
            );
        }
        for (int iJ = 0; iJ < nJ; ++iJ)
            xQB.at(ip * nJ + iJ) += stauB.at(iJ) * dtaudp;
    }
}

void Model::project_algebraic_adjoint_event_update(
    realtype const t, AmiVector const& x, std::vector<realtype> const& h,
    std::vector<realtype>& deltaxB, AmiVector& xQB
) {
    if (!has_algebraic_states())
        return;

    // The algebraic states before the event are determined by the algebraic
    // equations, cf. R. Serban, A. Recuero, Sensitivity Analysis for Hybrid
    // Systems and Systems with Memory, arXiv:1904.08734, 2019, Sec. 4,
    // footnote 3.
    // `project_algebraic_objective_derivatives` expects the layout
    // `iJ + ix * nJ`.
    std::vector<realtype> dJdx(nx_solver * nJ, 0.0);
    for (int ix = 0; ix < nxtrue_solver; ++ix)
        for (int iJ = 0; iJ < nJ; ++iJ)
            dJdx[iJ + ix * nJ] = deltaxB[ix + iJ * nxtrue_solver];
    std::vector<realtype> dJdp(nplist() * nJ, 0.0);
    auto h_current = state_.h;
    state_.h = h;
    project_algebraic_objective_derivatives(t, x, dJdx, dJdp);
    state_.h = std::move(h_current);
    for (int ix = 0; ix < nxtrue_solver; ++ix)
        for (int iJ = 0; iJ < nJ; ++iJ)
            deltaxB[ix + iJ * nxtrue_solver] = dJdx[iJ + ix * nJ];
    for (int i = 0; i < nplist() * nJ; ++i)
        xQB[i] += dJdp[i];
}

void Model::restore_trajectory_state(SimulationState const& sim_state) {
    auto const& state = sim_state.mod;
    if (gsl::narrow<int>(state.h.size()) != ne)
        throw AmiException("Mismatch in Heaviside size");
    if (gsl::narrow<int>(state.total_cl.size()) != ncl())
        throw AmiException("Mismatch in conservation law size");
    if (state.stotal_cl.size() != state_.stotal_cl.size())
        throw AmiException("Mismatch in conservation law sensitivity size");
    state_.h = state.h;
    state_.total_cl = state.total_cl;
    state_.stotal_cl = state.stotal_cl;

    // re-evaluate time-independent expressions
    auto const t = sim_state.sol.t;
    auto x_pos = compute_x_pos(sim_state.sol.x);
    fw(t, x_pos, true);
    fdwdw(t, x_pos, true);
    fdwdx(t, x_pos, true);
    if (nplist() > 0)
        fdwdp(t, x_pos, true);
}

void Model::update_heaviside(std::vector<int> const& rootsfound) {
    for (int ie = 0; ie < ne; ie++) {
        state_.h.at(ie) += rootsfound.at(ie);
    }
}

int Model::check_finite(
    gsl::span<realtype const> array, ModelQuantity model_quantity, realtype t
) const {
    auto it = std::ranges::find_if(array, [](realtype x) {
        return !std::isfinite(x);
    });
    if (it == array.end()) {
        return AMICI_SUCCESS;
    }

    // there is some issue - produce a meaningful message
    auto flat_index = it - array.begin();

    std::string msg_id;
    std::string non_finite_type;
    if (std::isnan(array[flat_index])) {
        msg_id = "AMICI:NaN";
        non_finite_type = "NaN";
    } else if (std::isinf(array[flat_index])) {
        msg_id = "AMICI:Inf";
        non_finite_type = "Inf";
    }
    std::string element_id = std::to_string(flat_index);

    switch (model_quantity) {
    case ModelQuantity::xdot:
    case ModelQuantity::xBdot:
    case ModelQuantity::x0:
    case ModelQuantity::x:
    case ModelQuantity::x_rdata:
    case ModelQuantity::x0_rdata:
    case ModelQuantity::Jv:
    case ModelQuantity::JvB:
    case ModelQuantity::JDiag:
    case ModelQuantity::deltax:
    case ModelQuantity::deltaxB:
    case ModelQuantity::deltaxB_at_trigger:
    case ModelQuantity::dtaudx:
        if (has_state_ids()) {
            element_id = get_state_ids_solver()[flat_index];
        }
        break;
    case ModelQuantity::y:
        if (has_observable_ids()) {
            element_id = get_observable_ids()[flat_index];
        }
        break;
    case ModelQuantity::w:
        if (has_expression_ids()) {
            element_id = get_expression_ids()[flat_index];
        }
        break;
    case ModelQuantity::ws:
    case ModelQuantity::sws:
        // static expression IDs follow those of `w`; `sws` is
        // parameter-major
        if (has_expression_ids()) {
            element_id = get_expression_ids()[nw + flat_index % nws];
        }
        break;
    case ModelQuantity::k:
        if (has_fixed_parameter_ids()) {
            element_id = get_fixed_parameter_ids()[flat_index];
        }
        break;
    case ModelQuantity::p:
        if (has_free_parameter_ids()) {
            element_id = get_free_parameter_ids()[flat_index];
        }
        break;
    default:
        break;
    }

    std::string model_quantity_str;
    try {
        model_quantity_str = model_quantity_to_str.at(model_quantity);
    } catch (std::out_of_range const&) {
        // Missing model quantity string - terminate if this is a debug build,
        // but show the quantity number if non-debug.
        gsl_ExpectsDebug(false);
        model_quantity_str = std::to_string(static_cast<int>(model_quantity));
    }
    if (logger_) {
        auto t_msg = std::isfinite(t)
                         ? std::string(" at t=" + std::to_string(t) + " ")
                         : std::string();

        logger_->log(
            LogSeverity::warning, msg_id,
            "AMICI encountered a %s value for %s[%i] (%s)%s",
            non_finite_type.c_str(), model_quantity_str.c_str(),
            gsl::narrow<int>(flat_index), element_id.c_str(), t_msg.c_str()
        );
    }
    // check upstream, without infinite recursion
    if (model_quantity != ModelQuantity::k && model_quantity != ModelQuantity::p
        && model_quantity != ModelQuantity::ts) {
        check_finite(state_.fixed_parameters, ModelQuantity::k, t);
        check_finite(state_.unscaled_parameters, ModelQuantity::p, t);
        if (!always_check_finite_ && model_quantity != ModelQuantity::w) {
            // don't check twice if always_check_finite_ is true
            check_finite(derived_state_.w_, ModelQuantity::w, t);
        }
    }
    return AMICI_RECOVERABLE_ERROR;
}

int Model::check_finite(
    gsl::span<realtype const> array, ModelQuantity model_quantity,
    size_t num_cols, realtype t
) const {
    auto it = std::ranges::find_if(array, [](realtype x) {
        return !std::isfinite(x);
    });
    if (it == array.end()) {
        return AMICI_SUCCESS;
    }

    // there is some issue - produce a meaningful message
    auto flat_index = it - array.begin();
    sunindextype row, col;
    std::tie(row, col) = unravel_index(flat_index, num_cols);
    std::string msg_id;
    std::string non_finite_type;
    if (std::isnan(array[flat_index])) {
        msg_id = "AMICI:NaN";
        non_finite_type = "NaN";
    } else if (std::isinf(array[flat_index])) {
        msg_id = "AMICI:Inf";
        non_finite_type = "Inf";
    }
    std::string row_id = std::to_string(row);
    std::string col_id = std::to_string(col);

    switch (model_quantity) {
    case ModelQuantity::sy:
    case ModelQuantity::ssigmay:
    case ModelQuantity::dydp:
    case ModelQuantity::dsigmaydp:
        if (has_observable_ids())
            row_id.append(" ").append(get_observable_ids()[row]);
        if (has_free_parameter_ids())
            col_id.append(" ").append(
                get_free_parameter_ids()[plist(gsl::narrow<int>(col))]
            );
        break;
    case ModelQuantity::dydx:
        if (has_observable_ids())
            row_id.append(" ").append(get_observable_ids()[row]);
        if (has_state_ids())
            col_id.append(" ").append(get_state_ids_solver()[col]);
        break;
    case ModelQuantity::deltasx:
        if (has_state_ids())
            row_id.append(" ").append(get_state_ids_solver()[row]);
        if (has_free_parameter_ids())
            col_id.append(" ").append(
                get_free_parameter_ids()[plist(gsl::narrow<int>(col))]
            );
        break;
    case ModelQuantity::dJydy:
    case ModelQuantity::dJydsigmay:
        if (has_observable_ids())
            col_id.append(" ").append(get_observable_ids()[col]);
        break;
    case ModelQuantity::dJydx:
    case ModelQuantity::dJzdx:
    case ModelQuantity::dJrzdx:
    case ModelQuantity::dzdx:
    case ModelQuantity::drzdx:
        if (has_state_ids())
            col_id.append(" ").append(get_state_ids_solver()[col]);
        break;
    case ModelQuantity::deltaqB:
    case ModelQuantity::sz:
    case ModelQuantity::dzdp:
    case ModelQuantity::drzdp:
    case ModelQuantity::dsigmazdp:
        if (has_free_parameter_ids())
            col_id.append(" ").append(
                get_free_parameter_ids()[plist(gsl::narrow<int>(col))]
            );
        break;
    case ModelQuantity::dsigmaydy:
        if (has_observable_ids()) {
            auto obs_ids = get_observable_ids();
            row_id.append(" ").append(obs_ids[row]);
            col_id.append(" ").append(obs_ids[col]);
        }
        break;
    default:
        break;
    }

    std::string model_quantity_str;
    try {
        model_quantity_str = model_quantity_to_str.at(model_quantity);
    } catch (std::out_of_range const&) {
        // Missing model quantity string - terminate if this is a debug build,
        // but show the quantity number if non-debug.
        gsl_ExpectsDebug(false);
        model_quantity_str = std::to_string(static_cast<int>(model_quantity));
    }

    if (logger_) {
        auto t_msg = std::isfinite(t)
                         ? std::string(" at t=" + std::to_string(t) + " ")
                         : std::string();

        logger_->log(
            LogSeverity::warning, msg_id,
            "AMICI encountered a %s value for %s[%i] (%s, %s)%s",
            non_finite_type.c_str(), model_quantity_str.c_str(),
            gsl::narrow<int>(flat_index), row_id.c_str(), col_id.c_str(),
            t_msg.c_str()
        );
    }

    // check upstream
    check_finite(state_.fixed_parameters, ModelQuantity::k, t);
    check_finite(state_.unscaled_parameters, ModelQuantity::p, t);
    check_finite(derived_state_.w_, ModelQuantity::w, t);

    return AMICI_RECOVERABLE_ERROR;
}

int Model::check_finite(
    SUNMatrix m, ModelQuantity model_quantity, realtype t
) const {
    // check flat array, to see if there are any issues
    // (faster, in particular for sparse arrays)
    auto m_flat = gsl::make_span(m);
    if (SUNMatGetID(m) == SUNMATRIX_SPARSE) {
        // A sparse matrix may have storage for more entries than it has.
        //  That storage is not necessarily initialized.
        m_flat = m_flat.first(SM_INDEXPTRS_S(m)[SM_NP_S(m)]);
    }
    auto it = std::ranges::find_if(m_flat, [](realtype x) {
        return !std::isfinite(x);
    });
    if (it == m_flat.end()) {
        return AMICI_SUCCESS;
    }

    // there is some issue - produce a meaningful message
    auto flat_index = it - m_flat.begin();
    auto [row, col] = unravel_index(flat_index, m);
    std::string msg_id;
    std::string non_finite_type;
    if (std::isnan(m_flat[flat_index])) {
        msg_id = "AMICI:NaN";
        non_finite_type = "NaN";
    } else if (std::isinf(m_flat[flat_index])) {
        msg_id = "AMICI:Inf";
        non_finite_type = "Inf";
    } else {
        throw std::runtime_error(
            "Value is not finite, but neither infinite nor NaN."
        );
    }
    std::string row_id = std::to_string(row);
    std::string col_id = std::to_string(col);

    switch (model_quantity) {
    case ModelQuantity::J:
    case ModelQuantity::JB:
        if (has_state_ids()) {
            auto state_ids = get_state_ids_solver();
            row_id.append(" ").append(state_ids[row]);
            col_id.append(" ").append(state_ids[col]);
        }
        break;
    case ModelQuantity::dwdx:
        if (has_expression_ids())
            row_id.append(" ").append(get_expression_ids()[row]);
        if (has_state_ids())
            col_id.append(" ").append(get_state_ids_solver()[col]);
        break;
    case ModelQuantity::dwdw:
        if (has_expression_ids()) {
            auto expr_ids = get_expression_ids();
            row_id.append(" ").append(expr_ids[row]);
            col_id.append(" ").append(expr_ids[col]);
        }
        break;
    case ModelQuantity::dwdp:
        if (has_expression_ids())
            row_id.append(" ").append(get_expression_ids()[row]);
        if (has_free_parameter_ids())
            col_id.append(" ").append(get_free_parameter_ids()[col]);
        break;
    default:
        break;
    }

    std::string model_quantity_str;
    try {
        model_quantity_str = model_quantity_to_str.at(model_quantity);
    } catch (std::out_of_range const&) {
        // Missing model quantity string - terminate if this is a debug build,
        // but show the quantity number if non-debug.
        gsl_ExpectsDebug(false);
        model_quantity_str = std::to_string(static_cast<int>(model_quantity));
    }

    if (logger_)
        logger_->log(
            LogSeverity::warning, msg_id,
            "AMICI encountered a %s value for %s[%i] (%s, %s) at t=%g",
            non_finite_type.c_str(), model_quantity_str.c_str(),
            gsl::narrow<int>(flat_index), row_id.c_str(), col_id.c_str(), t
        );

    // check upstream
    check_finite(state_.fixed_parameters, ModelQuantity::k, t);
    check_finite(state_.unscaled_parameters, ModelQuantity::p, t);
    check_finite(derived_state_.w_, ModelQuantity::w, t);

    return AMICI_RECOVERABLE_ERROR;
}

void Model::set_always_check_finite(bool alwaysCheck) {
    always_check_finite_ = alwaysCheck;
}

bool Model::get_always_check_finite() const { return always_check_finite_; }

void Model::fws(realtype const t, std::vector<realtype>& ws) {
    ws.assign(nws, 0.0);
    if (nws)
        fws(ws.data(), t, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data());
}

void Model::fsws(
    realtype const t, std::vector<realtype> const& ws,
    std::vector<realtype>& sws
) {
    sws.assign(nws * np(), 0.0);
    if (!nws)
        return;
    for (int ip = 0; ip < nplist(); ++ip) {
        fsws(
            &sws.at(plist(ip) * nws), t, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), ws.data(), plist(ip)
        );
    }
}

void Model::fx0(realtype t, AmiVector& x) {
    std::ranges::fill(derived_state_.x_rdata_, 0.0);
    /* this function  also computes initial total abundances */
    fx0(derived_state_.x_rdata_.data(), t, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data());
    fx_solver(x.data(), derived_state_.x_rdata_.data());
    ftotal_cl(
        state_.total_cl.data(), derived_state_.x_rdata_.data(),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data()
    );

    check_finite(derived_state_.x_rdata_, ModelQuantity::x0_rdata, t);
}

void Model::fx0_fixedParameters(realtype t, AmiVector& x) {
    if (!get_reinitialize_fixed_parameter_initial_states())
        return;

    /* we transform to the unreduced states x_rdata and then apply
     x0_fixedparameters to (i) enable updates to states that were removed from
     conservation laws and (ii) be able to correctly compute total abundances
     after updating the state variables */
    fx_rdata(
        derived_state_.x_rdata_.data(), compute_x_pos(x),
        state_.total_cl.data(), state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data()
    );
    fx0_fixedParameters(
        derived_state_.x_rdata_.data(), t, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(),
        simulation_parameters_.reinitialization_state_idxs_sim
    );
    fx_solver(x.data(), derived_state_.x_rdata_.data());
    /* update total abundances */
    ftotal_cl(
        state_.total_cl.data(), derived_state_.x_rdata_.data(),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data()
    );
}

void Model::fsx0(realtype t, AmiVectorArray& sx, AmiVector const& x) {
    /* this function  also computes initial total abundance sensitivities */
    realtype* stcl = nullptr;
    for (int ip = 0; ip < nplist(); ip++) {
        if (ncl() > 0)
            stcl = &state_.stotal_cl.at(plist(ip) * ncl());
        std::ranges::fill(derived_state_.sx_rdata_, 0.0);
        fsx0(
            derived_state_.sx_rdata_.data(), t, compute_x_pos(x),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), plist(ip)
        );
        fsx_solver(sx.data(ip), derived_state_.sx_rdata_.data());
        fstotal_cl(
            stcl, derived_state_.sx_rdata_.data(), plist(ip),
            derived_state_.x_rdata_.data(), state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(), state_.sws.data(),
            state_.total_cl.data()
        );
    }
}

void Model::fsx0_fixedParameters(
    realtype t, AmiVectorArray& sx, AmiVector const& x
) {
    if (!get_reinitialize_fixed_parameter_initial_states())
        return;
    realtype* stcl = nullptr;
    for (int ip = 0; ip < nplist(); ip++) {
        if (ncl() > 0)
            stcl = &state_.stotal_cl.at(plist(ip) * ncl());
        fsx_rdata(
            derived_state_.sx_rdata_.data(), sx.data(ip), stcl,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), x.data(),
            state_.total_cl.data(), plist(ip)
        );
        fsx0_fixedParameters(
            derived_state_.sx_rdata_.data(), t, compute_x_pos(x),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), plist(ip),
            simulation_parameters_.reinitialization_state_idxs_sim
        );
        fsx_solver(sx.data(ip), derived_state_.sx_rdata_.data());
        fstotal_cl(
            stcl, derived_state_.sx_rdata_.data(), plist(ip),
            derived_state_.x_rdata_.data(), state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(), state_.sws.data(),
            state_.total_cl.data()
        );
    }
}

void Model::fsdx0() {}

void Model::fx_rdata(gsl::span<realtype> x_rdata, AmiVector const& x) {
    fx_rdata(
        x_rdata.data(), compute_x_pos(x), state_.total_cl.data(),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data()
    );
    if (always_check_finite_)
        check_finite(
            x_rdata, ModelQuantity::x_rdata,
            std::numeric_limits<realtype>::quiet_NaN()
        );
}

void Model::fsx_rdata(
    gsl::span<realtype> sx_rdata, AmiVectorArray const& sx,
    AmiVector const& x_solver
) {
    realtype* stcl = nullptr;
    for (int ip = 0; ip < nplist(); ip++) {
        if (ncl() > 0)
            stcl = &state_.stotal_cl.at(plist(ip) * ncl());
        fsx_rdata(
            &sx_rdata[ip * nx_rdata], sx.data(ip), stcl,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), x_solver.data(),
            state_.total_cl.data(), plist(ip)
        );
    }
}

void Model::write_slice_event(
    gsl::span<realtype const> slice, gsl::span<realtype> buffer, int const ie
) {
    check_buffer_size(buffer, slice.size());
    check_buffer_size(buffer, z2event_.size());
    for (unsigned izt = 0; izt < z2event_.size(); ++izt)
        if (z2event_.at(izt) == ie)
            buffer[izt] = slice[izt];
}

void Model::write_sensitivity_slice_event(
    gsl::span<realtype const> slice, gsl::span<realtype> buffer, int const ie
) {
    check_buffer_size(buffer, slice.size());
    check_buffer_size(buffer, nz * nplist());
    for (int ip = 0; ip < nplist(); ++ip)
        for (int iz = 0; iz < nz; ++iz)
            if (z2event_.at(iz) == ie)
                buffer[ip * nz + iz] = slice[ip * nz + iz];
}

void Model::write_llh_sensitivity_slice(
    std::vector<realtype> const& dLLhdp, std::vector<realtype>& sllh,
    std::vector<realtype>& s2llh
) {
    check_llh_buffer_size(sllh, s2llh);

    amici_daxpy(nplist(), -1.0, dLLhdp.data(), nJ, sllh.data(), 1);
    for (int iJ = 1; iJ < nJ; ++iJ)
        amici_daxpy(
            nplist(), -1.0, &dLLhdp.at(iJ), nJ, &s2llh.at(iJ - 1), nJ - 1
        );
}

void Model::check_llh_buffer_size(
    std::vector<realtype> const& sllh, std::vector<realtype> const& s2llh
) const {
    if (sllh.size() != gsl::narrow<unsigned>(nplist()))
        throw AmiException(
            "Incorrect sllh buffer size! Was %u, expected %i.", sllh.size(),
            nplist()
        );

    if (s2llh.size() != gsl::narrow<unsigned>((nJ - 1) * nplist()))
        throw AmiException(
            "Incorrect s2llh buffer size! Was %u, expected %i.", s2llh.size(),
            (nJ - 1) * nplist()
        );
}

void Model::initialize_vectors() { sx0data_.clear(); }

void Model::fy(realtype const t, AmiVector const& x) {
    if (!ny)
        return;

    auto x_pos = compute_x_pos(x);

    derived_state_.y_.assign(ny, 0.0);

    fw(t, x_pos, false);
    fy(derived_state_.y_.data(), t, x_pos, state_.unscaled_parameters.data(),
       state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
       derived_state_.w_.data());

    if (always_check_finite_) {
        check_finite(
            gsl::make_span(derived_state_.y_.data(), ny), ModelQuantity::y, t
        );
    }
}

void Model::fdydp(
    realtype const t, AmiVector const& x,
    gsl::span<sunindextype const> observables
) {
    auto& dydp = derived_state_.dydp_;
    if (!ny || !dydp.capacity())
        return;

    // rows: observables, columns: model parameters
    if (dydp.num_nonzeros() != dydp.capacity()) {
        fdydp_colptrs(dydp);
        fdydp_rowvals(dydp);
    }

    auto x_pos = compute_x_pos(x);
    fw(t, x_pos, false);
    fsspl(t);

    for (auto const iy : observables) {
        auto row = compressed_vector(dydp, gsl::narrow<int>(iy));
        fdydp(
            row.data(), gsl::narrow<int>(iy), t, x_pos,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), state_.h.data(),
            derived_state_.w_.data(), state_.total_cl.data(),
            state_.stotal_cl.data(), derived_state_.spl_.data(),
            derived_state_.sspl_.data()
        );
        if (always_check_finite_)
            check_finite(row, ModelQuantity::dydp, t);
    }
}

void Model::fdydx(
    realtype const t, AmiVector const& x,
    gsl::span<sunindextype const> observables
) {
    auto& dydx = derived_state_.dydx_;
    if (!ny || !dydx.capacity())
        return;

    // rows: observables, columns: states
    if (dydx.num_nonzeros() != dydx.capacity()) {
        fdydx_colptrs(dydx);
        fdydx_rowvals(dydx);
    }

    auto x_pos = compute_x_pos(x);
    fw(t, x_pos, false);

    for (auto const iy : observables) {
        auto row = compressed_vector(dydx, gsl::narrow<int>(iy));
        fdydx(
            row.data(), gsl::narrow<int>(iy), t, x_pos,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.h.data(), derived_state_.w_.data()
        );
        if (always_check_finite_)
            check_finite(row, ModelQuantity::dydx, t);
    }
}

void Model::fsigmay(int const it, ExpData const* edata) {
    if (!ny)
        return;

    derived_state_.sigmay_.assign(ny, 0.0);

    fsigmay(
        derived_state_.sigmay_.data(), get_timepoint(it),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), derived_state_.y_.data()
    );

    if (edata) {
        /* noise scales given in ExpData replace those of the model */
        auto const observables = edata->get_data_observables(it);
        auto const noise_scales = edata->get_sparse_noise_scales(it);
        for (std::size_t k = 0; k < observables.size(); ++k) {
            if (!std::isnan(noise_scales[k]))
                derived_state_.sigmay_.at(observables[k]) = noise_scales[k];
        }

        /* TODO: when moving second order code to cpp, verify
         * that this is actually what we want
         */
        for (int iJ = 1; iJ < nJ; iJ++)
            for (int iytrue = 0; iytrue < nytrue; iytrue++)
                derived_state_.sigmay_.at(iytrue + iJ * nytrue) = 0;

        edata->for_each_measurement(it, [&](int const iytrue, realtype) {
            auto const sigma = derived_state_.sigmay_.at(iytrue);
            if (sigma > 0.0)
                return;
            std::string obs_id = has_observable_ids()
                                     ? std::string(get_observable_ids()[iytrue])
                                     : std::to_string(iytrue);
            std::stringstream ss;
            ss << "sigmay (" << obs_id << ", ExpData::id=" << edata->id
               << ", t=" << get_timepoint(it) << ")";
            check_sigma_positivity(sigma, ss.str().c_str());
        });
    }
}

void Model::fdsigmaydp(
    int const it, ExpData const* edata,
    gsl::span<sunindextype const> observables
) {
    auto& dsigmaydp = derived_state_.dsigmaydp_;
    if (!ny || !dsigmaydp.capacity())
        return;

    // rows: sigmay, columns: model parameters
    if (dsigmaydp.num_nonzeros() != dsigmaydp.capacity()) {
        fdsigmaydp_colptrs(dsigmaydp);
        fdsigmaydp_rowvals(dsigmaydp);
    }

    for (auto const isigmay : observables) {
        auto row = compressed_vector(dsigmaydp, gsl::narrow<int>(isigmay));
        // sigmas in edata override model-sigma -> for those sigmas,
        // dsigmaydp is zero
        if (edata && isigmay < nytrue
            && edata->is_set_noise_scale(it, gsl::narrow<int>(isigmay))) {
            std::ranges::fill(row, 0.0);
            continue;
        }
        fdsigmaydp(
            row.data(), gsl::narrow<int>(isigmay), get_timepoint(it),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), derived_state_.y_.data()
        );
        if (always_check_finite_)
            check_finite(row, ModelQuantity::dsigmaydp, get_timepoint(it));
    }
}

void Model::fdsigmaydy(int const it, ExpData const* edata) {
    auto& dsigmaydy = derived_state_.dsigmaydy_;
    if (!ny || !dsigmaydy.capacity())
        return;

    // rows: sigmay, columns: y
    dsigmaydy.zero();
    fdsigmaydy_colptrs(dsigmaydy);
    fdsigmaydy_rowvals(dsigmaydy);
    fdsigmaydy(
        dsigmaydy.data(), get_timepoint(it), state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(),
        derived_state_.y_.data()
    );

    // sigmas in edata override model-sigma -> for those sigmas, set dsigmaydy
    // to zero
    if (edata) {
        auto const observables = edata->get_data_observables(it);
        auto const noise_scales = edata->get_sparse_noise_scales(it);
        for (std::size_t k = 0; k < observables.size(); ++k) {
            if (std::isnan(noise_scales[k]))
                continue;
            std::ranges::fill(
                compressed_vector(dsigmaydy, observables[k]), 0.0
            );
        }
    }

    if (always_check_finite_) {
        check_finite(
            dsigmaydy.get(), ModelQuantity::dsigmaydy, get_timepoint(it)
        );
    }
    set_nan_to_zero(gsl::make_span(dsigmaydy.get()));
}

void Model::fdJydy(int const it, AmiVector const& x, ExpData const& edata) {
    if (!ny)
        return;

    fy(edata.get_timepoint(it), x);
    fsigmay(it, &edata);

    fdJydsigmay(it, x, edata);
    fdsigmaydy(it, &edata);

    auto const my = measurements_at(it, edata);
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        auto& dJydy = derived_state_.dJydy_.at(iyt);
        if (!dJydy.capacity())
            return;

        dJydy.zero();
        fdJydy_colptrs(dJydy, iyt);
        fdJydy_rowvals(dJydy, iyt);
        fdJydy(
            dJydy.data(), iyt, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(),
            derived_state_.y_.data(), derived_state_.sigmay_.data(), my
        );
        if (always_check_finite_) {
            check_finite(
                dJydy.get(), ModelQuantity::dJydy, edata.get_timepoint(it)
            );
        }
    });
}

SUNMatrixWrapper const& Model::total_dJydy(int const iyt) {
    // dJydy + dJydsigmay * dsigmaydy
    auto& sigma_part = derived_state_.dJydy_sigma_part_;
    derived_state_.dJydsigmay_.at(iyt).sparse_multiply(
        sigma_part, derived_state_.dsigmaydy_
    );
    auto& total = derived_state_.dJydy_total_;
    total.sparse_add(derived_state_.dJydy_.at(iyt), 1.0, sigma_part, 1.0);
    return total;
}

void Model::fdJydsigmay(
    int const it, AmiVector const& x, ExpData const& edata
) {
    if (!ny)
        return;

    fy(edata.get_timepoint(it), x);
    fsigmay(it, &edata);

    auto const my = measurements_at(it, edata);
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        auto& dJydsigmay = derived_state_.dJydsigmay_.at(iyt);
        if (!dJydsigmay.capacity())
            return;

        dJydsigmay.zero();
        fdJydsigmay_colptrs(dJydsigmay, iyt);
        fdJydsigmay_rowvals(dJydsigmay, iyt);
        fdJydsigmay(
            dJydsigmay.data(), iyt, state_.unscaled_parameters.data(),
            state_.fixed_parameters.data(), state_.ws.data(),
            derived_state_.y_.data(), derived_state_.sigmay_.data(), my
        );
        if (always_check_finite_) {
            check_finite(
                dJydsigmay.get(), ModelQuantity::dJydsigmay,
                edata.get_timepoint(it)
            );
        }
        set_nan_to_zero(gsl::make_span(dJydsigmay.get()));
    });
}

void Model::fdJydp(int const it, AmiVector const& x, ExpData const& edata) {
    // dJydy         nJ, nytrue x ny
    // dydp          nplist * ny
    // dJydp         nplist x nJ
    if (!ny)
        return;

    derived_state_.dJydp_.assign(nJ * nplist(), 0.0);

    // also evaluates dJydsigmay and dsigmaydy
    fdJydy(it, x, edata);

    // the rows of dydp and dsigmaydp that the objective functions of the
    // measured observables depend on
    auto& rows = derived_state_.observable_rows_;
    rows.clear();
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        append_indexvals(rows, total_dJydy(iyt));
    });
    fdydp(edata.get_timepoint(it), x, rows);
    rows.clear();
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        append_indexvals(rows, derived_state_.dJydsigmay_.at(iyt));
    });
    fdsigmaydp(it, &edata, rows);
    for (auto const isigmay : rows) {
        set_nan_to_zero(compressed_vector(
            derived_state_.dsigmaydp_, gsl::narrow<int>(isigmay)
        ));
    }

    auto const index = plist_index();
    auto& dJydp_observable = derived_state_.dJydp_observable_;
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        // dJydp += dJydy * dydp + dJydsigmay * dsigmaydp
        total_dJydy(iyt).sparse_multiply(
            dJydp_observable, derived_state_.dydp_
        );
        dJydp_observable.add_to_dense(derived_state_.dJydp_, index);
        derived_state_.dJydsigmay_.at(iyt).sparse_multiply(
            dJydp_observable, derived_state_.dsigmaydp_
        );
        dJydp_observable.add_to_dense(derived_state_.dJydp_, index);
    });
}

void Model::fdJydx(int const it, AmiVector const& x, ExpData const& edata) {
    derived_state_.dJydx_.assign(nJ * nx_solver, 0.0);
    if (!ny)
        return;

    fdJydy(it, x, edata);

    // the rows of dydx that the objective functions of the measured
    // observables depend on
    auto& rows = derived_state_.observable_rows_;
    rows.clear();
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        append_indexvals(rows, total_dJydy(iyt));
    });
    fdydx(edata.get_timepoint(it), x, rows);

    auto& dJydx_observable = derived_state_.dJydx_observable_;
    edata.for_each_measurement(it, [&](int const iyt, realtype) {
        // dJydx += dJydy * dydx
        total_dJydy(iyt).sparse_multiply(
            dJydx_observable, derived_state_.dydx_
        );
        dJydx_observable.add_to_dense(derived_state_.dJydx_);
    });

    if (always_check_finite_) {
        check_finite(derived_state_.dJydx_, ModelQuantity::dJydx, nx_solver);
    }
}

gsl::span<int const> Model::plist_index() {
    auto& index = derived_state_.plist_index_;
    if (derived_state_.plist_index_for_ != state_.plist) {
        index.assign(np(), -1);
        for (int iplist = 0; iplist < nplist(); ++iplist)
            index.at(plist(iplist)) = iplist;
        derived_state_.plist_index_for_ = state_.plist;
    }
    return index;
}

realtype const* Model::measurements_at(int const it, ExpData const& edata) {
    auto& my = derived_state_.my_;
    auto& observables = derived_state_.my_observables_;
    for (auto const iy : observables)
        my[iy] = get_nan();
    observables.clear();
    edata.for_each_measurement(it, [&](int const iy, realtype const value) {
        my[iy] = value;
        observables.push_back(iy);
    });
    return my.data();
}

void Model::fz(int const ie, realtype const t, AmiVector const& x) {

    derived_state_.z_.assign(nz, 0.0);

    fz(derived_state_.z_.data(), ie, t, compute_x_pos(x),
       state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
       state_.ws.data(), state_.h.data(), state_.total_cl.data());
}

void Model::fdzdp(int const ie, realtype const t, AmiVector const& x) {
    if (!nz)
        return;

    derived_state_.dzdp_.assign(nz * nplist(), 0.0);

    for (int ip = 0; ip < nplist(); ip++) {
        fdzdp(
            &derived_state_.dzdp_.at(ip * nz), ie, t, compute_x_pos(x),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), state_.h.data(),
            state_.total_cl.data(), state_.stotal_cl.data(), plist(ip)
        );
    }

    if (always_check_finite_) {
        check_finite(derived_state_.dzdp_, ModelQuantity::dzdp, nplist());
    }
}

void Model::fdzdx(int const ie, realtype const t, AmiVector const& x) {
    if (!nz)
        return;

    derived_state_.dzdx_.assign(nz * nx_solver, 0.0);

    fdzdx(
        derived_state_.dzdx_.data(), ie, t, compute_x_pos(x),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), state_.h.data(), state_.total_cl.data()
    );

    if (always_check_finite_) {
        check_finite(derived_state_.dzdx_, ModelQuantity::dzdx, nx_solver);
    }
}

void Model::fdzdt(
    int const ie, realtype const t, AmiVector const& x, AmiVector const& dx
) {
    if (!nz)
        return;

    AmiVector xdot(nx_solver, x.get_ctx());
    fdxdt(t, x, dx, xdot);
    fdzdx(ie, t, x);
    set_nan_to_zero(derived_state_.dzdx_);

    derived_state_.dzdt_.assign(nz, 0.0);
    fdzdt(
        derived_state_.dzdt_.data(), ie, t, compute_x_pos(x),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), state_.h.data(), state_.total_cl.data()
    );

    // dzdx: nz x nx_solver, column-major
    for (int ix = 0; ix < nx_solver; ++ix) {
        if (xdot[ix] == 0.0)
            continue;
        for (int iz = 0; iz < nz; ++iz)
            derived_state_.dzdt_[iz]
                += derived_state_.dzdx_[iz + ix * nz] * xdot[ix];
    }

    if (always_check_finite_) {
        check_finite(derived_state_.dzdt_, ModelQuantity::dzdt, t);
    }
}

void Model::frz(int const ie, realtype const t, AmiVector const& x) {

    derived_state_.rz_.assign(nz, 0.0);

    frz(derived_state_.rz_.data(), ie, t, compute_x_pos(x),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), state_.h.data(), state_.total_cl.data());
}

void Model::fdrzdp(int const ie, realtype const t, AmiVector const& x) {
    if (!nz)
        return;

    derived_state_.drzdp_.assign(nz * nplist(), 0.0);

    for (int ip = 0; ip < nplist(); ip++) {
        fdrzdp(
            &derived_state_.drzdp_.at(ip * nz), ie, t, compute_x_pos(x),
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), state_.h.data(),
            state_.total_cl.data(), state_.stotal_cl.data(), plist(ip)
        );
    }

    if (always_check_finite_) {
        check_finite(derived_state_.drzdp_, ModelQuantity::drzdp, nplist());
    }
}

void Model::fdrzdx(int const ie, realtype const t, AmiVector const& x) {
    if (!nz)
        return;

    derived_state_.drzdx_.assign(nz * nx_solver, 0.0);

    fdrzdx(
        derived_state_.drzdx_.data(), ie, t, compute_x_pos(x),
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), state_.h.data(), state_.total_cl.data()
    );

    if (always_check_finite_) {
        check_finite(derived_state_.drzdx_, ModelQuantity::drzdx, nx_solver);
    }
}

void Model::fsigmaz(
    int const ie, int const nroots, realtype const t, ExpData const* edata
) {
    if (!nz)
        return;

    derived_state_.sigmaz_.assign(nz, 0.0);
    fsigmaz(
        derived_state_.sigmaz_.data(), t, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data()
    );

    if (edata) {
        for (int iztrue = 0; iztrue < nztrue; iztrue++) {
            if (z2event_.at(iztrue) == ie) {
                if (edata->is_set_event_noise_scale(nroots, iztrue)) {
                    auto sigmaz_edata
                        = edata->get_event_noise_scales_ptr(nroots);
                    derived_state_.sigmaz_.at(iztrue) = sigmaz_edata[iztrue];
                }

                /* TODO: when moving second order code to cpp, verify
                 * that this is actually what we want
                 */
                for (int iJ = 1; iJ < nJ; iJ++)
                    derived_state_.sigmaz_.at(iztrue + iJ * nztrue) = 0;

                if (edata->is_set_event_measurement(nroots, iztrue))
                    check_sigma_positivity(
                        derived_state_.sigmaz_.at(iztrue), "sigmaz"
                    );
            }
        }
    }
}

void Model::fdsigmazdp(
    int const ie, int const nroots, realtype const t, ExpData const* edata
) {
    if (!nz)
        return;

    derived_state_.dsigmazdp_.assign(nz * nplist(), 0.0);

    for (int ip = 0; ip < nplist(); ip++) {
        // get dsigmazdp slice (nz) for current event and parameter
        fdsigmazdp(
            &derived_state_.dsigmazdp_.at(ip * nz), t,
            state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
            state_.ws.data(), state_.sws.data(), plist(ip)
        );
    }

    // sigmas in edata override model-sigma -> for those sigmas, set dsigmazdp
    // to zero
    if (edata) {
        for (int iz = 0; iz < nztrue; iz++) {
            if (z2event_.at(iz) == ie
                && edata->is_set_event_noise_scale(nroots, iz)) {
                for (int ip = 0; ip < nplist(); ip++)
                    derived_state_.dsigmazdp_.at(iz + nz * ip) = 0;
            }
        }
    }

    if (always_check_finite_) {
        check_finite(
            derived_state_.dsigmazdp_, ModelQuantity::dsigmazdp, nplist()
        );
    }
}

void Model::fdJzdz(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;

    derived_state_.dJzdz_.assign(nztrue * nz * nJ, 0.0);

    fz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (edata.is_set_event_measurement(nroots, iztrue)) {
            fdJzdz(
                &derived_state_.dJzdz_.at(iztrue * nz * nJ), iztrue,
                state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.z_.data(), derived_state_.sigmaz_.data(),
                edata.get_event_measurements_ptr(nroots)
            );
            if (always_check_finite_) {
                check_finite(
                    gsl::span<realtype>(
                        &derived_state_.dJzdz_.at(iztrue * nz * nJ), nz * nJ
                    ),
                    ModelQuantity::dJzdz, nz
                );
            }
        }
    }
}

void Model::fdJzdsigmaz(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;

    derived_state_.dJzdsigmaz_.assign(nztrue * nz * nJ, 0.0);

    fz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (edata.is_set_event_measurement(nroots, iztrue)) {
            fdJzdsigmaz(
                &derived_state_.dJzdsigmaz_.at(iztrue * nz * nJ), iztrue,
                state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.z_.data(), derived_state_.sigmaz_.data(),
                edata.get_event_measurements_ptr(nroots)
            );
            if (always_check_finite_) {
                check_finite(
                    gsl::span<realtype>(
                        &derived_state_.dJzdsigmaz_.at(iztrue * nz * nJ),
                        nz * nJ
                    ),
                    ModelQuantity::dJzdsigmaz, nz
                );
            }
        }
    }
}

void Model::fdJzdt(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    AmiVector const& dx, ExpData const& edata
) {
    derived_state_.dJzdt_.assign(nJ, 0.0);
    if (!nz)
        return;

    fdJzdz(ie, nroots, t, x, edata);
    fdzdt(ie, t, x, dx);
    set_nan_to_zero(derived_state_.dJzdz_);

    // dJzdz: nJ x nz x nztrue
    for (int izt = 0; izt < nztrue; ++izt) {
        if (z2event_.at(izt) != ie
            || !edata.is_set_event_measurement(nroots, izt))
            continue;
        for (int iz = 0; iz < nz; ++iz)
            for (int iJ = 0; iJ < nJ; ++iJ)
                derived_state_.dJzdt_[iJ]
                    += derived_state_.dJzdz_[iJ + (iz + izt * nz) * nJ]
                       * derived_state_.dzdt_[iz];
    }
}

void Model::fdJzdp(
    int const ie, int const nroots, realtype t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;
    // dJzdz         nJ x nz x nztrue
    // dJzdsigmaz     nJ x nz x nztrue
    // dzdp          nz x nplist()
    // dJzdp         nJ x nplist()

    derived_state_.dJzdp_.assign(nJ * nplist(), 0.0);

    fdzdp(ie, t, x);
    fdsigmazdp(ie, nroots, t, &edata);
    fdJzdz(ie, nroots, t, x, edata);
    fdJzdsigmaz(ie, nroots, t, x, edata);

    set_nan_to_zero(derived_state_.dzdp_);
    set_nan_to_zero(derived_state_.dsigmazdp_);
    set_nan_to_zero(derived_state_.dJzdz_);
    set_nan_to_zero(derived_state_.dJzdsigmaz_);
    add_measured_event_objective_terms(
        ie, nroots, edata, nplist(),
        {{&derived_state_.dJzdz_, &derived_state_.dzdp_},
         {&derived_state_.dJzdsigmaz_, &derived_state_.dsigmazdp_}},
        derived_state_.dJzdp_
    );
}

void Model::fdJrzdp(
    int const ie, int const nroots, realtype t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;
    // dJrzdrz       nJ x nz x nztrue
    // dJrzdsigmaz   nJ x nz x nztrue
    // drzdp         nz x nplist()
    // dJzdp         nJ x nplist() (output buffer, shared with fdJzdp)

    derived_state_.dJzdp_.assign(nJ * nplist(), 0.0);

    fdrzdp(ie, t, x);
    fdsigmazdp(ie, nroots, t, &edata);
    fdJrzdrz(ie, nroots, t, x, edata);
    fdJrzdsigmaz(ie, nroots, t, x, edata);

    set_nan_to_zero(derived_state_.drzdp_);
    set_nan_to_zero(derived_state_.dsigmazdp_);
    set_nan_to_zero(derived_state_.dJrzdrz_);
    set_nan_to_zero(derived_state_.dJrzdsigmaz_);
    add_measured_event_objective_terms(
        ie, nroots, edata, nplist(),
        {{&derived_state_.dJrzdsigmaz_, &derived_state_.dsigmazdp_},
         {&derived_state_.dJrzdrz_, &derived_state_.drzdp_}},
        derived_state_.dJzdp_
    );
}

void Model::fdJzdx(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    // dJzdz         nJ x nz        x nztrue
    // dzdx          nz x nx_solver
    // dJzdx         nJ x nx_solver
    if (!nz)
        return;

    derived_state_.dJzdx_.assign(nJ * nx_solver, 0.0);

    fdJzdz(ie, nroots, t, x, edata);
    fdzdx(ie, t, x);

    set_nan_to_zero(derived_state_.dJzdz_);
    set_nan_to_zero(derived_state_.dzdx_);
    add_measured_event_objective_terms(
        ie, nroots, edata, nx_solver,
        {{&derived_state_.dJzdz_, &derived_state_.dzdx_}}, derived_state_.dJzdx_
    );
}

void Model::fdJrzdx(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    // dJrzdrz       nJ x nz        x nztrue
    // drzdx         nz x nx_solver
    // dJzdx         nJ x nx_solver (output buffer, shared with fdJzdx)
    if (!nz)
        return;

    derived_state_.dJzdx_.assign(nJ * nx_solver, 0.0);

    fdJrzdrz(ie, nroots, t, x, edata);
    fdrzdx(ie, t, x);

    set_nan_to_zero(derived_state_.dJrzdrz_);
    set_nan_to_zero(derived_state_.drzdx_);
    add_measured_event_objective_terms(
        ie, nroots, edata, nx_solver,
        {{&derived_state_.dJrzdrz_, &derived_state_.drzdx_}},
        derived_state_.dJzdx_
    );
}

void Model::add_measured_event_objective_terms(
    int const ie, int const nroots, ExpData const& edata, int const ncols,
    std::initializer_list<
        std::pair<std::vector<realtype> const*, std::vector<realtype> const*>>
        terms,
    std::vector<realtype>& out
) {
    for (int izt = 0; izt < nztrue; ++izt) {
        if (z2event_.at(izt) != ie
            || !edata.is_set_event_measurement(nroots, izt))
            continue;

        for (auto const& [dJdo, dodv] : terms) {
            amici_dgemm(
                BLASLayout::colMajor, BLASTranspose::noTrans,
                BLASTranspose::noTrans, nJ, ncols, nz, 1.0,
                &dJdo->at(izt * nz * nJ), nJ, dodv->data(), nz, 1.0, out.data(),
                nJ
            );
        }
    }
}

void Model::fdJrzdrz(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;

    derived_state_.dJrzdrz_.assign(nztrue * nz * nJ, 0.0);

    frz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (edata.is_set_event_measurement(nroots, iztrue)) {
            fdJrzdrz(
                &derived_state_.dJrzdrz_.at(iztrue * nz * nJ), iztrue,
                state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.rz_.data(), derived_state_.sigmaz_.data()
            );
            if (always_check_finite_) {
                check_finite(
                    gsl::span<realtype>(
                        &derived_state_.dJrzdrz_.at(iztrue * nz * nJ), nz * nJ
                    ),
                    ModelQuantity::dJrzdrz, nz
                );
            }
        }
    }
}

void Model::fdJrzdsigmaz(
    int const ie, int const nroots, realtype const t, AmiVector const& x,
    ExpData const& edata
) {
    if (!nz)
        return;

    derived_state_.dJrzdsigmaz_.assign(nztrue * nz * nJ, 0.0);

    frz(ie, t, x);
    fsigmaz(ie, nroots, t, &edata);

    for (int iztrue = 0; iztrue < nztrue; iztrue++) {
        if (edata.is_set_event_measurement(nroots, iztrue)) {
            fdJrzdsigmaz(
                &derived_state_.dJrzdsigmaz_.at(iztrue * nz * nJ), iztrue,
                state_.unscaled_parameters.data(),
                state_.fixed_parameters.data(), state_.ws.data(),
                derived_state_.rz_.data(), derived_state_.sigmaz_.data()
            );
            if (always_check_finite_) {
                check_finite(
                    gsl::span<realtype>(
                        &derived_state_.dJrzdsigmaz_.at(iztrue * nz * nJ),
                        nz * nJ
                    ),
                    ModelQuantity::dJrzdsigmaz, nz
                );
            }
        }
    }
}

void Model::fspl(realtype const t) {
    for (int ispl = 0; ispl < nspl; ispl++)
        derived_state_.spl_[ispl] = splines_[ispl].get_value(t);
}

void Model::fsspl(realtype const t) {
    derived_state_.sspl_.zero();
    realtype* sspl_data = derived_state_.sspl_.data();
    for (int ip = 0; ip < nplist(); ip++) {
        for (int ispl = 0; ispl < nspl; ispl++)
            sspl_data[ispl + nspl * plist(ip)] = splines_[ispl].get_sensitivity(
                t, ip, derived_state_.spl_[ispl]
            );
    }
}

namespace {
/** Whether `a` and the first `a.size()` elements of `b` are bitwise equal */
bool bitwise_equal(std::vector<realtype> const& a, realtype const* b) {
    return a.empty()
           || std::memcmp(a.data(), b, a.size() * sizeof(realtype)) == 0;
}
} // namespace

void Model::fw(realtype const t, realtype const* x, bool include_static) {
    // w (and the spline values) only depend on t, x, and the constants. Skip
    //  re-evaluating the dynamic expressions for the same inputs, e.g., in
    //  the nonlinear-solver iterations of the backward problem and for its
    //  quadratures, where the forward state is the same.
    auto& inputs = derived_state_.w_inputs_;
    if (include_static) {
        // e.g., the forward right-hand side; not worth the comparison
        inputs.valid = false;
    } else if (
        inputs.valid && inputs.t == t && bitwise_equal(inputs.x, x)
        && bitwise_equal(inputs.p, state_.unscaled_parameters.data())
        && bitwise_equal(inputs.k, state_.fixed_parameters.data())
        && bitwise_equal(inputs.ws, state_.ws.data())
        && bitwise_equal(inputs.h, state_.h.data())
        && bitwise_equal(inputs.tcl, state_.total_cl.data())
    ) {
        return;
    }

    if (include_static) {
        std::ranges::fill(derived_state_.w_, 0.0);
    }
    fspl(t);
    fw(derived_state_.w_.data(), t, x, state_.unscaled_parameters.data(),
       state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
       state_.total_cl.data(), derived_state_.spl_.data(), include_static);

    if (always_check_finite_) {
        check_finite(derived_state_.w_, ModelQuantity::w, t);
    }

    if (!include_static) {
        inputs.valid = true;
        inputs.t = t;
        inputs.x.assign(x, x + nx_solver);
        inputs.p = state_.unscaled_parameters;
        inputs.k = state_.fixed_parameters;
        inputs.ws = state_.ws;
        inputs.h = state_.h;
        inputs.tcl = state_.total_cl;
    }
}

void Model::fdwdp_partial(
    realtype const t, realtype const* x, bool const include_static
) {
    if (!nw)
        return;

    fw(t, x, include_static);
    if (!ndwdp)
        return;
    fsspl(t);
    fdwdw(t, x, include_static);
    if (include_static) {
        derived_state_.dwdp_hierarchical_.at(0).zero();
        fdwdp_colptrs(derived_state_.dwdp_hierarchical_.at(0));
        fdwdp_rowvals(derived_state_.dwdp_hierarchical_.at(0));
    }
    fdwdp(
        derived_state_.dwdp_hierarchical_.at(0).data(), t, x,
        state_.unscaled_parameters.data(), state_.fixed_parameters.data(),
        state_.ws.data(), state_.sws.data(), state_.h.data(),
        derived_state_.w_.data(), state_.total_cl.data(),
        state_.stotal_cl.data(), derived_state_.spl_.data(),
        derived_state_.sspl_.data(), include_static
    );
}

void Model::add_vector_dwdp_product(
    gsl::span<realtype> c, gsl::span<realtype> v
) {
    if (!nw || !ndwdp)
        return;

    // dwdp = sum_{k=0}^{w_recursion_depth} dwdw^k * dwdp_partial, hence
    //  v^T * dwdp = (sum_k (dwdw^T)^k * v)^T * dwdp_partial.
    apply_dwdw_chain_transposed(v, w_recursion_depth);
    derived_state_.dwdp_hierarchical_.at(0).transpose_multiply(
        c, v, state_.plist, w_in_xdot()
    );
}

void Model::add_vector_dwdx_product(
    gsl::span<realtype> c, gsl::span<realtype> v
) {
    auto const& dwdx_partial = derived_state_.dwdx_hierarchical_.at(0);
    if (!nw || !dwdx_partial.data() || !dwdx_partial.capacity())
        return;

    // As for dwdp, see add_vector_dwdp_product. Time-independent expressions
    //  don't depend on x, and only depend on other time-independent
    //  expressions. Therefore, only chains through dynamic expressions
    //  contribute, as in fdwdx.
    apply_dwdw_chain_transposed(v, dwdx_recursion_depth());
    dwdx_partial.transpose_multiply(c, v, {}, w_in_xdot());
}

void Model::apply_dwdw_chain_transposed(
    gsl::span<realtype> v, int const depth
) {
    // Accumulate the sum in `v`; `term` holds (dwdw^T)^k * v.
    // As with sparse matrix products, derivatives of expressions that `xdot`
    //  does not depend on are not used, even if they are not finite. All
    //  other derivatives are used, also where the vector is zero: if one of
    //  them is not finite, neither is the result.
    if (depth == 0)
        return;
    auto const use_rows = w_in_xdot();
    auto& term = derived_state_.w_vector_tmp_;
    auto& next_term = derived_state_.w_vector_tmp2_;
    std::ranges::copy(v, term.begin());
    for (int irecursion = 1; irecursion <= depth; irecursion++) {
        std::ranges::fill(next_term, 0.0);
        derived_state_.dwdw_.transpose_multiply(next_term, term, {}, use_rows);
        std::ranges::transform(v, next_term, v.begin(), std::plus<>{});
        std::swap(term, next_term);
    }
}

gsl::span<char const> Model::w_in_xdot() {
    auto& in_xdot = derived_state_.w_in_xdot_;
    if (!in_xdot.empty() || !nw)
        return in_xdot;

    auto const& dxdotdw = derived_state_.dxdotdw_;
    auto const& dwdw = derived_state_.dwdw_;
    auto const pattern_is_set = [](SUNMatrixWrapper const& m) {
        return m.num_nonzeros() == m.capacity();
    };
    if (!pattern_is_set(dxdotdw) || !pattern_is_set(dwdw))
        return {};

    in_xdot.assign(nw, 0);
    // Column `iw` of dxdotdw is empty unless `xdot` depends on expression
    //  `iw` directly.
    if (dxdotdw.capacity()) {
        for (int iw = 0; iw < nw; ++iw) {
            in_xdot[iw]
                = dxdotdw.get_indexptr(iw + 1) > dxdotdw.get_indexptr(iw);
        }
    }
    // Column `iw` of dwdw lists the expressions that depend on expression
    //  `iw`. Repeat until no expression is added.
    for (bool changed = dwdw.capacity() > 0; changed;) {
        changed = false;
        for (int iw = nw - 1; iw >= 0; --iw) {
            auto const idx_next_col = dwdw.get_indexptr(iw + 1);
            for (auto idx = dwdw.get_indexptr(iw);
                 !in_xdot[iw] && idx < idx_next_col; ++idx) {
                if (in_xdot[dwdw.get_indexval(idx)]) {
                    in_xdot[iw] = 1;
                    changed = true;
                }
            }
        }
    }
    return in_xdot;
}

void Model::fdwdp(realtype const t, realtype const* x, bool include_static) {
    if (!nw)
        return;

    fdwdp_partial(t, x, include_static);
    derived_state_.dwdp_.zero();
    if (!ndwdp)
        return;

    for (int irecursion = 1; irecursion <= w_recursion_depth; irecursion++) {
        derived_state_.dwdw_.sparse_multiply(
            derived_state_.dwdp_hierarchical_.at(irecursion),
            derived_state_.dwdp_hierarchical_.at(irecursion - 1)
        );
    }
    derived_state_.dwdp_.sparse_sum(derived_state_.dwdp_hierarchical_);

    if (always_check_finite_) {
        check_finite(derived_state_.dwdp_, ModelQuantity::dwdp, t);
    }
}

void Model::fdwdx_partial(
    realtype const t, realtype const* x, bool const include_static
) {
    // NOTE: (at least) Model_{ODE,DAE}::fJSparse rely on `fw` and `fdwdw`
    //  being called from here. They need to be executed even if nx_solver==0.
    if (!nw)
        return;

    fw(t, x, include_static);
    fdwdw(t, x, include_static);

    auto&& dwdx_hierarchical_0 = derived_state_.dwdx_hierarchical_.at(0);
    if (!dwdx_hierarchical_0.data() || !dwdx_hierarchical_0.capacity())
        return;

    if (include_static) {
        dwdx_hierarchical_0.zero();
        fdwdx_colptrs(dwdx_hierarchical_0);
        fdwdx_rowvals(dwdx_hierarchical_0);
    }
    fdwdx(
        dwdx_hierarchical_0.data(), t, x, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
        derived_state_.w_.data(), state_.total_cl.data(),
        derived_state_.spl_.data(), include_static
    );
}

void Model::fdwdx(realtype const t, realtype const* x, bool include_static) {
    if (!nw)
        return;

    fdwdx_partial(t, x, include_static);
    derived_state_.dwdx_.zero();

    auto&& dwdx_hierarchical_0 = derived_state_.dwdx_hierarchical_.at(0);
    if (!dwdx_hierarchical_0.data() || !dwdx_hierarchical_0.capacity())
        return;

    // Time-independent expressions don't depend on x, and only depend on
    // other time-independent expressions. Therefore, only chains through
    // dynamic expressions contribute.
    for (int irecursion = 1; irecursion <= dwdx_recursion_depth();
         irecursion++) {
        derived_state_.dwdw_.sparse_multiply(
            derived_state_.dwdx_hierarchical_.at(irecursion),
            derived_state_.dwdx_hierarchical_.at(irecursion - 1)
        );
    }
    derived_state_.dwdx_.sparse_sum(derived_state_.dwdx_hierarchical_);

    if (always_check_finite_) {
        check_finite(derived_state_.dwdx_, ModelQuantity::dwdx, t);
    }
}

void Model::fdwdw(realtype const t, realtype const* x, bool include_static) {
    if (!ndwdw)
        return;

    if (include_static) {
        derived_state_.dwdw_.zero();
        fdwdw_colptrs(derived_state_.dwdw_);
        fdwdw_rowvals(derived_state_.dwdw_);
    }

    fdwdw(
        derived_state_.dwdw_.data(), t, x, state_.unscaled_parameters.data(),
        state_.fixed_parameters.data(), state_.ws.data(), state_.h.data(),
        derived_state_.w_.data(), state_.total_cl.data(), include_static
    );

    if (always_check_finite_) {
        check_finite(derived_state_.dwdw_, ModelQuantity::dwdw, t);
    }
}

void Model::fx_rdata(
    realtype* x_rdata, realtype const* x_solver, realtype const* /*tcl*/,
    realtype const* /*p*/, realtype const* /*k*/, realtype const* /*ws*/
) {
    if (nx_solver != nx_rdata)
        throw AmiException(
            "A model that has differing nx_solver and nx_rdata needs "
            "to implement its own fx_rdata"
        );
    std::copy_n(x_solver, nx_solver, x_rdata);
}

void Model::fsx_rdata(
    realtype* sx_rdata, realtype const* sx_solver, realtype const* stcl,
    realtype const* p, realtype const* k, realtype const* ws,
    realtype const* dwsdp, realtype const* x_solver, realtype const* tcl,
    int const ip
) {
    if (nx_solver == nx_rdata) {
        std::copy_n(sx_solver, nx_solver, sx_rdata);
        return;
    }

    // sx_rdata = dx_rdata/dx_solver * sx_solver
    //             + dx_rdata/d_tcl * stcl + dxrdata/dp

    // 1) sx_rdata(nx_rdata, 1) = dx_rdatadp
    std::fill_n(sx_rdata, nx_rdata, 0.0);
    fdx_rdatadp(sx_rdata, x_solver, tcl, p, k, ws, dwsdp, ip);

    // the following could be moved to the calling function, as it's independent
    //  of `ip`

    // 2) sx_rdata(nx_rdata, 1) +=
    //          dx_rdata/dx_solver(nx_rdata,nx_solver) * sx_solver(nx_solver, 1)
    derived_state_.dx_rdatadx_solver.zero();
    fdx_rdatadx_solver(
        derived_state_.dx_rdatadx_solver.data(), x_solver, tcl, p, k, ws
    );
    fdx_rdatadx_solver_colptrs(derived_state_.dx_rdatadx_solver);
    fdx_rdatadx_solver_rowvals(derived_state_.dx_rdatadx_solver);
    derived_state_.dx_rdatadx_solver.multiply(
        gsl::make_span(sx_rdata, nx_rdata), gsl::make_span(sx_solver, nx_solver)
    );

    // 3) sx_rdata(nx_rdata, 1) += dx_rdata/d_tcl(nx_rdata,ntcl) * stcl
    derived_state_.dx_rdatadtcl.zero();
    fdx_rdatadtcl(derived_state_.dx_rdatadtcl.data(), x_solver, tcl, p, k, ws);
    fdx_rdatadtcl_colptrs(derived_state_.dx_rdatadtcl);
    fdx_rdatadtcl_rowvals(derived_state_.dx_rdatadtcl);
    derived_state_.dx_rdatadtcl.multiply(
        gsl::make_span(sx_rdata, nx_rdata),
        gsl::make_span(stcl, (nx_rdata - nx_solver))
    );
}

void Model::fx_solver(realtype* x_solver, realtype const* x_rdata) {
    if (nx_solver != nx_rdata)
        throw AmiException(
            "A model that has differing nx_solver and nx_rdata needs "
            "to implement its own fx_solver"
        );
    std::copy_n(x_rdata, nx_rdata, x_solver);
}

void Model::fsx_solver(realtype* sx_solver, realtype const* sx_rdata) {
    /* for the moment we do not need an implementation of fsx_solver as
     * we can simply reuse fx_solver and replace states by their
     * sensitivities */
    fx_solver(sx_solver, sx_rdata);
}

void Model::ftotal_cl(
    realtype* /*total_cl*/, realtype const* /*x_rdata*/, realtype const* /*p*/,
    realtype const* /*k*/, realtype const* /*ws*/
) {
    if (nx_solver != nx_rdata)
        throw AmiException(
            "A model that has differing nx_solver and nx_rdata needs "
            "to implement its own ftotal_cl"
        );
}

void Model::fstotal_cl(
    realtype* stotal_cl, realtype const* sx_rdata, int const ip,
    realtype const* x_rdata, realtype const* p, realtype const* k,
    realtype const* ws, realtype const* dwsdp, realtype const* tcl
) {
    if (nx_solver == nx_rdata)
        return;

    // stotal_cl(ncl,1) =
    //            dtotal_cl/dp(ncl,1)
    //          + dtotal_cl/dx_rdata(ncl,nx_rdata) * sx_rdata(nx_rdata,1)

    // 1) stotal_cl = dtotal_cl/dp
    std::fill_n(stotal_cl, ncl(), 0.0);
    fdtotal_cldp(stotal_cl, x_rdata, p, k, ws, dwsdp, ip);

    // 2) stotal_cl += dtotal_cl/dx_rdata(ncl,nx_rdata) * sx_rdata(nx_rdata,1)
    derived_state_.dtotal_cldx_rdata.zero();
    fdtotal_cldx_rdata(
        derived_state_.dtotal_cldx_rdata.data(), x_rdata, p, k, ws, tcl
    );
    fdtotal_cldx_rdata_colptrs(derived_state_.dtotal_cldx_rdata);
    fdtotal_cldx_rdata_rowvals(derived_state_.dtotal_cldx_rdata);
    derived_state_.dtotal_cldx_rdata.multiply(
        gsl::make_span(stotal_cl, ncl()), gsl::make_span(sx_rdata, nx_rdata)
    );
}

std::vector<double> Model::get_trigger_timepoints() const {
    std::vector<double> trigger_timepoints(explicit_roots_.size(), 0.0);
    // collect keys from state_independent_events_ which are the trigger
    // timepoints
    auto it = trigger_timepoints.begin();
    for (auto const& kv : explicit_roots_) {
        *(it++) = kv.first;
    }
    std::ranges::sort(trigger_timepoints);
    return trigger_timepoints;
}

void Model::set_steadystate_mask(std::vector<realtype> const& mask) {
    if (mask.empty()) {
        steadystate_mask_.clear();
        return;
    }

    if (gsl::narrow<int>(mask.size()) != nx_solver)
        throw AmiException(
            "Steadystate mask has wrong size: %d, expected %d",
            gsl::narrow<int>(mask.size()), nx_solver
        );

    steadystate_mask_ = mask;
}

const_N_Vector Model::compute_x_pos(const_N_Vector x) {
    if (any_state_non_negative_) {
        for (int ix = 0; ix < derived_state_.x_pos_tmp_.size(); ++ix) {
            derived_state_.x_pos_tmp_.at(ix)
                = (state_is_non_negative_.at(ix) && NV_Ith_S(x, ix) < 0)
                      ? 0
                      : NV_Ith_S(x, ix);
        }
        return derived_state_.x_pos_tmp_.get_nvector();
    }

    return x;
}

realtype const* Model::compute_x_pos(AmiVector const& x) {
    if (any_state_non_negative_) {
        compute_x_pos(x.get_nvector());
        return derived_state_.x_pos_tmp_.data();
    }
    return x.data();
}

void Model::set_reinitialization_state_idxs(std::vector<int> const& idxs) {
    for (auto idx : idxs) {
        if (idx < 0 || idx >= nx_rdata)
            throw AmiException("Invalid state index given: %d", idx);
    }

    simulation_parameters_.reinitialization_state_idxs_sim = idxs;
}

std::vector<int> const& Model::get_reinitialization_state_idxs() const {
    return simulation_parameters_.reinitialization_state_idxs_sim;
}

SUNMatrixWrapper const& Model::get_dxdotdp_full() const {
    return derived_state_.dxdotdp_full;
}

} // namespace amici
