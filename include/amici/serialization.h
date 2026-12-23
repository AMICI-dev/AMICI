#ifndef AMICI_SERIALIZATION_H
#define AMICI_SERIALIZATION_H

#include "amici/model.h"
#include "amici/rdata.h"
#include "amici/solver.h"
#include "amici/solver_cvodes.h"
#include "amici/vector.h"

#include <chrono>
#include <optional>

#include <boost/archive/binary_iarchive.hpp>
#include <boost/archive/binary_oarchive.hpp>
#include <boost/archive/text_iarchive.hpp>
#include <boost/archive/text_oarchive.hpp>
#include <boost/iostreams/device/back_inserter.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/serialization/array.hpp>
#include <boost/serialization/map.hpp>
#include <boost/serialization/vector.hpp>

/**
 * @file serialization.h Helper functions and forward declarations for
 * boost::serialization
 *
 * FIXME: Many of the serialization functions seem to be outdated and miss
 * some fields.
 */
namespace boost {
namespace serialization {

/**
 * @brief Serialize a raw array to a boost archive
 *
 * @param ar archive
 * @param p Pointer to array
 * @param size Size of p
 */
template <class Archive, typename T>
void archive_vector(Archive& ar, T** p, int size) {
    if (Archive::is_loading::value) {
        if (*p != nullptr)
            delete[] *p;
        ar & size;
        *p = size ? new T[size] : nullptr;
    } else {
        size = *p == nullptr ? 0 : size;
        ar & size;
    }
    ar& make_array<T>(*p, size);
}

#ifndef EXHALE_DOXYGEN_SHOULD_SKIP_THIS
/**
 * @brief Serialize a std::optional to a boost archive
 *
 * @param ar Archive
 * @param o Optional to serialize
 */
template <class Archive, class T>
void serialize_optional(Archive& ar, std::optional<T>& o) {
    bool has_value = o.has_value();
    ar & has_value;
    if (!has_value) {
        o.reset();
        return;
    }
    T value = o.value_or(T{});
    ar & value;
    o = value;
}

/**
 * @brief Serialize amici::SteadyStateOptions to a boost archive
 *
 * @param ar Archive
 * @param o Options to serialize
 */
template <class Archive>
void serialize(
    Archive& ar, amici::SteadyStateOptions& o, unsigned int const /*version*/
) {
    ar & o.newton_max_steps;
    ar & o.newton_damping_factor_mode;
    ar & o.newton_damping_factor_lower_bound;
    ar & o.tol_factor;
    serialize_optional(ar, o.atol);
    serialize_optional(ar, o.rtol);
    ar & o.tol_sensi_factor;
    serialize_optional(ar, o.atol_sensi);
    serialize_optional(ar, o.rtol_sensi);
    ar & o.newton_step_check;
    ar & o.sensi_check;
}

/**
 * @brief Serialize amici::Solver to boost archive
 *
 * @param ar Archive
 * @param s Solver instance to serialize
 */
template <class Archive>
void serialize(Archive& ar, amici::Solver& s, unsigned int const /*version*/) {
    ar & s.sensi_;
    ar & s.atol_;
    ar & s.rtol_;
    ar & s.atolB_;
    ar & s.rtolB_;
    ar & s.atol_fsa_;
    ar & s.rtol_fsa_;
    ar & s.quad_atol_;
    ar & s.quad_rtol_;
    ar & s.ss_options_;
    ar & s.maxsteps_;
    ar & s.maxstepsB_;
    ar & s.ism_;
    ar & s.sensi_meth_;
    ar & s.linsol_;
    ar & s.interp_type_;
    ar & s.lmm_;
    ar & s.iter_;
    ar & s.stldet_;
    ar & s.ordering_;
    ar & s.cpu_time_;
    ar & s.cpu_time_b_;
    ar & s.rdata_mode_;
    ar & s.maxtime_;
    ar & s.max_conv_fails_;
    ar & s.max_nonlin_iters_;
    ar & s.constraints_;
    ar & s.max_step_size_;
}

/**
 * @brief Serialize std::chrono::duration to boost archive
 *
 * @param ar Archive
 * @param d Duration
 */
template <class Archive, class Period, class Rep>
void serialize(
    Archive& ar, std::chrono::duration<Period, Rep>& d,
    unsigned int const /*version*/
) {
    Period tmp_period;
    if (Archive::is_loading::value) {
        ar & tmp_period;
        d = std::chrono::duration<Period, Rep>(tmp_period);
    } else {
        tmp_period = d.count();
        ar & tmp_period;
    }
}

/**
 * @brief Serialize amici::CVodeSolver to boost archive
 *
 * @param ar Archive
 * @param s Solver instance to serialize
 */
template <class Archive>
void serialize(
    Archive& ar, amici::CVodeSolver& s, unsigned int const /*version*/
) {
    ar& static_cast<amici::Solver&>(s);
}

/**
 * @brief Serialize amici::Model to boost archive
 *
 * @param ar Archive
 * @param m Model instance to serialize
 */
template <class Archive>
void serialize(Archive& ar, amici::Model& m, unsigned int const /*version*/) {
    ar& dynamic_cast<amici::ModelDimensions&>(m);
    ar & m.simulation_parameters_;
    ar & m.o2_mode_;
    ar & m.z2event_;
    ar & m.id_list_;
    ar & m.state_.h;
    ar & m.state_.unscaled_parameters;
    ar & m.state_.fixed_parameters;
    ar & m.state_.plist;
    ar & m.x0data_;
    ar & m.sx0data_;
    ar & m.nmaxevent_;
    ar & m.state_is_non_negative_;
    ar & m.min_sigma_;
    ar & m.sigma_res_;
    ar & m.steadystate_computation_mode_;
    ar & m.steadystate_sensitivity_mode_;
    ar & m.explicit_roots_;
    ar & m.steadystate_mask_;
}

/**
 * @brief Serialize amici::SimulationParameters to boost archive
 *
 * @param ar Archive
 * @param s amici::SimulationParameters instance to serialize
 */
template <class Archive>
void serialize(
    Archive& ar, amici::SimulationParameters& s, unsigned int const /*version*/
) {
    ar & s.fixed_parameters;
    ar & s.fixed_parameters_pre_equilibration;
    ar & s.fixed_parameters_presimulation;
    ar & s.free_parameters;
    ar & s.x0;
    ar & s.sx0;
    ar & s.pscale;
    ar & s.plist;
    ar & s.timepoints;
    // for some reason, serializing NAN fails
    if (Archive::is_loading::value) {
        bool tstart_preeq_is_nan;
        ar & tstart_preeq_is_nan;
        if (tstart_preeq_is_nan) {
            s.t_start_preeq = std::numeric_limits<amici::realtype>::quiet_NaN();
        } else {
            ar & s.t_start_preeq;
        }
    } else {
        bool tstart_preeq_is_nan = std::isnan(s.t_start_preeq);
        ar & tstart_preeq_is_nan;
        if (!tstart_preeq_is_nan) {
            ar & s.t_start_preeq;
        }
    }
    ar & s.t_start;
    ar & s.t_presim;
    ar & s.reinitialize_fixed_parameter_initial_states;
}

/**
 * @brief Serialize amici::ReturnData to boost archive
 *
 * @param ar Archive
 * @param r ReturnData instance to serialize
 */

template <class Archive>
void serialize(
    Archive& ar, amici::ReturnData& r, unsigned int const /*version*/
) {
    ar& dynamic_cast<amici::ModelDimensions&>(r);
    ar & r.id;
    ar & r.nx_rdata;
    ar & r.nxtrue_rdata;
    ar & r.nplist;
    ar & r.nmaxevent;
    ar & r.nt;
    ar & r.newton_maxsteps;
    ar & r.pscale;
    ar & r.o2mode;
    ar & r.sensi;
    ar & r.sensi_meth;
    ar & r.quadratic_llh;

    ar & r.ts;
    ar & r.xdot;
    ar & r.J;
    ar & r.w;
    ar & r.z & r.sigmaz;
    ar & r.sz & r.ssigmaz;
    ar & r.rz;
    ar & r.srz;
    ar & r.s2rz;
    ar & r.x;
    ar & r.sx;
    ar & r.y & r.sigmay;
    ar & r.sy & r.ssigmay;

    ar & r.numsteps;
    ar & r.numsteps_b;
    ar & r.num_rhs_evals;
    ar & r.num_rhs_evals_b;
    ar & r.num_err_test_fails;
    ar & r.num_err_test_fails_b;
    ar & r.num_non_lin_solv_conv_fails;
    ar & r.num_non_lin_solv_conv_fails_b;
    ar & r.order;
    ar & r.cpu_time;
    ar & r.cpu_time_b;
    ar & r.cpu_time_total;
    ar & r.preeq_cpu_time;
    ar & r.preeq_cpu_time_b;
    ar & r.preeq_status;
    ar & r.preeq_numsteps;
    ar & r.preeq_wrms;
    ar & r.preeq_t;
    ar & r.posteq_cpu_time;
    ar & r.posteq_cpu_time_b;
    ar & r.posteq_status;
    ar & r.posteq_numsteps;
    ar & r.posteq_wrms;
    ar & r.posteq_t;
    ar & r.x0;
    ar & r.sx0;
    ar & r.llh;
    ar & r.chi2;
    ar & r.sllh;
    ar & r.s2llh;
    ar & r.status;
}

/**
 * @brief Serialize amici::ModelDimensions to boost archive
 *
 * @param ar Archive
 * @param m ModelDimensions instance to serialize
 */

template <class Archive>
void serialize(
    Archive& ar, amici::ModelDimensions& m, unsigned int const /*version*/
) {
    ar & m.nx_rdata;
    ar & m.nxtrue_rdata;
    ar & m.nx_solver;
    ar & m.nxtrue_solver;
    ar & m.nx_reinit;
    ar & m.np;
    ar & m.nk;
    ar & m.ny;
    ar & m.nytrue;
    ar & m.nz;
    ar & m.nztrue;
    ar & m.ne;
    ar & m.ne_solver;
    ar & m.nspl;
    ar & m.nw;
    ar & m.ndwdx;
    ar & m.ndwdp;
    ar & m.ndwdw;
    ar & m.ndxdotdw;
    ar & m.ndJydy;
    ar & m.ndJydsigmay;
    ar & m.ndsigmaydy;
    ar & m.ndydx;
    ar & m.ndydp;
    ar & m.ndsigmaydp;
    ar & m.nnz;
    ar & m.nJ;
    ar & m.ubw;
    ar & m.lbw;
}

/**
 * @brief Serialize AmiVector to a boost archive
 *
 * NOTE: The deserialized AmiVector/NVector will not have a valid SUNContext.
 *  This needs to be set afterwards.
 *
 * @param ar archive
 * @param v AmiVector
 */
template <class Archive>
void serialize(
    Archive& ar, amici::AmiVector& v, unsigned int const /*version*/
) {
    if (Archive::is_loading::value) {
        std::vector<amici::realtype> tmp;
        ar & tmp;
        sundials::Context sunctx;
        v = amici::AmiVector(tmp, sunctx);
        v.set_ctx(sunctx);
    } else {
        auto tmp = v.get_vector();
        ar & tmp;
    }
}
#endif
} // namespace serialization
} // namespace boost

namespace amici {

/**
 * @brief Serialize object to char array
 *
 * @param data input object
 * @param size maximum char length
 *
 * @return The object serialized as char
 */
template <typename T> char* serialize_to_char(T const& data, int* size) {

    try {
        std::string serialized;
        ::boost::iostreams::back_insert_device<std::string> inserter(
            serialized
        );
        ::boost::iostreams::stream<
            ::boost::iostreams::back_insert_device<std::string>>
            s(inserter);
        ::boost::archive::binary_oarchive oar(s);
        oar << data;
        s.flush();

        auto charBuffer = new char[serialized.size()];
        memcpy(charBuffer, serialized.data(), serialized.size());

        if (size)
            *size = serialized.size();

        return charBuffer;
    } catch (boost::archive::archive_exception const& e) {
        throw AmiException("Serialization to char failed: %s", e.what());
    }
}

/**
 * @brief Deserialize object that has been serialized using serializeToChar
 *
 * @param buffer serialized object
 * @param size length of buffer
 *
 * @return The deserialized object
 */

template <typename T>
T deserialize_from_char(char const* buffer, int const size) {
    namespace ba = ::boost::archive;
    namespace bio = ::boost::iostreams;

    bio::basic_array_source<char> device(buffer, size);
    bio::stream<bio::basic_array_source<char>> s(device);

    T data;

    try {
        // archive must be destroyed BEFORE returning
        ba::binary_iarchive iar(s);
        iar >> data;
    } catch (ba::archive_exception const& e) {
        throw AmiException("Deserialization from char failed: %s", e.what());
    }
    return data;
}

/**
 * @brief Serialize object to string
 *
 * @param data input object
 *
 * @return The object serialized as string
 */

template <typename T> std::string serialize_to_string(T const& data) {
    namespace ba = ::boost::archive;
    namespace bio = ::boost::iostreams;

    std::string serialized;
    bio::back_insert_device<std::string> inserter(serialized);
    bio::stream<bio::back_insert_device<std::string>> os(inserter);

    try {
        // archive must be destroyed BEFORE returning
        ba::binary_oarchive oar(os);
        oar << data;
    } catch (ba::archive_exception const& e) {
        throw AmiException("Serialization to string failed: %s", e.what());
    }

    return serialized;
}

/**
 * @brief Serialize object to std::vector<char>
 *
 * @param data input object
 *
 * @return The object serialized as std::vector<char>
 */

template <typename T> std::vector<char> serialize_to_std_vec(T const& data) {
    namespace ba = ::boost::archive;
    namespace bio = ::boost::iostreams;

    std::vector<char> buffer;
    bio::stream<bio::back_insert_device<std::vector<char>>> os(buffer);

    try {
        // archive must be destroyed BEFORE returning
        ba::binary_oarchive oar(os);
        oar << data;
    } catch (ba::archive_exception const& e) {
        throw AmiException("Serialization to std::vector failed: %s", e.what());
    }

    return buffer;
}

/**
 * @brief Deserialize object that has been serialized using serializeToString
 *
 * @param serialized serialized object
 *
 * @return The deserialized object
 */

template <typename T> T deserialize_from_string(std::string const& serialized) {
    namespace ba = ::boost::archive;
    namespace bio = ::boost::iostreams;

    bio::basic_array_source<char> device(serialized.data(), serialized.size());
    bio::stream<bio::basic_array_source<char>> os(device);
    T deserialized;

    try {
        // archive must be destroyed BEFORE returning
        ba::binary_iarchive iar(os);
        iar >> deserialized;
    } catch (ba::archive_exception const& e) {
        throw AmiException(
            "Deserialization from std::string failed: %s", e.what()
        );
    }

    return deserialized;
}

} // namespace amici
#endif // AMICI_SERIALIZATION_H
