%define DOCSTRING
"""
Core C++ bindings

This module encompasses the complete public C++ API of AMICI, which was
exposed via swig. All functions listed here are directly accessible in the
main amici package, i.e., :py:class:`amici.amici.ExpData` is available as
``amici.ExpData``.
Usage of functions and classes from the base ``amici`` package is
generally recommended as they often include convenience wrappers that avoid
common pitfalls when accessing C++ types from python and implement some
nonstandard type conversions.
"""
%enddef
%module (docstring=DOCSTRING) amici

// typemaps for docstrings
%typemap(doctype) std::unique_ptr< amici::ExpData >::pointer "ExpData";
%typemap(doctype) std::unique_ptr< amici::Model > "ModelPtr";
%typemap(doctype) std::unique_ptr< amici::Solver > "SolverPtr";
%typemap(doctype) std::vector< amici::realtype,std::allocator< amici::realtype > > "DoubleVector";
%typemap(doctype) std::vector< double,std::allocator< double > > "DoubleVector";
%typemap(doctype) std::vector< int,std::allocator< int > > "IntVector";
%typemap(doctype) std::vector< amici::ParameterScaling,std::allocator< amici::ParameterScaling > > "ParameterScalingVector";
%typemap(doctype) std::vector< std::string,std::allocator< std::string > > "StringVector";
%typemap(doctype) std::vector< bool,std::allocator< bool > > "BoolVector";
%typemap(doctype) std::map< std::string,amici::realtype,std::less< std::string >, std::allocator< std::pair< std::string const,amici::realtype > > > "StringDoubleMap";
%typemap(doctype) std::vector< amici::ExpData *,std::allocator< amici::ExpData * > > "ExpDataPtrVector";
%typemap(doctype) std::vector< std::unique_ptr< amici::ReturnData >,std::allocator< std::unique_ptr< amici::ReturnData > > > "Iterable[ReturnData]";
%typemap(doctype) void "None";
%typemap(doctype) amici::InternalSensitivityMethod "InternalSensitivityMethod";
%typemap(doctype) amici::InterpolationType "InterpolationType";
%typemap(doctype) amici::LinearMultistepMethod "LinearMultistepMethod";
%typemap(doctype) amici::LinearSolver "LinearSolver";
%typemap(doctype) amici::Model * "Model";
%typemap(doctype) amici::Model const * "Model";
%typemap(doctype) amici::NewtonDampingFactorMode "NewtonDampingFactorMode";
%typemap(doctype) amici::NoiseDistribution "NoiseDistribution";
%typemap(doctype) amici::NonlinearSolverIteration "NonlinearSolverIteration";
%typemap(doctype) amici::RDataReporting "RDataReporting";
%typemap(doctype) amici::SensitivityMethod "SensitivityMethod";
%typemap(doctype) amici::SensitivityOrder "SensitivityOrder";
%typemap(doctype) amici::Solver * "Solver";
%typemap(doctype) amici::SteadyStateSensitivityMode "SteadyStateSensitivityMode";
%typemap(doctype) amici::realtype "float";
%typemap(doctype) DoubleVector "numpy.ndarray";
%typemap(doctype) IntVector "list[int]";
%typemap(doctype) std::pair< size_t,size_t > "tuple[int, int]";
%typemap(doctype) std::string "str";
%typemap(doctype) std::string const & "str";
%typemap(doctype) std::unique_ptr< amici::ExpData >   "ExpData";
%typemap(doctype) std::unique_ptr< amici::ReturnData > "ReturnData";
%typemap(doctype) size_t "int";


// Typemap to support returning std::span<const std::string_view>
// as Python tuple
// Currently, the strings are copied; if performance becomes an issue,
// we can see if we can return views into existing memory.
// At least for the model entity IDs/names, there is no risk of dangling
// pointers as long as the shared object is not unloaded.
%include <std_string.i>

%typemap(out) std::span<const std::string_view> {
    PyObject *tuple = PyTuple_New((Py_ssize_t)$1.size());
    if (!tuple) {
        SWIG_exception_fail(SWIG_RuntimeError, "could not allocate tuple");
    }
    for (size_t i = 0; i < $1.size(); ++i) {
        const std::string_view &sv = $1.data()[i];
        PyObject *sobj = PyUnicode_DecodeUTF8(sv.data(), (Py_ssize_t)sv.size(), "strict");
        if (!sobj) {
            Py_DECREF(tuple);
            SWIG_exception_fail(SWIG_RuntimeError, "failed to decode string_view as UTF-8");
        }
        PyTuple_SET_ITEM(tuple, (Py_ssize_t)i, sobj); // takes ownership of sobj
    }
    $result = tuple;
}


%include <exception.i>
%exception {
    try {
        $action
    } catch(std::exception const& ex) {
        SWIG_exception_fail(SWIG_RuntimeError, ex.what());
    } catch(...) {
        SWIG_exception_fail(SWIG_RuntimeError, "Unknown exception occurred");
    }
}

// store swig version
%constant int SWIG_VERSION_MAJOR = (SWIG_VERSION >> 16);
%constant int SWIG_VERSION_MINOR = ((SWIG_VERSION >> 8) & 0xff);
%constant int SWIG_VERSION_PATCH = (SWIG_VERSION & 0xff);

%pythoncode %{
# SWIG version used to build the amici extension as `(major, minor, patch)`
_SWIG_VERSION = (SWIG_VERSION_MAJOR, SWIG_VERSION_MINOR, SWIG_VERSION_PATCH)
%}


// Warning 503: Can't wrap 'operator ==' unless renamed to a valid identifier.
%rename("__eq__") operator ==;

%{
#define SWIG_FILE_WITH_INIT
#define NPY_NO_DEPRECATED_API NPY_1_7_API_VERSION
#include <numpy/arrayobject.h>
#include <algorithm>
#include <cstring>
#include <vector>
#include <stdexcept>

// `DoubleVector._to_ndarray` copies the data with `memcpy`
static_assert(sizeof(double) == sizeof(npy_double), "Numpy double size mismatch");
%}

// numpy
%init %{
import_array();
%}

// `SwigPyIterator.value()` creates a Python object, but with `-threads`, its
// wrapper releases the GIL, which results in a segfault
// (https://github.com/AMICI-dev/AMICI/issues/3509).
// Python iteration doesn't need it: `__next__` calls it with the GIL held.
%ignore swig::SwigPyIterator::value;

// Expose vectors
%include <stl.i>

// `_to_ndarray` creates Python objects, so the wrapper must keep the GIL
// (the module is built with `-threads`, which releases it by default).
%feature("nothreadallow") _to_ndarray;

// numpy can't access the data of the vector proxies directly and would
// otherwise build arrays element by element via the Python iterator.
// `__array__` copies the data in C++ instead.
%define AMICI_VECTOR_ARRAY_PROTOCOL
%pythoncode %{
def __array__(self, dtype=None, copy=None):
    """Copy the vector into a new :class:`numpy.ndarray`."""
    if copy is False:
        raise ValueError(
            "Unable to avoid copy while creating an array as requested: "
            f"the data of a {type(self).__name__} is always copied."
        )
    arr = self._to_ndarray()
    return arr if dtype is None else arr.astype(dtype, copy=False)

%}
%enddef

%template(DoubleVector) std::vector<double>;
%extend std::vector<double> {
    /** Copy the data into a new 1D float64 numpy array. */
    PyObject* _to_ndarray() const {
        npy_intp dims[1] = {static_cast<npy_intp>($self->size())};
        PyObject* array = PyArray_SimpleNew(1, dims, NPY_DOUBLE);
        if (array && !$self->empty()) {
            std::memcpy(
                PyArray_DATA(reinterpret_cast<PyArrayObject*>(array)),
                $self->data(), $self->size() * sizeof(double)
            );
        }
        return array;
    }
AMICI_VECTOR_ARRAY_PROTOCOL
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(np.asarray(self, dtype=np.float64)) + ' >'

%}
};
%template(IntVector) std::vector<int>;
%extend std::vector<int> {
    /** Copy the data into a new 1D int64 numpy array. */
    PyObject* _to_ndarray() const {
        npy_intp dims[1] = {static_cast<npy_intp>($self->size())};
        PyObject* array = PyArray_SimpleNew(1, dims, NPY_INT64);
        if (array) {
            std::copy(
                $self->begin(), $self->end(),
                static_cast<npy_int64*>(
                    PyArray_DATA(reinterpret_cast<PyArrayObject*>(array))
                )
            );
        }
        return array;
    }
AMICI_VECTOR_ARRAY_PROTOCOL
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(np.asarray(self, dtype=np.int64)) + ' >'

%}
};
%template(BoolVector) std::vector<bool>;
%extend std::vector<bool> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(np.asarray(self, dtype=np.bool_)) + ' >'

%}
};
%template(StringVector) std::vector<std::string>;
%extend std::vector<string> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};
%feature("docstring") std::map<std::string, double>
"Swig-Generated class templating :class:`Dict`
[:class:`str`, :class:`float`] to facilitate interfacing with C++ bindings.";
%template(StringDoubleMap) std::map<std::string, double>;
%extend std::map<std::string, double> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(dict(self)) + ' >'

%}
};

typedef double realtype;

%include std_unique_ptr.i
wrap_unique_ptr(SolverPtr, amici::Solver)
wrap_unique_ptr(ReturnDataPtr, amici::ReturnData)
wrap_unique_ptr(ModelPtr, amici::Model)
wrap_unique_ptr(ExpDataPtr, amici::ExpData)

%naturalvar amici::SimulationParameters::x0;
%naturalvar amici::SimulationParameters::sx0;
%naturalvar amici::SimulationParameters::free_parameters;
%naturalvar amici::SimulationParameters::pscale;
%naturalvar amici::SimulationParameters::plist;
%naturalvar amici::SimulationParameters::fixed_parameters;
%naturalvar amici::SimulationParameters::fixed_parameters_pre_equilibration;
%naturalvar amici::SimulationParameters::fixed_parameters_presimulation;
%naturalvar amici::SimulationParameters::reinitialization_state_idxs_sim;
%naturalvar amici::SimulationParameters::reinitialization_state_idxs_presim;

%extend amici::SimulationParameters {
%pythoncode %{
    def __iter__(self):
        for attr_name in dir(self):
            if (
                not attr_name.startswith('_')
                and attr_name not in ("this", "thisown")
                and not callable(attr_val := getattr(self, attr_name))
            ):
                if isinstance(attr_val, (DoubleVector, ParameterScalingVector)):
                    yield attr_name, tuple(attr_val)
                else:
                    yield attr_name, attr_val
%}
}


// DO NOT IGNORE amici::SimulationParameters, amici::ModelDimensions, amici::CpuTimer
%ignore amici::ModelContext;
%ignore amici::ContextManager;
%ignore amici::ModelState;
%ignore amici::ConditionSettings;
%ignore amici::operator==(ConditionSettings const&, ConditionSettings const&);
%ignore amici::operator==(ModelState const&, ModelState const&);
%ignore amici::ModelStateDerived;
%ignore amici::unravel_index;
%ignore amici::backtraceString;
%ignore amici::Logger;
%ignore amici::SimulationState;
%ignore amici::BLASLayout;
%ignore amici::SolutionState;
%ignore amici::WInputs;
%ignore amici::ModelQuantity;

%ignore amici::has_quadratic_residual_llh;
%ignore amici::to_observable_scaling;

// Include before any other header which uses enums defined there
%include "amici/defines.h"

%include "amici/model_dimensions.h"
%include "amici/model_state.h"
%include "amici/simulation_parameters.h"

%include abstract_model.i
%include misc.i
%include edata.i
%include solver.i
%include solver_idas.i
%include solver_cvodes.i
%include model.i
%include model_ode.i
%include model_dae.i
%include logging.i
%include rdata.i

#ifndef AMICI_SWIG_WITHOUT_HDF5
%include hdf5.i
#endif

// Return Python list of raw pointers instead of std::vector<std::unique_ptr> which is a huge pain
%typemap(out) std::vector<std::unique_ptr<amici::ReturnData>> %{
    $result = PyList_New($1.size());
    for (int i = 0; i < (int) $1.size(); i++) {
        PyObject *o = SWIG_NewPointerObj($1.at(i).release(), $descriptor(amici::ReturnData*), SWIG_POINTER_OWN);
        PyList_SetItem($result, i, o);
    }
%}

// Add necessary symbols to generated header
%{
#include "amici/amici.h"
using namespace amici;
%}

// Prevent using ValueWrapper, but don't expose unique_ptr vector
%ignore std::vector<std::unique_ptr<amici::ReturnData>>;
%template(ReturnDataPtrVector) std::vector<std::unique_ptr<amici::ReturnData>>;
%extend std::vector<std::unique_ptr<amici::ReturnData>> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};

// Process symbols in header
%include "amici/amici.h"

// Expose vectors
%template(ExpDataPtrVector) std::vector<amici::ExpData*>;
%extend std::vector<amici::ExpData*> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};
%template(LogItemVector) std::vector<amici::LogItem>;
%extend std::vector<amici::LogItem> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};

%extend amici::LogItem {
%pythoncode %{
def __repr__(self):
    return (f"{self.__class__.__name__}(severity={self.severity}, "
        f"identifier={self.identifier!r}, message={self.message!r})")
%}
};


// Convert integer values to enum class
// defeats the purpose of enum class, but didn't find a better way to allow for
// vectors of enum class types in python
%feature("docstring") parameter_scaling_from_int_vector
"Swig-Generated class, which, in contrast to other Vector
classes, does not allow for simple interoperability with common
Python types, but must be created using
:func:`parameter_scaling_from_int_vector`";
%{
namespace amici {
std::vector<amici::ParameterScaling> parameter_scaling_from_int_vector(std::vector<int> const& int_vec) {
    std::vector<amici::ParameterScaling> result(int_vec.size());
    for (int i = 0; i < (int) result.size(); ++i) {
        result[i] = static_cast<amici::ParameterScaling>(int_vec[i]);
    }
    return result;
}
}; // namespace amici
%}
%extend amici::Model {
    void set_parameter_scale(std::vector<int> const& int_vec) {
        std::vector<amici::ParameterScaling> result(int_vec.size());
        for (int i = 0; i < (int) result.size(); ++i) {
            result[i] = static_cast<amici::ParameterScaling>(int_vec[i]);
        }
        $self->set_parameter_scale(result);
    }
}
namespace amici {
    std::vector<amici::ParameterScaling> parameter_scaling_from_int_vector(std::vector<int> const& int_vec);
    void Model::set_parameter_scale(std::vector<int> const& int_vec);
}
%template(ParameterScalingVector) std::vector<amici::ParameterScaling>;
%extend std::vector<amici::ParameterScaling> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};


%pythoncode %{
from enum import IntEnum
def enum(prefix):
    values = {k:v for k,v in globals().items() if k.startswith(prefix + '_')}
    values = {k[len(prefix)+1:]:v for k,v in values.items()}
    return IntEnum(prefix, values)
ParameterScaling = enum('ParameterScaling')
ObservableScaling = enum('ObservableScaling')
NoiseDistribution = enum('NoiseDistribution')
SecondOrderMode = enum('SecondOrderMode')
SensitivityOrder = enum('SensitivityOrder')
SensitivityMethod = enum('SensitivityMethod')
LinearSolver = enum('LinearSolver')
InternalSensitivityMethod = enum('InternalSensitivityMethod')
InterpolationType = enum('InterpolationType')
LinearMultistepMethod = enum('LinearMultistepMethod')
NonlinearSolverIteration = enum('NonlinearSolverIteration')
SteadyStateComputationMode = enum('SteadyStateComputationMode')
SteadyStateSensitivityMode = enum('SteadyStateSensitivityMode')
SteadyStateStatus = enum('SteadyStateStatus')
NewtonDampingFactorMode = enum('NewtonDampingFactorMode')
FixedParameterContext = enum('FixedParameterContext')
RDataReporting = enum('RDataReporting')
Constraint = enum('Constraint')
LogSeverity = enum('LogSeverity')
%}

%template(SteadyStateStatusVector) std::vector<amici::SteadyStateStatus>;
%extend std::vector<amici::SteadyStateStatus> {
%pythoncode %{
def __repr__(self):
    return self.this.__repr__()[:-1] + '; ' + repr(list(self)) + ' >'

%}
};

// Handle AMICI_DLL_DIRS environment variable
%pythonbegin %{
from __future__ import annotations

import sys
import os

if sys.platform == 'win32' and (dll_dirs := os.environ.get('AMICI_DLL_DIRS')):
    for dll_dir in dll_dirs.split(os.pathsep):
        os.add_dll_directory(dll_dir)

%}


%pythonbegin %{
# If AMICI was linked against `scipy_openblas64`, we need to tell the runtime
# loader where to find the OpenBLAS library.
from pathlib import Path

_amici_dir = Path(__file__).parent.absolute()
_lib_dir = str(_amici_dir / "lib")

if sys.platform == 'win32':
    os.add_dll_directory(_lib_dir)

%}

// import additional types for typehints
// also import np for use in __repr__ functions
%pythonbegin %{
from typing import TYPE_CHECKING, Iterable, Union, overload
from collections.abc import Sequence
import numpy as np
if TYPE_CHECKING:
    import numpy
    from amici.sim.sundials import ReturnDataView
%}

%pythoncode %{

AmiciModel = Union[Model, ModelPtr]
AmiciSolver = Union[Solver, SolverPtr]
AmiciExpData = Union[ExpData, ExpDataPtr]
AmiciReturnData = Union[ReturnData, ReturnDataPtr]
AmiciExpDataVector = Union[ExpDataPtrVector, Sequence[AmiciExpData]]


def _get_ptr(
    obj: AmiciModel | AmiciExpData | AmiciSolver | AmiciReturnData,
) -> Model | ExpData | Solver | ReturnData:
    """
    Convenience wrapper that returns the smart pointer pointee, if applicable

    :param obj:
        Potential smart pointer

    :returns:
        Non-smart pointer
    """
    if isinstance(
        obj,
        (
            ModelPtr,
            ExpDataPtr,
            SolverPtr,
            ReturnDataPtr,
        ),
    ):
        return obj.get()
    return obj


__all__ = [
    x
    for x in dir(sys.modules[__name__])
    if not x.startswith('_')
    and x not in {"np", "sys", "os", "numpy", "IntEnum", "enum", "pi", "TYPE_CHECKING", "Iterable", "Sequence", "Path", "Union", "overload"}
]

%}
