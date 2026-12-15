// SWIG interface for model extensions.
//
// The wrapper is generated and compiled once with amici into the
// `amici_model_swig` library. `TPL_MODELNAME` is replaced by the model name in
// the generated Python module when building a model extension. See
// amici_model_init.cpp.

%define MODULEIMPORT
"
import amici
import amici.sim.sundials
import datetime
import importlib.util
import os
import sysconfig
import warnings
from pathlib import Path

ext_suffix = sysconfig.get_config_var('EXT_SUFFIX')
extension_path = Path(__file__).parent / f'_TPL_MODELNAME{ext_suffix}'
_TPL_MODELNAME = amici._module_from_path(
    'TPL_MODELNAME._TPL_MODELNAME' if __package__ or '.' in __name__
    else '_TPL_MODELNAME',
    extension_path,
)

def _get_import_time():
    return _TPL_MODELNAME._get_import_time()

t_imported = _get_import_time()
t_modified = os.path.getmtime(__file__)
if t_imported < t_modified:
    t_imp_str = datetime.datetime.fromtimestamp(t_imported).isoformat()
    t_mod_str = datetime.datetime.fromtimestamp(t_modified).isoformat()
    module_path = Path(__file__).resolve()
    warnings.warn(
        f'Cannot import extension for TPL_MODELNAME from '
        f'{module_path}, because an extension in the same location '
        f'has already been imported, but the file was modified on '
        f'disk. \\nImported at {t_imp_str}\\nModified at {t_mod_str}.\\n'
        'Import the module with a different name or restart the '
        'Python kernel. '
        'This can happen when the files live on a network share and '
        'the machines\\' system clocks are not synchronized; in that case '
        'this warning can be ignored.', RuntimeWarning, stacklevel=1
    )
"
%enddef

%module(package="TPL_MODELNAME",moduleimport=MODULEIMPORT) TPL_MODELNAME

// store swig version
%constant int SWIG_VERSION_MAJOR = (SWIG_VERSION >> 16);
%constant int SWIG_VERSION_MINOR = ((SWIG_VERSION >> 8) & 0xff);
%constant int SWIG_VERSION_PATCH = (SWIG_VERSION & 0xff);

%pythoncode %{
# SWIG version used to build the model extension as `(major, minor, patch)`
_SWIG_VERSION = (SWIG_VERSION_MAJOR, SWIG_VERSION_MINOR, SWIG_VERSION_PATCH)

if (amici_swig := amici.sim.sundials._SWIG_VERSION) != (model_swig := _SWIG_VERSION):
    # Model and amici extensions share SWIG runtime type information, which
    # differs between SWIG versions.
    raise amici.AmiciVersionError(
        f"SWIG version mismatch between amici ({amici_swig}) and model "
        f"({model_swig}). The model was built with a different AMICI "
        "installation. Re-import the model with the current one."
    )
%}

%pythoncode %{
# the model-package __init__.py module (will be set during import)
_model_module = None


%}

%import amici.i
// Add necessary symbols to generated header

%{
#include "amici/model_ode.h"
#include "amici/model_dae.h"
using namespace amici;
%}

// store the time a module was imported
%{
#include <chrono>
static std::chrono::time_point<std::chrono::system_clock> _module_import_time = std::chrono::system_clock::now();

static double _get_import_time() {
    auto epoch = _module_import_time.time_since_epoch();
    return std::chrono::duration<double>(epoch).count();
}
%}

static double _get_import_time();

%init %{
    // NOTE: from SWIG 4.4.0 onwards, %init code is executed every time the
    // module is executed - not only on first import
    // This code ends up in `SWIG_mod_exec`.
%}


// Make model module accessible from the model
%feature("pythonappend") amici::generic_model::get_model %{
    if '.' in __name__:
        val.module = _model_module
%}


%{
#include "amici/generic_model.h"
%}
%include "amici/generic_model.h"
