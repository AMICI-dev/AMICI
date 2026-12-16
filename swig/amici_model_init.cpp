// Python module initialization for a model extension.
//
// The SWIG wrapper for models (amici_model.i) is compiled once with amici into
// the `amici_model_swig` library. This file provides the model-specific parts
// and is compiled for each model with
//   AMICI_MODEL_PYINIT: `PyInit_` + the extension module name
//   AMICI_MODEL_SWIG_NAME: the extension module name as string literal
//
// Python.h is not included to save compile time.

#if !defined(AMICI_MODEL_PYINIT) || !defined(AMICI_MODEL_SWIG_NAME)
#error "AMICI_MODEL_PYINIT and AMICI_MODEL_SWIG_NAME must be defined."
#endif

#if defined(_WIN32) || defined(__CYGWIN__)
#define AMICI_MODEL_EXPORT __declspec(dllexport)
#define AMICI_MODEL_HIDDEN
#else
#define AMICI_MODEL_EXPORT __attribute__((visibility("default")))
#define AMICI_MODEL_HIDDEN __attribute__((visibility("hidden")))
#endif

struct _object; // PyObject

extern "C" {
// used as module name by amici_model_swig_init
AMICI_MODEL_HIDDEN extern const char amici_model_swig_name[] =
    AMICI_MODEL_SWIG_NAME;

_object* amici_model_swig_init();

AMICI_MODEL_EXPORT _object* AMICI_MODEL_PYINIT() {
    return amici_model_swig_init();
}
}
