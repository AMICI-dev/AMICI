# Make the SWIG-generated model wrapper independent of the model name.
#
# The module name and init function are provided by amici_model_init.cpp,
# which is compiled for each model.
#
# Usage: cmake -DINPUT=<wrapper.cxx> -DOUTPUT=<patched.cxx> -P <this file>

file(READ "${INPUT}" content)

# Replace `regex` by `replacement` in `content`, checking the number of matches
function(replace regex replacement min_count max_count)
  string(REGEX MATCHALL "${regex}" matches "${content}")
  list(LENGTH matches n)
  if(n LESS min_count OR n GREATER max_count)
    message(FATAL_ERROR "Expected ${min_count} to ${max_count} matches of "
                        "`${regex}` in ${INPUT}, found ${n}. "
                        "Unsupported SWIG version?")
  endif()
  string(REGEX REPLACE "${regex}" "${replacement}" content "${content}")
  set(content
      "${content}"
      PARENT_SCOPE)
endfunction()

replace(
  "#[ \t]*define[ \t]+SWIG_name[ \t]+\"_TPL_MODELNAME\""
  "extern \"C\" const char amici_model_swig_name[];\n#define SWIG_name amici_model_swig_name\n// Must match amici_model_init.cpp (struct _object is PyObject)\nextern \"C\" struct _object* amici_model_swig_init(void);"
  1
  1)
# `#define SWIG_init PyInit__TPL_MODELNAME`
replace("PyInit__TPL_MODELNAME" "amici_model_swig_init" 1 1)
# SWIG<4.5 also emits `#define SWIG_init init_TPL_MODELNAME` for Python 2
replace("init_TPL_MODELNAME" "amici_model_swig_init" 0 1)

# Anything else depending on the model name would end up in all models
string(REGEX REPLACE "@\\(target\\):=[^\n]*" "" stripped "${content}")
if(stripped MATCHES "TPL_MODELNAME")
  message(FATAL_ERROR "Unexpected occurrence of the model name in ${INPUT}.")
endif()

file(WRITE "${OUTPUT}" "${content}")
