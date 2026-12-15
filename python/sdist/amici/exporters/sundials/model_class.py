"""Function for generating the ``amici::Model`` subclass for an amici model."""

from __future__ import annotations

from .cxx_functions import functions, multiobs_functions


def get_function_extern_declaration(fun: str, name: str, ode: bool) -> str:
    """
    Constructs the extern function declaration for a given function

    :param fun:
        function name
    :param name:
        model name
    :param ode:
        whether to generate declaration for DAE or ODE

    :return:
        C++ function definition string
    """
    f = functions[fun]
    return f"extern {f.return_type} {fun}_{name}({f.arguments(ode)});"


def get_sunindex_extern_declaration(
    fun: str, name: str, indextype: str, cxx_type: str
) -> str:
    """
    Constructs the declaration of the index array of a given function.

    :param fun:
        function name
    :param name:
        model name
    :param indextype:
        index type {'colptrs', 'rowvals'}
    :param cxx_type:
        C++ type of the index array
    :return:
        C++ declaration string
    """
    return f"extern const {cxx_type} {fun}_{indextype}_{name};"


def get_sunindex_definition(
    fun: str, name: str, indextype: str, cxx_type: str, initializer: str
) -> str:
    """
    Constructs the definition of the index array of a given function.

    :param fun:
        function name
    :param name:
        model name
    :param indextype:
        index type {'colptrs', 'rowvals'}
    :param cxx_type:
        C++ type of the index array
    :param initializer:
        C++ initializer of the index array
    :return:
        C++ definition string
    """
    return f"extern const {cxx_type} {fun}_{indextype}_{name} = {initializer};"


def get_model_override_implementation(
    fun: str, name: str, ode: bool, nobody: bool = False
) -> str:
    """
    Constructs ``amici::Model::*`` override implementation for a given function

    :param fun:
        function name

    :param name:
        model name

    :param nobody:
        whether the function has a nontrivial implementation

    :return:
        C++ function implementation string
    """
    func_info = functions[fun]
    body = (
        f" return {func_info.default_return_value}; "
        if nobody and func_info.default_return_value
        else ""
        if nobody
        else "\n{ind8}{maybe_return}{fun}_{name}({eval_signature});\n{ind4}".format(
            ind4=" " * 4,
            ind8=" " * 8,
            maybe_return="" if func_info.return_type == "void" else "return ",
            fun=fun,
            name=name,
            eval_signature=remove_argument_types(func_info.arguments(ode)),
        )
    )
    return f"{func_info.return_type} f{fun}({func_info.arguments(ode)}) override {{{body}}}\n"


def get_sunindex_override_implementation(
    fun: str, name: str, indextype: str, nobody: bool = False
) -> str:
    """
    Constructs the ``amici::Model`` function implementation for an index
    function of a given function

    :param fun:
        function name

    :param name:
        model name

    :param indextype:
        index function {'colptrs', 'rowvals'}

    :param nobody:
        whether the index array is empty or the function has no
        nontrivial implementation

    :return:
        C++ function implementation string
    """
    index_arg = ", int index" if fun in multiobs_functions else ""
    signature = f"SUNMatrixWrapper &{indextype}{index_arg}"
    impl = f"void f{fun}_{indextype}({signature}) override {{"
    if nobody:
        return impl + "}\n"

    setter = "set_indexptrs" if indextype == "colptrs" else "set_indexvals"
    array = f"{fun}_{indextype}_{name}"
    if fun in multiobs_functions:
        array += "[index]"
    return (
        f"{impl}\n{' ' * 8}{indextype}.{setter}(gsl::make_span({array}));"
        f"\n{' ' * 4}}}\n"
    )


def remove_argument_types(signature: str) -> str:
    """
    Strips argument types from a function signature

    :param signature:
        function signature

    :return:
        string that can be used to construct function calls with the same
        variable names and ordering as in the function signature
    """
    # remove * prefix for pointers (pointer must always be removed before
    # values otherwise we will inadvertently dereference values,
    # same applies for const specifications)
    #
    # always add whitespace after type definition for cosmetic reasons
    known_types = [
        "const realtype *",
        "const double *",
        "const realtype ",
        "double *",
        "realtype *",
        "const int ",
        "int ",
        "bool ",
        "SUNMatrixContent_Sparse ",
        "gsl::span<const int>",
    ]

    for type_str in known_types:
        signature = signature.replace(type_str, "")

    return signature
