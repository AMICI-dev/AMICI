Fixed compilation errors or altered names for models with model component
names containing `"` or `\`, such as BioModels BIOMD0000000370. Names are now
escaped in the generated C++ code, including control and non-ASCII characters
([#3759](https://github.com/AMICI-dev/AMICI/issues/3759)).
