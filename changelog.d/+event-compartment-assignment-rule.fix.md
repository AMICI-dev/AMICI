Fixed SBML import of events that change the size of a compartment defined by
an assignment rule, e.g., by assigning a parameter the rule depends on.
The concentrations of species in that compartment were rescaled with the new
value of the event target instead of the new compartment size, not at all if
the rule depended on the target through another assignment rule, or once per
target if it depended on several targets of the event. Now, species amounts
are preserved, as for direct event assignments to compartments. Models with
events are now rejected if the assignment rule of a compartment containing
concentration species depends on `rateOf(...)`, or on a species
concentration that the same event changes through a compartment size change
([#3789](https://github.com/AMICI-dev/AMICI/issues/3789)).
