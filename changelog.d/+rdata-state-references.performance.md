Processing the simulation results into `ReturnData` no longer copies the
simulation state stored for each output time point and event, including the
state sensitivities (`nx` x `nplist`).
