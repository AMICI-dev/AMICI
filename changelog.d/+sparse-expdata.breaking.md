C++: `ExpData::get_measurements` and `ExpData::get_noise_scales` return a
dense copy instead of a reference to the internal storage, and
`ExpData::get_measurements_ptr` and `ExpData::get_noise_scales_ptr` were
removed. Use `ExpData::get_data_observables`,
`ExpData::get_sparse_measurements` and `ExpData::get_sparse_noise_scales`
(or `ExpData::for_each_measurement`) to access the data of one time point.
