# Regression tests, set-up step (CTest fixture "regression_data", run once before the cases):
#   cmake -DSRC=<source dir> -DWORK=<build>/regression -P prepare_data.cmake
# Builds <WORK>/data: the model tables of data/ overlaid with tests/data/ (padded neutron
# A1 fit, so that deuteron and 3He DIS kinematics can run; see tests/data/README.md).
set(data_dir ${WORK}/data)
file(REMOVE_RECURSE ${data_dir})
file(MAKE_DIRECTORY ${data_dir})
file(GLOB tables ${SRC}/data/*)
file(COPY ${tables} DESTINATION ${data_dir})
file(GLOB overlay ${SRC}/tests/data/*.dat)
file(COPY ${overlay} DESTINATION ${data_dir})
