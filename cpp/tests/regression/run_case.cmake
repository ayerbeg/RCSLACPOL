# One regression test (called by CTest, see CMakeLists.txt):
#   cmake -DEXE=... -DCOMPARE=... -DCASE=name -DSRC=<source dir> -DWORK=<build>/regression
#         -P run_case.cmake
# 1. uses the data directory <WORK>/data prepared by prepare_data.cmake (CTest fixture);
# 2. runs rcslacpol_cpp on tests/regression/<CASE>.toml, output in <WORK>/<CASE>;
# 3. compares results.txt with tests/regression/reference/<CASE>.txt (compare_results), with
#    the relative tolerance TOLERANCE (default 1e-5, ten times below the integration accuracy).
# To create or update a reference after an intended change of the numbers, copy
# <WORK>/<CASE>/results.txt to tests/regression/reference/<CASE>.txt.
set(data_dir ${WORK}/data)
set(out_dir ${WORK}/${CASE})
execute_process(
  COMMAND ${EXE} ${SRC}/tests/regression/${CASE}.toml --set run.output_dir=${out_dir} --set run.data_dir=${data_dir}
          --force
  WORKING_DIRECTORY ${SRC}/tests/regression
  RESULT_VARIABLE run_status OUTPUT_VARIABLE run_output ERROR_VARIABLE run_output)
if(NOT run_status EQUAL 0)
  message(FATAL_ERROR "rcslacpol_cpp failed (${run_status}):\n${run_output}")
endif()
if(NOT EXISTS ${SRC}/tests/regression/reference/${CASE}.txt)
  message(FATAL_ERROR "no reference tests/regression/reference/${CASE}.txt; the new result is ${out_dir}/results.txt")
endif()
if(NOT DEFINED TOLERANCE)
  set(TOLERANCE 1e-5)
endif()
execute_process(COMMAND ${COMPARE} ${SRC}/tests/regression/reference/${CASE}.txt ${out_dir}/results.txt ${TOLERANCE}
                RESULT_VARIABLE cmp_status OUTPUT_VARIABLE cmp_output ERROR_VARIABLE cmp_output)
message(STATUS "${CASE}: ${cmp_output}")
if(NOT cmp_status EQUAL 0)
  message(FATAL_ERROR "results differ from the reference")
endif()
