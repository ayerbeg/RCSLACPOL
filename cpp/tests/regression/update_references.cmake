# Copy the results of the last regression run into the references (build target
# regression_update_references).  Use it only after an intended change of the numbers,
# after checking the differences reported by ctest.
#   cmake -DSRC=<source dir> -DWORK=<build>/regression -P update_references.cmake
file(GLOB cases ${SRC}/tests/regression/*.toml)
foreach(case_file ${cases})
  get_filename_component(case ${case_file} NAME_WE)
  if(EXISTS ${WORK}/${case}/results.txt)
    file(COPY_FILE ${WORK}/${case}/results.txt ${SRC}/tests/regression/reference/${case}.txt)
    message(STATUS "updated tests/regression/reference/${case}.txt")
  else()
    message(WARNING "no result for ${case}: run ctest -L regression first")
  endif()
endforeach()
