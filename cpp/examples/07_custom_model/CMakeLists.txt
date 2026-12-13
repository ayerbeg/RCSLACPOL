# Example 7 -- a program identical to rcslacpol_cpp but with a user-defined DIS A1 of the
# proton (custom_A1_model.cpp).  Out-of-tree build against the RCSLACPOL sources:
#   cmake -S . -B build                        (RCSLACPOL_SOURCE defaults to ../.. )
#   cmake --build build
#   ./build/rcslacpol_myA1 ../02_proton_dis/e143_nh3.toml
cmake_minimum_required(VERSION 3.20)
project(rcslacpol_custom_model LANGUAGES CXX)
set(RCSLACPOL_SOURCE "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH "RCSLACPOL C++ source directory")
add_subdirectory(${RCSLACPOL_SOURCE} rcslacpol)   # defines the library rcslacpol (and rcslacpol_root with ROOT)

add_executable(rcslacpol_myA1 custom_A1_model.cpp)
target_link_libraries(rcslacpol_myA1 PRIVATE rcslacpol)
if(TARGET rcslacpol_root)
  target_link_libraries(rcslacpol_myA1 PRIVATE rcslacpol_root)
endif()
