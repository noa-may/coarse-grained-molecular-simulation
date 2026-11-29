cmake_minimum_required (VERSION 3.31)

project (homework_5 LANGUAGES CXX)

# Compiler requirements
set(CMAKE_CXX_STANDARD 20) 
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Find JSON Libraries
find_package(nlohmann_json REQUIRED)
find_package(HDF5 REQUIRED)
find_package(HighFive REQUIRED)
find_package(Armadillo REQUIRED)
find_package(Eigen3 REQUIRED NO_MODULE)
find_package(BLAS REQUIRED)
find_package(LAPACK REQUIRED)
find_package(chemfiles REQUIRED)

add_library(common INTERFACE)

target_link_libraries(common INTERFACE
    Eigen3::Eigen
    ${ARMADILLO_LIBRARIES}
    nlohmann_json::nlohmann_json
    HDF5::HDF5
    chemfiles
)

target_include_directories(common INTERFACE
    ${ARMADILLO_INCLUDE_DIRS}
)

target_compile_definitions(common INTERFACE 
    ARMA_USE_HDF5
    H5_USE_110_API
)

if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86|x86_64|AMD64")
    add_compile_options(-Wa,--gsframe=no)
endif()

link_libraries(common)

# If Needed Make Modifications below this line 

add_executable(grp-group2 
    src/main.cpp
    src/boundary.cpp
    src/utils.cpp
    src/forces.cpp
    src/simulation.cpp
)

# Add include directory so compiler can find .hpp files
target_include_directories(grp-group2 PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)

# Integrator unit tests
enable_testing()

add_executable(test_integrator
    tests/test_integrator.cpp
    src/protein.cpp
    src/integrator.cpp
    src/forces.cpp
    src/utils.cpp
    src/boundary.cpp
)

target_include_directories(test_integrator PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/include
)

add_test(NAME velocity_verlet COMMAND test_integrator)