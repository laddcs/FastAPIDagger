cmake_minimum_required(VERSION 3.1)

set(PROJECT_NAME amc_c)

project(${PROJECT_NAME} CXX)

############################################################################
# Flags

cmake_policy(SET CMP0054 NEW)

# if CMAKE_BUILD_TYPE is not specified, take 'Release' as default
set(${PROJECT_NAME}_CXX_FLAGS "-std=c++17 -O2 -funroll-loops -march=native -fno-unsafe-math-optimizations -fno-lto")
set(CMAKE_CXX_FLAGS "${${PROJECT_NAME}_CXX_FLAGS} -Wall -pedantic -g -Wno-error -fno-fat-lto-objects")
set(CMAKE_INTERPROCEDURAL_OPTIMIZATION FALSE)

find_package(Boost REQUIRED COMPONENTS iostreams system filesystem)
find_package(TBB REQUIRED)
find_package(SUNDIALS REQUIRED)
find_package(MPI)


find_package(Python3 COMPONENTS Development REQUIRED)

message("Processor: ${CMAKE_SYSTEM_PROCESSOR}")

# Raspberry Pi 4 - OS 64bit
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64")
  message("* Optimizing for ${CMAKE_SYSTEM_PROCESSOR}")
  add_compile_options(-mtune=cortex-a72 -mcpu=cortex-a72)
  add_definitions(-DEMBEDDED_ARM)
endif()

if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64") # Common for many Azure VMs
  message("* Optimizing for ${CMAKE_SYSTEM_PROCESSOR} (Azure Generic)")
  add_compile_options(-mtune=generic -march=x86-64 -Wl,-O1) # Generic x86-64 optimizations
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "amd64") # For specific AMD-based Azure VMs
  message("* Optimizing for ${CMAKE_SYSTEM_PROCESSOR} (Azure AMD)")
  add_compile_options(-mtune=znver2 -march=amd64) # Optimizations for AMD Zen 2 (common in some Azure VMs)
endif()


############################################################################
# Includes


include_directories(
    ${PROJECT_SOURCE_DIR}/include
)


   
if(Boost_FOUND)
  
  add_executable(AMC_run AMC_run.cpp fun_d.cpp SGP4.cpp matrix_operations.cpp Astro_Functions.cpp Astro_Coordinate_Conversion.cpp AMC_Core.cpp AMC_Sub_functions.cpp QoI_Functions.cpp Propagator.cpp Propagator_parallel.cpp Perturbations.cpp Propagator_Sundials.cpp Plotting.cpp

  include/SGP4.h include/MatrixOperations.h include/Astro_Functions.h include/Astro_Coordinate_Conversion.h include/AMC_Core.h include/AMC_Sub_functions.h include/QoI_Functions.h include/Propagator.h include/Perturbations.h include/Plotting.h)
   
  target_include_directories(AMC_run PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${Boost_INCLUDE_DIRS} TBB::tbb PRIVATE ${SUNDIALS_INCLUDE_DIRS} ${Python3_INCLUDE_DIRS})
  target_link_libraries(AMC_run PUBLIC ${Boost_LIBRARIES} TBB::tbb PRIVATE SUNDIALS::cvode SUNDIALS::nvecserial Python3::Python)
  
  #----------------------------------#
  
  add_executable(re_entry_check re_entry_check.cpp SGP4.cpp matrix_operations.cpp Astro_Functions.cpp Astro_Coordinate_Conversion.cpp Perturbations.cpp
  include/SGP4.h include/MatrixOperations.h include/Astro_Functions.h include/Astro_Coordinate_Conversion.h include/Perturbations.h)
  
  target_include_directories(re_entry_check PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${Boost_INCLUDE_DIRS} TBB::tbb PRIVATE ${SUNDIALS_INCLUDE_DIRS} ${Python3_INCLUDE_DIRS})
  target_link_libraries(re_entry_check PUBLIC ${Boost_LIBRARIES} TBB::tbb PRIVATE SUNDIALS::cvode SUNDIALS::nvecserial Python3::Python)
  
endif()
