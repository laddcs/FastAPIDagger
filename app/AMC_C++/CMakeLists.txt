cmake_minimum_required(VERSION 3.1)

set(PROJECT_NAME amc_c)

project(${PROJECT_NAME} CXX)

############################################################################
# Flags

cmake_policy(SET CMP0054 NEW)

# if CMAKE_BUILD_TYPE is not specified, take 'Release' as default
set(${PROJECT_NAME}_CXX_FLAGS "-std=c++17")
set(CMAKE_CXX_FLAGS "${${PROJECT_NAME}_CXX_FLAGS} -Wall -pedantic -g")

find_package(Boost REQUIRED COMPONENTS iostreams system filesystem)
find_package(TBB REQUIRED)
find_package(SUNDIALS REQUIRED)
find_package(MPI)
# CPU information
message("Processor: ${CMAKE_SYSTEM_PROCESSOR}")

# Raspberry Pi 4 - OS 64bit
if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64")
  message("* Optimizing for ${CMAKE_SYSTEM_PROCESSOR}")
  add_compile_options(-mtune=cortex-a72 -mcpu=cortex-a72)
  add_definitions(-DEMBEDDED_ARM)
endif()



############################################################################
# Includes


include_directories(
    ${PROJECT_SOURCE_DIR}/include
)


   
if(Boost_FOUND)
  #add_executable(AMC_run le.cpp fun_d.cpp SGP4.cpp matrix_operations.cpp Astro_Functions.cpp Astro_Coordinate_Conversion.cpp TLE_to_Eci.cpp AMC_Core.cpp AMC_Sub_functions.cpp QoI_Functions.cpp 
  #include/fun.h include/SGP4.h include/MatrixOperations.h include/Astro_Functions.h include/Astro_Coordinate_Conversion.h include/AMC_Core.h include/AMC_Sub_functions.h include/QoI_Functions.h)
  
  
  add_executable(AMC_run le.cpp fun_d.cpp SGP4.cpp matrix_operations.cpp Astro_Functions.cpp Astro_Coordinate_Conversion.cpp AMC_Core.cpp AMC_Sub_functions.cpp QoI_Functions.cpp Propagator.cpp Propagator_parallel.cpp Perturbations.cpp Propagator_Sundials.cpp

  include/fun.h include/SGP4.h include/MatrixOperations.h include/Astro_Functions.h include/Astro_Coordinate_Conversion.h include/AMC_Core.h include/AMC_Sub_functions.h include/QoI_Functions.h include/Propagator.h include/Perturbations.h)
  
  
  #add_executable(AMC_run le.cpp fun_d.cpp SGP4.cpp matrix_operations.cpp Astro_Functions.cpp Astro_Coordinate_Conversion.cpp TLE_to_Eci.cpp AMC_Core.cpp AMC_Sub_functions.cpp
  #include/fun.h include/SGP4.h include/MatrixOperations.h include/Astro_Functions.h include/Astro_Coordinate_Conversion.h include/AMC_Core.h include/AMC_Sub_functions.h)
  
  #add_executable(AMC_run le.cpp fun_d.cpp SGP4.cpp matrix_operations.cpp include/fun.h include/SGP4.h include/MatrixOperations.h)
  #target_compile_definitions(le PRIVATE INIT_ENSEM_SIZE=750)
  
  
 target_include_directories(AMC_run PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${Boost_INCLUDE_DIRS} TBB::tbb PRIVATE ${SUNDIALS_INCLUDE_DIRS})
  target_link_libraries(AMC_run PUBLIC ${Boost_LIBRARIES} TBB::tbb PRIVATE SUNDIALS::cvode SUNDIALS::nvecserial)
endif()
