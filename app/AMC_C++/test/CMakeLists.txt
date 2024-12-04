# CMakeLists.txt
##################################Does not build all required dependencied to test the script, donot use#######################################

# Minimum required version of CMake
cmake_minimum_required(VERSION 3.10)

# Project name
project(DragTest)

# Specify the C++ standard (assuming you want at least C++11 for Boost compatibility)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Compiler flags (equivalent to -Wall)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")

# Include directories (equivalent to -I../include)
include_directories(../include)

# Find Boost with required components (numeric::ublas is part of the broader 'boost' find)
find_package(Boost REQUIRED COMPONENTS) # <--- ADDED COMPONENTS (even if empty)

# Check if Boost was found
if(Boost_FOUND)
    message(STATUS "Found Boost: ${Boost_INCLUDE_DIRS}, ${Boost_LIBRARIES}")
    
    # Add executable with its source files (MOVED TO AFTER BOOST FIND, BUT BEFORE LINKING)
    add_executable(DragTest 
                   ../test_drag.cpp 
                   ../Astro_Coordinate_Conversion.cpp 
                   ../Perturbations.cpp
                   )

    # Explicitly link against the Boost libraries found (numeric::ublas is linked through 'boost')
    target_link_libraries(DragTest 
                          ${Boost_LIBRARIES} # Links against all found Boost libraries
                          )

    # Linker directories (equivalent to -L/usr/lib) (MOVED AFTER TARGET DEFINITION)
    link_directories(/usr/lib)
    link_directories(${Boost_LIBRARY_DIRS}) # Added to link against Boost libraries
    include_directories(${Boost_INCLUDE_DIRS}) # Moved here, after finding Boost

else()
    message(FATAL_ERROR "Boost not found. Please install and retry.")
endif()