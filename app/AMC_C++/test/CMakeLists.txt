cmake_minimum_required(VERSION 3.10)
project(DragPerturbations)

# Set C++ Standard
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Add source file(s) - Since everything is in the root, no subdir needed
set(SOURCES 
    test_drag.cpp
)

# Find Boost (required for ublas)
find_package(Boost REQUIRED COMPONENTS)

# Include directories for Boost
include_directories(${Boost_INCLUDE_DIRS})

# Add executable
add_executable(${PROJECT_NAME} ${SOURCES})

# Link Boost libraries to the executable
target_link_libraries(${PROJECT_NAME} 
    ${Boost_LIBRARIES}
)

# Optional: Install target
install(TARGETS ${PROJECT_NAME}
    DESTINATION bin
)

# Message for user on build
message("Build directory: ${PROJECT_BINARY_DIR}")
message("Input file (input_tle.txt) should be in: ${PROJECT_SOURCE_DIR}/")