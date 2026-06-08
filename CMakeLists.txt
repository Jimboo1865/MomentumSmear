cmake_minimum_required(VERSION 3.10)
project(MomentumSmear)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# 1. Find ROOT and the necessary components
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Graf Gpad EG)

include(${ROOT_USE_FILE})

# 2. Include the ROOT headers
include_directories(${CMAKE_SOURCE_DIR}/include ${ROOT_INCLUDE_DIRS})

# 3. Define the executable and ALL source files
add_executable(SimProject 
    src/main.cpp 
    src/MomentumGenerator.cpp 
    src/Particle.cpp
)

# 4. CRITICAL: Link the actual libraries to the executable
target_link_libraries(SimProject ${ROOT_LIBRARIES})