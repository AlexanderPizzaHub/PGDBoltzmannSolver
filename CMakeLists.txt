cmake_minimum_required(VERSION 3.20.3)

project(BoltzmannPGD)

set(CMAKE_CXX_FLAGS "-std=c++11 -O3") # mfem 4.8 requires c++ 17
         
message(STATUS "Looking for mfem ...")

set(MFEM_DIR "/Users/dual/Documents/projects/Phd25/mfem/build")
set(YAML_DIR "/opt/homebrew/Cellar/yaml-cpp/0.8.0")

if (MFEM_DIR)
   find_package(mfem REQUIRED NAMES MFEM HINTS "${MFEM_DIR}"
                "${MFEM_DIR}/lib/cmake/mfem" NO_DEFAULT_PATH)
else()
   find_package(mfem REQUIRED NAMES MFEM)
endif()
message(STATUS "Found mfem config in: ${mfem_DIR} (version ${MFEM_VERSION})")

if (NOT CMAKE_CXX_COMPILER AND MFEM_CXX_COMPILER)
  set(CMAKE_CXX_COMPILER "${MFEM_CXX_COMPILER}")
endif()

# include header files
include_directories("include")

# Add source files
file(GLOB SOURCES "src/*" "application/*")
add_executable(BoltzmannPGD ${SOURCES})

# Link library
target_link_libraries(BoltzmannPGD mfem)
target_link_libraries(BoltzmannPGD "${YAML_DIR}/lib/libyaml-cpp.dylib")

install(TARGETS BoltzmannPGD DESTINATION bin)
