cmake_minimum_required(VERSION 3.28)
if(WIN32)
  set(CMAKE_TOOLCHAIN_FILE "C:/vcpkg/scripts/buildsystems/vcpkg.cmake")
endif()
project(myrods)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(Eigen3 REQUIRED)

# Add executable
add_executable(myrods
    main.cpp
    init.cpp
    iterate.cpp
    step.cpp
    lambda.cpp
    vbd.cpp
)

# Link libraries
target_link_libraries(myrods
    Eigen3::Eigen
)

# Include directories
target_include_directories(myrods PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)
