cmake_minimum_required(VERSION 3.28)
project(COLATA LANGUAGES CXX)

option(COLATA_WITH_CUDA       "Compila il backend CUDA"                         OFF)
option(COLATA_VERIFY          "Build di verifica: niente FMA (D8)"              OFF)
option(COLATA_CUDA_AWARE_MPI  "Passa buffer device direttamente a MPI (D5)"     OFF)
set(COLATA_REAL "double" CACHE STRING "Tipo reale del modello (D6)")
set_property(CACHE COLATA_REAL PROPERTY STRINGS double float)
if(NOT COLATA_REAL MATCHES "^(double|float)$")
    message(FATAL_ERROR "COLATA_REAL deve essere double o float, non '${COLATA_REAL}'")
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(COLATA_WITH_CUDA)
    # Va controllato PRIMA di enable_language: dopo, CMake mette il default del compilatore.
    if(NOT CMAKE_CUDA_ARCHITECTURES OR CMAKE_CUDA_ARCHITECTURES MATCHES "^(native|all|all-major)$")
        message(FATAL_ERROR "Con COLATA_WITH_CUDA=ON serve CMAKE_CUDA_ARCHITECTURES esplicito (es. 80), niente native/all")
    endif()
    enable_language(CUDA)
    set(CMAKE_CUDA_STANDARD 20)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    find_package(CUDAToolkit REQUIRED)
endif()

find_package(OpenMP REQUIRED COMPONENTS CXX)
# Solo l'API C di MPI: niente header dei binding C++ (deprecati, assenti in OpenMPI 5).
# Con OpenMPI 4 il wrapper collega comunque libmpi_cxx.so: innocuo, sparisce con OpenMPI 5.
set(MPI_CXX_SKIP_MPICXX ON)
find_package(MPI REQUIRED COMPONENTS CXX)

# ---- colata_core ------------------------------------------------------------
add_library(colata_core STATIC
    src/AsciiGrid.cpp
    src/Config.cpp
    src/Decomposition.cpp
    src/Halo.cpp
    src/Metrics.cpp
    src/Scenario.cpp
    src/Simulation.cpp)
target_include_directories(colata_core PUBLIC ${PROJECT_SOURCE_DIR}/include)
target_link_libraries(colata_core PUBLIC OpenMP::OpenMP_CXX MPI::MPI_CXX)
target_compile_definitions(colata_core PUBLIC
    COLATA_REAL_TYPE=${COLATA_REAL}
    $<$<BOOL:${COLATA_CUDA_AWARE_MPI}>:COLATA_CUDA_AWARE_MPI>
    $<$<BOOL:${COLATA_WITH_CUDA}>:COLATA_WITH_CUDA>)
target_compile_options(colata_core PRIVATE $<$<COMPILE_LANGUAGE:CXX>:-Wall -Wextra -Wpedantic>)
if(COLATA_VERIFY)
    target_compile_definitions(colata_core PUBLIC COLATA_VERIFY)
    target_compile_options(colata_core PUBLIC
        $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>
        $<$<COMPILE_LANGUAGE:CUDA>:--fmad=false -Xcompiler=-ffp-contract=off>)
endif()

# ---- colata_cuda ------------------------------------------------------------
if(COLATA_WITH_CUDA)
    add_library(colata_cuda STATIC src/CudaBackend.cu src/DeviceSelect.cpp)
    # Un solo runtime CUDA: quello statico, che CMake già aggiunge (CMAKE_CUDA_RUNTIME_LIBRARY=Static).
    target_link_libraries(colata_cuda PUBLIC colata_core CUDA::cudart_static)
endif()

# ---- colata -----------------------------------------------------------------
add_executable(colata src/main.cpp)
target_link_libraries(colata PRIVATE colata_core $<TARGET_NAME_IF_EXISTS:colata_cuda>)

# ---- test -------------------------------------------------------------------
include(CTest)
if(BUILD_TESTING)
    include(FetchContent)
    FetchContent_Declare(googletest
        URL https://github.com/google/googletest/archive/refs/tags/v1.17.0.tar.gz
        URL_HASH SHA256=65fab701d9829d38cb77c14acdc431d2108bfdbf8979e40eb8ae567edf10b27c
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    set(INSTALL_GTEST OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(googletest)
    include(GoogleTest)

    add_executable(colata_tests_unit
        tests/unit/minimization_test.cpp
        tests/unit/model_cell_test.cpp
        tests/unit/synthetic_test.cpp
        tests/unit/ascii_grid_test.cpp
        tests/unit/config_test.cpp
        tests/unit/cli_test.cpp
        tests/unit/scenario_test.cpp)
    add_dependencies(colata_tests_unit colata)
    target_compile_definitions(colata_tests_unit PRIVATE COLATA_BIN="$<TARGET_FILE:colata>")
    target_link_libraries(colata_tests_unit PRIVATE colata_core GTest::gtest_main)
    gtest_discover_tests(colata_tests_unit PROPERTIES LABELS unit)

    add_executable(colata_tests_regression tests/regression/pilota_test.cpp)
    target_link_libraries(colata_tests_regression PRIVATE colata_core GTest::gtest_main)
    target_compile_definitions(colata_tests_regression PRIVATE COLATA_DATA_DIR="${PROJECT_SOURCE_DIR}/data"
        COLATA_GOLDEN_DIR="${PROJECT_SOURCE_DIR}/tests/regression/synthetic"
        COLATA_CONFIG_DIR="${PROJECT_SOURCE_DIR}/config")
    gtest_discover_tests(colata_tests_regression PROPERTIES LABELS regression)

    # M3: più processi. --oversubscribe e --bind-to none sono di OpenMPI (D: lo stack scelto, anche in cloud);
    # senza --bind-to none OpenMPI lega ogni rank a un core e i suoi thread OpenMP si contendono quel core.
    add_executable(colata_tests_mpi tests/mpi/mpi_test.cpp)
    target_link_libraries(colata_tests_mpi PRIVATE colata_core GTest::gtest)
    set(COLATA_MPIRUN ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG})
    set(COLATA_MPI_ENV OMP_NUM_THREADS=2 OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1)
    foreach(np 1 2 3 4)
        add_test(NAME Mpi.np${np} COMMAND ${COLATA_MPIRUN} ${np} --oversubscribe --bind-to none ${MPIEXEC_PREFLAGS}
                 $<TARGET_FILE:colata_tests_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(Mpi.np${np} PROPERTIES LABELS mpi PROCESSORS ${np} ENVIRONMENT "${COLATA_MPI_ENV}")
    endforeach()
    add_test(NAME Mpi.CliSameOutputWith1To4Ranks
             COMMAND ${PROJECT_SOURCE_DIR}/tests/mpi/cli_np.sh $<TARGET_FILE:colata> ${MPIEXEC_EXECUTABLE}
                     ${PROJECT_SOURCE_DIR}/tests/regression/synthetic)
    set_tests_properties(Mpi.CliSameOutputWith1To4Ranks PROPERTIES LABELS mpi PROCESSORS 4 ENVIRONMENT "${COLATA_MPI_ENV}")

    # M4: gli stessi test con CudaBackend contro CpuBackend seriale, bit per bit.
    #   gpu_host: src/CudaBackend.cu compilato da g++ con un finto runtime CUDA, sotto ASan. Gira ovunque.
    #   gpu:      GPU vera; saltati se manca. Solo nella build di verifica: altrove la FMA cambia i bit (D8).
    set(COLATA_HOST_CUDA ${PROJECT_SOURCE_DIR}/tests/gpu/host_cuda)
    set(COLATA_HOST_KERNELS ${CMAKE_CURRENT_BINARY_DIR}/CudaBackend_host.cpp)
    add_custom_command(OUTPUT ${COLATA_HOST_KERNELS}
        COMMAND sed -E -f ${COLATA_HOST_CUDA}/kernel.sed ${PROJECT_SOURCE_DIR}/src/CudaBackend.cu > ${COLATA_HOST_KERNELS}
        DEPENDS src/CudaBackend.cu ${COLATA_HOST_CUDA}/kernel.sed VERBATIM)
    add_executable(colata_tests_gpu_host tests/mpi/mpi_test.cpp src/DeviceSelect.cpp ${COLATA_HOST_KERNELS})
    target_include_directories(colata_tests_gpu_host BEFORE PRIVATE ${COLATA_HOST_CUDA})
    target_compile_options(colata_tests_gpu_host PRIVATE -fsanitize=address)
    target_link_options(colata_tests_gpu_host PRIVATE -fsanitize=address)
    target_link_libraries(colata_tests_gpu_host PRIVATE colata_core GTest::gtest)
    target_compile_definitions(colata_tests_gpu_host PRIVATE COLATA_TEST_CUDA)
    set(COLATA_GPU_TESTS gpu_host)
    if(COLATA_WITH_CUDA AND COLATA_VERIFY)
        add_executable(colata_tests_gpu tests/mpi/mpi_test.cpp)
        target_link_libraries(colata_tests_gpu PRIVATE colata_cuda GTest::gtest)
        target_compile_definitions(colata_tests_gpu PRIVATE COLATA_TEST_CUDA)
        list(APPEND COLATA_GPU_TESTS gpu)
    endif()
    foreach(label ${COLATA_GPU_TESTS})
        foreach(np 1 2 3 4)
            add_test(NAME ${label}.np${np} COMMAND ${COLATA_MPIRUN} ${np} --oversubscribe --bind-to none ${MPIEXEC_PREFLAGS}
                     $<TARGET_FILE:colata_tests_${label}> ${MPIEXEC_POSTFLAGS})
            # detect_leaks=0: OpenMPI non libera tutto alla chiusura.
            set_tests_properties(${label}.np${np} PROPERTIES LABELS ${label} PROCESSORS ${np}
                SKIP_REGULAR_EXPRESSION "SALTATO, GPU" ENVIRONMENT "${COLATA_MPI_ENV};ASAN_OPTIONS=detect_leaks=0")
        endforeach()
    endforeach()
endif()
