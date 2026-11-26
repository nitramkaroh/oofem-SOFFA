function(add_oofem_sm_test target source input)
    # Link the same object files as the standalone solver. The tests exercise
    # evaluator methods that are not part of the shared-library API.
    add_executable (${target} ${source} ${LIBS})
    add_dependencies (${target} version)
    target_link_libraries (${target} ${EXT_LIBS})
    if (USE_MFRONT)
        target_link_libraries (${target} mgis::MFrontGenericInterface)
    endif ()
    if (USE_SHARED_LIB)
        target_compile_definitions (${target} PRIVATE liboofem_EXPORTS)
    endif ()

    set (run_dir "${CMAKE_CURRENT_BINARY_DIR}/${target}-run")
    file (MAKE_DIRECTORY "${run_dir}")
    add_test (NAME ${target} WORKING_DIRECTORY "${run_dir}"
        COMMAND ${target} "${input}" ${ARGN})
endfunction ()

add_oofem_sm_test (test_iga_nurbs3d_gradient iga-nurbs3d-gradient.cpp
    "${CMAKE_CURRENT_SOURCE_DIR}/data/iga-nurbs3d-gradient.in")

add_oofem_sm_test (test_surface_mechanics surface_mechanics.cpp
    "${CMAKE_CURRENT_SOURCE_DIR}/../sm/iga-nurbs-surface3d-general.in"
    "${CMAKE_CURRENT_BINARY_DIR}/test_surface_mechanics-run")

if (USE_EIGEN AND USE_SPECTRA)
    add_oofem_sm_test (test_eigen_stability eigen-stability.cpp "")
endif ()

