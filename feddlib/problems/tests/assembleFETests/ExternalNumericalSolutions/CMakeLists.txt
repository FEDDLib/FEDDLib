add_custom_target(copy_test_data ALL
    COMMAND ${CMAKE_COMMAND} -E copy_directory
        "${CMAKE_CURRENT_SOURCE_DIR}/parameterFiles"
        "${CMAKE_CURRENT_BINARY_DIR}/parameterFiles"
    COMMENT "Copying test parameter files"
)

# Copy test input directories to the binary directory
file(COPY
    "${CMAKE_CURRENT_SOURCE_DIR}/meshes"
    "${CMAKE_CURRENT_SOURCE_DIR}/ReferenceSolutions"
    DESTINATION "${CMAKE_CURRENT_BINARY_DIR}"
)

tribits_add_executable(
	e2eTest_steadyNavierStokesNewtonian2D
	SOURCES steadyNavierStokesNewtonian2D.cpp
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_benchmark
	ARGS "--problemfile=parameterFiles/Steady_benchmark_h01/parametersProblem.xml --solverfile=parameterFiles/Steady_benchmark_h01/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_channel
	ARGS "--problemfile=parameterFiles/Steady_channel_h01/parametersProblem.xml --solverfile=parameterFiles/Steady_channel_h01/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_vessel1
	ARGS "--problemfile=parameterFiles/Steady_vessel1_h01/parametersProblem.xml --solverfile=parameterFiles/Steady_vessel1_h01/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_backward_facing_step
	ARGS "--problemfile=parameterFiles/Steady_backward-facing_step_h01/parametersProblem.xml --solverfile=parameterFiles/Steady_backward-facing_step_h01/parametersSolver.xml"
	NUM_MPI_PROCS 1
)



# Runtime tiers from the laptop baseline in doc/TestRuntimes.md.
feddlib_set_test_runtimes(
    DEFAULT Low
    	${PACKAGE_NAME}_tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_benchmark
    	${PACKAGE_NAME}_tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_channel
    	${PACKAGE_NAME}_tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_vessel1
    MEDIUM
    	${PACKAGE_NAME}_tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_backward_facing_step
    HIGH
)
