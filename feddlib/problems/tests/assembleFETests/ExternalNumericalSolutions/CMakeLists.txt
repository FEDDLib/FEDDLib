
############# Steady-state Newtonian Navier-Stokes #################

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
	ARGS "--problemfile=parameterFiles/Steady/straightChannelWithObstacle/parametersProblem.xml --solverfile=parameterFiles/Steady/straightChannelWithObstacle/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_channel
	ARGS "--problemfile=parameterFiles/Steady/straightChannel/parametersProblem.xml --solverfile=parameterFiles/Steady/straightChannel/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_vessel1
	ARGS "--problemfile=parameterFiles/Steady/curvedChannel/parametersProblem.xml --solverfile=parameterFiles/Steady/curvedChannel/parametersSolver.xml"
	NUM_MPI_PROCS 1
)

tribits_add_test(
	e2eTest_steadyNavierStokesNewtonian2D
	NAME tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_backward_facing_step
	ARGS "--problemfile=parameterFiles/Steady/backwardFacingStep/parametersProblem.xml --solverfile=parameterFiles/Steady/backwardFacingStep/parametersSolver.xml"
	NUM_MPI_PROCS 1
)



############# Unsteady Newtonian Navier-Stokes ########################################

add_custom_target(copy_test_data_ExternalNumericalSolutions ALL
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

# 2D, unsteady, Newtonian Navier-Stokes
tribits_add_executable(
		e2eTest_unsteadyNavierStokesNewtonian2D
		SOURCES unsteadyNavierStokesNewtonian2D.cpp
)

set(BDF1_steps 1step 20steps)
set(BDF2_steps 2steps 20steps)
foreach(method IN ITEMS BDF1 BDF2)
    foreach(steps IN LISTS ${method}_steps)
        foreach(mesh IN ITEMS straightChannel curvedChannel straightChannelWithObstacle backwardFacingStep)
            set(parameters "parameterFiles/Unsteady_${method}/${mesh}/${steps}")

            tribits_add_test(
                e2eTest_unsteadyNavierStokesNewtonian2D
                NAME tests_assembleFETests_unsteadyNavierStokesNewtonian2D_${method}_${steps}_${mesh}
                ARGS "--problemfile=${parameters}/parametersProblem.xml --solverfile=${parameters}/parametersSolver.xml"
                NUM_MPI_PROCS 1
                ADDED_TESTS_NAMES_OUT unsteady_test_names
            )
            if(unsteady_test_names)
                # The time solver writes diagnostics to shared filenames in this directory.
                set_tests_properties(${unsteady_test_names} PROPERTIES RESOURCE_LOCK unsteadyNavierStokesOutput)
            endif()
        endforeach()
    endforeach()
endforeach()

########### Steady-state generalized Newtonian fluids (GNF) #########################

add_custom_target(copy_test_data_ExternalNumericalSolutions_steadyGeneralizedNewtonian ALL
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

# 2D, steady, generalized Newtonian Navier-Stokes
tribits_add_executable(
		e2eTest_steadyGeneralizedNewtonian2D
		SOURCES steadyGeneralizedNewtonian2D.cpp
)

foreach(mesh IN ITEMS straightChannel curvedChannel straightChannelWithObstacle backwardFacingStep)
    foreach(viscosityModel IN ITEMS PowerLaw Carreau CarreauYasuda)
    	set(parameters "parameterFiles/SteadyGeneralizedNewtonian/${mesh}/${viscosityModel}")

	tribits_add_test(
                e2eTest_steadyGeneralizedNewtonian2D
		NAME tests_assembleFETests_steadyGeneralizedNewtonian2D_${mesh}_${viscosityModel}
		ARGS "--problemfile=${parameters}/parametersProblem.xml --solverfile=${parameters}/parametersSolver.xml"
                NUM_MPI_PROCS 1
                ADDED_TESTS_NAMES_OUT steadyGeneralizedNewtonian_test_names
		)
		if(steadyGeneralizedNewtonian_test_names)
		# The time solver writes diagnostics to shared filenames in this directory.
		set_tests_properties(${steadyGeneralizedNewtonian_test_names} PROPERTIES RESOURCE_LOCK steadyGeneralizedNewtonianOutput)
		endif()
      endforeach()
endforeach() 

# Runtime tiers from the laptop baseline in doc/TestRuntimes.md.
feddlib_set_test_runtimes(
    DEFAULT Low
    MEDIUM
    	${PACKAGE_NAME}_tests_assembleFETests_steadyNavierStokes_Newtonian_2D_P2P1_backward_facing_step
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF1_20steps_straightChannel
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF2_2steps_backwardFacingStep
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF2_20steps_straightChannel
    	${PACKAGE_NAME}_tests_assembleFETests_steadyGeneralizedNewtonian2D_backwardFacingStep_Carreau
    	${PACKAGE_NAME}_tests_assembleFETests_steadyGeneralizedNewtonian2D_backwardFacingStep_CarreauYasuda
    HIGH
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF1_20steps_curvedChannel
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF1_20steps_straightChannelWithObstacle
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF1_20steps_backwardFacingStep
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF2_20steps_curvedChannel
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF2_20steps_straightChannelWithObstacle
    	${PACKAGE_NAME}_tests_assembleFETests_unsteadyNavierStokesNewtonian2D_BDF2_20steps_backwardFacingStep
    	${PACKAGE_NAME}_tests_assembleFETests_steadyGeneralizedNewtonian2D_backwardFacingStep_PowerLaw  	
)	
