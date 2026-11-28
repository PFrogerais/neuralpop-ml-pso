PROJECT(slave)
cmake_minimum_required(VERSION 2.6)

SET(CMAKE_CXX_COMPILER mpic++)

# Definitions
SET(DEV $ENV{DEV})
ADD_DEFINITIONS("-O3 -D __MPI_USED ")

# External Libraries

IF(APPLE)
  SET(GSL_LIBRARIES gsl)
  SET(LAPACK_LIBS  LAPACK BLAS)
ELSE(APPLE)
  SET(GSL_LIBRARIES gsl)
  SET(LAPACK_LIBS  lapack)
ENDIF(APPLE)


# Include et Link Directories

INCLUDE_DIRECTORIES(
  ${DEV}/particle_swarm 
  ${DEV}/mpi_communicator
  ${DEV}/filters
  ${DEV}/models
  ${DEV}/moment
  /usr/local/include/cpplapack .)
LINK_DIRECTORIES(
/Developer/SDKs/MacOSX10.4u.sdk/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/
  )
IF(APPLE)
  INCLUDE_DIRECTORIES(/sw/include)
  LINK_DIRECTORIES(. 
    )
ENDIF(APPLE)


# Sources
SET(SRC slave.cpp
  ${DEV}/filters/filter_tools.cpp
  ${DEV}/models/hippocamp_model.cpp
  ${DEV}/particle_swarm/mpi_tools.cpp
  ${DEV}/moment/moment_function.cpp
  ${DEV}/models/gaussian_nonlinear_model.cpp
  ${DEV}/models/continuous_discrete_model.cpp
  ${DEV}/mpi_communicator/mpi_communicator.cpp
  )


# Executables and "stand-alone " librairies
ADD_EXECUTABLE(slave ${SRC})

# Linkage
TARGET_LINK_LIBRARIES(slave ${GSL_LIBRARIES}     ${LAPACK_LIBS})

