PROJECT(slave)
SET(CMAKE_CXX_COMPILER mpic++)

# Definitions
SET(DEV $ENV{DEV})
ADD_DEFINITIONS(" -D__MPI_USED")

# External Libraries

IF(APPLE)
  SET(GSL_LIBRARIES gsl)
  SET(LAPACK_LIBS  lapack blas gfortran)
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
  ${DEV}/likelihood
  ${DEV}/cpplapack .)

IF(APPLE)
  INCLUDE_DIRECTORIES(/sw/include)
  LINK_DIRECTORIES(. 
    /sw/lib/gcc4.2/lib
    /sw/lib
    )
ENDIF(APPLE)


# Sources
SET(SRC slave.cpp
  ${DEV}/filters/filter_tools.cpp
  ${DEV}/models/hippocamp_model.cpp
  ${DEV}/particle_swarm/mpi_tools.cpp
  ${DEV}/likelihood/likelihood.cpp
  ${DEV}/models/gaussian_nonlinear_model.cpp
  ${DEV}/models/continuous_discrete_model.cpp
  ${DEV}/mpi_communicator/mpi_communicator.cpp
  )


# Executables and "stand-alone " librairies
ADD_EXECUTABLE(slave ${SRC})

# Linkage
TARGET_LINK_LIBRARIES(slave ${GSL_LIBRARIES}     ${LAPACK_LIBS})

