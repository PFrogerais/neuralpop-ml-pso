PROJECT(master)

cmake_minimum_required(VERSION 2.6)
SET(DEV $ENV{DEV})
# MPI 
IF(NOT DEFINED MPI_USED)
  SET(MPI_USED 0)
ENDIF(NOT DEFINED MPI_USED)

IF(${MPI_USED})
  MESSAGE("-- MPI used")
  SET(CMAKE_CXX_COMPILER mpic++)
  SET(MPI 
    ${DEV}/mpi_communicator/mpi_communicator.cpp 
    ${DEV}/particle_swarm/mpi_tools.cpp
    )
  ADD_DEFINITIONS("-O3 -D__MPI_USED")
ELSE(${MPI_USED})
  MESSAGE("-- MPI unused")
  SET(CMAKE_CXX_COMPILER g++)
  ADD_DEFINITIONS("-g -O3")
ENDIF(${MPI_USED})

# Libraries :

SET(COMMON ../common)
IF(APPLE)
  MESSAGE("-- APPLE Configuration")
  SET(GSL_LIBRARIES gsl)
  SET(LAPACK_LIBS  LAPACK BLAS)
  LINK_DIRECTORIES(
    /Developer/SDKs/MacOSX10.4u.sdk/System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/
    )

ELSE(APPLE)
  MESSAGE("-- LINUX Configuration")
  SET(GSL_LIBRARIES gsl)
  SET(LAPACK_LIBS  lapack )
ENDIF(APPLE)

SET(GNUPLOT_LIBS gnuplot_i)

# Include et Link Directories
INCLUDE_DIRECTORIES(
  ${COMMON}/
  ${DEV}/mpi_communicator
  ${DEV}/particle_swarm 
  ${DEV}/filters
  ${DEV}/models
  ${DEV}/signal
  ${DEV}/gnuplot_i/src 
  ${DEV}/moment 
  /usr/local/include/cpplapack .)

LINK_DIRECTORIES(. 
  ${DEV}/gnuplot_i/     
  )

IF(APPLE)
  INCLUDE_DIRECTORIES(/sw/include)
  LINK_DIRECTORIES(. 
    /sw/lib/gcc4.2/lib
    /sw/lib
    /usr/local/lib
    )
ENDIF(APPLE)

# Sources
SET(SRC
  master.cpp
  ${COMMON}/tools.cpp
  ${DEV}/filters/filter_tools.cpp
  ${DEV}/models/gaussian_nonlinear_model.cpp
  ${DEV}/models/continuous_discrete_model.cpp
  ${DEV}/models/hippocamp_model.cpp
  ${DEV}/moment/moment_function.cpp
  )

# Executables and "stand-alone " librairies
ADD_EXECUTABLE(master ${SRC} ${MPI})

# Linkage
TARGET_LINK_LIBRARIES(master 
  ${GSL_LIBRARIES}
  ${GNUPLOT_LIBS}
  ${LAPACK_LIBS})
