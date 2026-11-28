PROJECT(master)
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
  ADD_DEFINITIONS("-D__MPI_USED -O3")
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
  SET(LAPACK_LIBS  atlas cblas gslcblas  gfortran)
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
  ${DEV}/likelihood 
  ${DEV}/cpplapack .)

LINK_DIRECTORIES(. 
  ${DEV}/gnuplot_i/
  /sw/lib/gcc4/lib      
  )

IF(APPLE)
  INCLUDE_DIRECTORIES(/sw/include)
  LINK_DIRECTORIES(. 
    /sw/lib/gcc4.2/lib
    /sw/lib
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
  ${DEV}/likelihood/likelihood.cpp
  )

# Executables and "stand-alone " librairies
ADD_EXECUTABLE(master ${SRC} ${MPI})

# to #define __MPI_USED if needed :
#SET_TARGET_PROPERTIES(master PROPERTIES COMPILE_FLAGS -D__MPI_USED)

# Linkage
TARGET_LINK_LIBRARIES(master 
  ${GSL_LIBRARIES}
  ${FLTK_PLATFORM_DEPENDENT_LIBS}
  ${GNUPLOT_LIBS}
  ${LAPACK_LIBS})
