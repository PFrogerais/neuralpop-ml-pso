PROJECT(mosw_probe)
ADD_DEFINITIONS(-g)
# Definitions

SET(DEV $ENV{DEV})

IF(APPLE)
  SET(FLTK_PLATFORM_DEPENDENT_LIBS "-lfltk -lfltk_gl -framework Carbon -framework ApplicationServices")
  
  SET(LAPACK_LIBS " -framework Accelerate -framework vecLIB")

ELSE(APPLE)
  SET(FLTK_PLATFORM_DEPENDENT_LIBS
       "-lfltk ")
     SET(LAPACK_LIBS  atlas cblas)
ENDIF(APPLE)



# External Libraries
	# GSL
SET(GSL_LIBRARIES gsl)
	# BLAS
# SET(BLAS_LIBRARIES blas)
SET(GNUPLOT_LIBS gnuplot_i)

# Include et Link Directories
INCLUDE_DIRECTORIES(
    /sw/include 
    ../common
    ${DEV}/fltk_widgets
    ${DEV}/particle_swarm 
    ${DEV}/filters
    ${DEV}/models
    ${DEV}/signal
    ${DEV}/gnuplot_i/src 
    ${DEV}/moment 
    /usr/local/include/cpplapack .)

LINK_DIRECTORIES(
  /sw/lib 
  /usr/local/lib
  ${DEV}/gnuplot_i/ 
  )

# Sources
SET(SRC
    probe.cxx   MOM_SW.cxx
    ../common/tools.cpp
    ${DEV}/fltk_widgets/swarm_widget.cxx
    ${DEV}/fltk_widgets/hippo_widget.cxx
    ${DEV}/fltk_widgets/signal_widget.cxx
    ${DEV}/fltk_widgets/select_signal_widget.cxx
    ${DEV}/fltk_widgets/swarm_parameters_widget.cxx
    ${DEV}/fltk_widgets/import_data_widget.cxx
    ${DEV}/filters/filter_tools.cpp
    ${DEV}/models/hippocamp_model.cpp
    ${DEV}/models/gaussian_nonlinear_model.cpp
    ${DEV}/models/continuous_discrete_model.cpp
    ${DEV}/moment/moment_function.cpp
)

# Executables and "stand-alone " librairies
ADD_EXECUTABLE(mosw_probe ${SRC})

# Linkage
TARGET_LINK_LIBRARIES(mosw_probe
    ${GSL_LIBRARIES}
    ${FLTK_PLATFORM_DEPENDENT_LIBS}
    ${GNUPLOT_LIBS}
    ${LAPACK_LIBS})

# FOR INSTALL :
INSTALL(TARGETS mosw_probe
	DESTINATION /usr/local/bin)
