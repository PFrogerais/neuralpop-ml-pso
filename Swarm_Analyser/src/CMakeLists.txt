PROJECT(Swarm_Analyser)
        # GSL
SET(DEV $ENV{DEV})

SET(GSL_LIBRARIES gsl gslcblas)
SET(FLTK_PLATFORM_DEPENDENT_LIBS
    "-lfltk -lfltk_gl -framework Carbon -framework ApplicationServices")


# Include et Link Directories
INCLUDE_DIRECTORIES(
    /sw/include/
    ${DEV}/gnuplot_i/src
    ${DEV}/fltk_widgets
    .)

LINK_DIRECTORIES(
    /sw/lib/
    ${DEV}/gnuplot_i/ 
    .)


SET(GNUPLOT_LIBS gnuplot_i)

# Executables and "stand-alone " librairies
ADD_EXECUTABLE (Swarm_Analyser
    ${DEV}/fltk_widgets/swarm_widget.cxx
    Main.cpp
    swarm_ui.cxx
)
# Linkage
TARGET_LINK_LIBRARIES(Swarm_Analyser
    ${GNUPLOT_LIBS}
    ${FLTK_PLATFORM_DEPENDENT_LIBS}
    ${GSL_LIBRARIES}
)




