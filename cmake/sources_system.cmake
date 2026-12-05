# CMakeLists.txt for subdirectory System of ParMooN project. 
# Use only as subproject of ParMooN.
# 
# Change history:
# 2015/08/20 Clemens Bartsch: Rework to supply 2D and 3D library at once.
#

# Include header files. 
list(APPEND PARMOON_INCLUDE_DIRS "include/System")

# Source files to be added to the 2D library.
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/ConvectionDiffusion.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/ConvectionDiffusion_AFC.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/NavierStokes.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/AdaptiveTimeLoop.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusionTR.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeNavierStokesSPG.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeNavierStokes_Variational.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/SlabKrylov.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/NSE_SPG_ErrorEstimator.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/NavierStokes_DG.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/Darcy.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion_VariationalAFC.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion_VariationalSUPG.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/VariationalAdaptiveTimeLoop.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion_AdaptiveAFC.C")
list(APPEND SYST_SOURCES_2D "${PROJECT_SOURCE_DIR}/src/System/TimeNavierStokes.C")

# Source files to be added to the 3D library.
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/ConvectionDiffusion.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/ConvectionDiffusion_AFC.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/NavierStokes.C")
#list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/NavierStokes_DG.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/Darcy.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion_VariationalAFC.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/TimeConvectionDiffusion_VariationalSUPG.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/VariationalAdaptiveTimeLoop.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/TetP2Tools.C")
list(APPEND SYST_SOURCES_3D "${PROJECT_SOURCE_DIR}/src/System/TimeNavierStokes.C")

# Source files to be added to both 2D and 3D library
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/VariationalSlabSolver.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/Residuals.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/WindkesselBoundary.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/Simplified/SimplifiedInfo.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/Simplified/Helmholtz.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/Simplified/Poisson.C")
list(APPEND SYST_SOURCES "${PROJECT_SOURCE_DIR}/src/System/Simplified/Stokes.C")

list(APPEND PARMOON_SOURCES_2D ${SYST_SOURCES} ${SYST_SOURCES_2D})
list(APPEND PARMOON_SOURCES_3D ${SYST_SOURCES} ${SYST_SOURCES_3D})
