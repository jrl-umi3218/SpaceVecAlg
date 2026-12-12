#
# Copyright 2012-2025 CNRS-UM LIRMM, CNRS-AIST JRL
#

add_library(SpaceVecAlg INTERFACE)
if(COMMAND target_sources)
  target_sources(SpaceVecAlg INTERFACE ${HEADERS})
endif()
target_compile_features(SpaceVecAlg INTERFACE cxx_std_17)
if(MSVC)
  target_compile_options(SpaceVecAlg INTERFACE /source-charset:utf-8)
endif()
target_include_directories(
  SpaceVecAlg INTERFACE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
                        $<INSTALL_INTERFACE:include>)
target_link_libraries(SpaceVecAlg INTERFACE Eigen3::Eigen)

jrl_target_headers(
  SpaceVecAlg
  PUBLIC
  HEADERS
  ../src/SpaceVecAlg/fwd.h
  ../src/SpaceVecAlg/MotionVec.h
  ../src/SpaceVecAlg/ForceVec.h
  ../src/SpaceVecAlg/ImpedanceVec.h
  ../src/SpaceVecAlg/AdmittanceVec.h
  ../src/SpaceVecAlg/PTransform.h
  ../src/SpaceVecAlg/RBInertia.h
  ../src/SpaceVecAlg/ABInertia.h
  ../src/SpaceVecAlg/EigenTypedef.h
  ../src/SpaceVecAlg/EigenUtility.h
  ../src/SpaceVecAlg/Operators.h
  ../src/SpaceVecAlg/MathFunc.h
  ../src/SpaceVecAlg/Conversions.h
  ../src/SpaceVecAlg/SpaceVecAlg
  BASE_DIRS
  ../src)
set_target_properties(SpaceVecAlg PROPERTIES VERSION ${PROJECT_VERSION})

# Declare export components
jrl_add_export_component(NAME SpaceVecAlg TARGETS SpaceVecAlg)
