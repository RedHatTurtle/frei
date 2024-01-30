#!/bin/bash

# Define color variables for colored output if in interactive shell
# https://stackoverflow.com/questions/5947742/how-to-change-the-output-color-of-echo-in-linux
if [ "${-#*i}" == "$-" ]; then
    # Reset Formatting
    Color_Off='\033[0m'       # Text Reset

    # Regular Colors
    Black='\033[0;30m'        # Black
    Red='\033[0;31m'          # Red
    Green='\033[0;32m'        # Green
    Yellow='\033[0;33m'       # Yellow
    Blue='\033[0;34m'         # Blue
    Purple='\033[0;35m'       # Purple
    Cyan='\033[0;36m'         # Cyan
    White='\033[0;37m'        # White

    # Bold
    BBlack='\033[1;30m'       # Black
    BRed='\033[1;31m'         # Red
    BGreen='\033[1;32m'       # Green
    BYellow='\033[1;33m'      # Yellow
    BBlue='\033[1;34m'        # Blue
    BPurple='\033[1;35m'      # Purple
    BCyan='\033[1;36m'        # Cyan
    BWhite='\033[1;37m'       # White

    # Underline
    UBlack='\033[4;30m'       # Black
    URed='\033[4;31m'         # Red
    UGreen='\033[4;32m'       # Green
    UYellow='\033[4;33m'      # Yellow
    UBlue='\033[4;34m'        # Blue
    UPurple='\033[4;35m'      # Purple
    UCyan='\033[4;36m'        # Cyan
    UWhite='\033[4;37m'       # White

    # Background
    On_Black='\033[40m'       # Black
    On_Red='\033[41m'         # Red
    On_Green='\033[42m'       # Green
    On_Yellow='\033[43m'      # Yellow
    On_Blue='\033[44m'        # Blue
    On_Purple='\033[45m'      # Purple
    On_Cyan='\033[46m'        # Cyan
    On_White='\033[47m'       # White

    # High Intensity
    IBlack='\033[0;90m'       # Black
    IRed='\033[0;91m'         # Red
    IGreen='\033[0;92m'       # Green
    IYellow='\033[0;93m'      # Yellow
    IBlue='\033[0;94m'        # Blue
    IPurple='\033[0;95m'      # Purple
    ICyan='\033[0;96m'        # Cyan
    IWhite='\033[0;97m'       # White

    # Bold High Intensity
    BIBlack='\033[1;90m'      # Black
    BIRed='\033[1;91m'        # Red
    BIGreen='\033[1;92m'      # Green
    BIYellow='\033[1;93m'     # Yellow
    BIBlue='\033[1;94m'       # Blue
    BIPurple='\033[1;95m'     # Purple
    BICyan='\033[1;96m'       # Cyan
    BIWhite='\033[1;97m'      # White

    # High Intensity backgrounds
    On_IBlack='\033[0;100m'   # Black
    On_IRed='\033[0;101m'     # Red
    On_IGreen='\033[0;102m'   # Green
    On_IYellow='\033[0;103m'  # Yellow
    On_IBlue='\033[0;104m'    # Blue
    On_IPurple='\033[0;105m'  # Purple
    On_ICyan='\033[0;106m'    # Cyan
    On_IWhite='\033[0;107m'   # White
fi

# Default successful and failed build messages
MSG_DONE="${BGreen}Done${Color_Off}"
MSG_FAIL="${BRed}Fail${Color_Off}"

##################################################
###   Build Tests                              ###
##################################################

echo
echo "------------------------------------------------------------"
echo
echo -e "Building Polynomials Tests:"
chpl -o tests/polynomials_tests                                   \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Polynomials     src/polynomials.chpl           \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/polynomials_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Quadrature Tests:"
chpl -o tests/quadrature_tests                                    \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Quadrature      src/quadrature.chpl            \
                                   src/polynomials.chpl           \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/quadrature_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Interpolation Tests:"
chpl -o tests/interpolation_tests                                 \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Interpolation   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/interpolation_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Projection Tests:"
chpl -o tests/projection_tests                                    \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     -I $CBLAS_DIR                                                \
     -L $BLAS_LIBS -lcblas                                        \
     -I $LAPACKE_INCLUDE_DIR                                      \
     -L $LIBGFORTRAN -lgfortran                                   \
     -L $LAPACK_BINARIES -llapacke                                \
     --main-module Projection      src/projection.chpl            \
                                   src/quadrature.chpl            \
                                   src/polynomials.chpl           \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/projection_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Correction Tests:"
chpl -o tests/correction_tests                                    \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Correction      src/correction.chpl            \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/input.chpl                 \
                                   src/mapping.chpl               \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/config.chpl                \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/correction_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Dimensional Tests:"
chpl -o tests/dimensional_tests                                   \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Dimensional     src/dimensional.chpl           \
                                   src/flux.chpl                  \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/dimensional_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Gmesh Tests:"
chpl -o tests/gmesh_tests                                         \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Gmesh           src/gmesh.chpl                 \
                                   src/mesh.chpl                  \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/mapping.chpl               \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/gmesh_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Mesh Tests:"
chpl -o tests/mesh_tests                                          \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Mesh            src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/polynomials.chpl           \
                                   src/interpolation.chpl         \
                                   src/mapping.chpl               \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/mesh_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building FRMesh Tests:"
chpl -o tests/frmesh_tests                                        \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     -L $LIBGFORTRAN -lgfortran                                   \
     -I $CBLAS_DIR                                                \
     -L $BLAS_LIBS -lcblas                                        \
     -I $LAPACKE_INCLUDE_DIR                                      \
     -L $LAPACK_BINARIES -llapacke                                \
     --main-module FRMesh          src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/mapping.chpl               \
                                   src/config.chpl                \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/frmesh_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Mapping Tests:"
chpl -o tests/mapping_tests                                       \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     -I $CBLAS_DIR                                                \
     -L $BLAS_LIBS -lcblas                                        \
     -I $LAPACKE_INCLUDE_DIR                                      \
     -L $LIBGFORTRAN -lgfortran                                   \
     -L $LAPACK_BINARIES -llapacke                                \
     --main-module Mapping         src/mapping.chpl               \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
     2>&1 | tee tests/mapping_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Flux Tests:"
chpl -o tests/flux_tests                                          \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Flux src/flux.chpl                             \
                        src/parameters.chpl                       \
                        src/testing.chpl                          \
    2>&1 | tee tests/flux_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Riemann Tests:"
chpl -o tests/riemann_tests                                       \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     -L $LIBGFORTRAN -lgfortran                                   \
     -I $CBLAS_DIR                                                \
     -L $BLAS_LIBS -lcblas                                        \
     -I $LAPACKE_INCLUDE_DIR                                      \
     -L $LAPACK_BINARIES -llapacke                                \
     --main-module Riemann         src/riemann.chpl               \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/flux.chpl                  \
                                   src/input.chpl                 \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/mapping.chpl               \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/riemann_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo "Building Ringleb Tests:"
chpl -o tests/ringleb_tests                                       \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Ringleb         src/ringleb.chpl               \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/input.chpl                 \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/flux.chpl                  \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/mapping.chpl               \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
   2>&1 | tee tests/ringleb_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Init Tests:"
chpl -o tests/init_tests                                          \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Init            src/init.chpl                  \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/ringleb.chpl               \
                                   src/dimensional.chpl           \
                                   src/flux.chpl                  \
                                   src/config.chpl                \
                                   src/input.chpl                 \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/mapping.chpl               \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/init_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Boundary Tests:"
chpl -o tests/boundary_tests                                      \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module Boundary        src/boundary.chpl              \
                                   src/interpolation.chpl         \
                                   src/polynomials.chpl           \
                                   src/init.chpl                  \
                                   src/ringleb.chpl               \
                                   src/dimensional.chpl           \
                                   src/flux.chpl                  \
                                   src/frmesh.chpl                \
                                   src/temporal.chpl              \
                                   src/mesh.chpl                  \
                                   src/gmesh.chpl                 \
                                   src/mapping.chpl               \
                                   src/config.chpl                \
                                   src/input.chpl                 \
                                   src/functions/determinant.chpl \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/boundary_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building Limiter Tests:"
chpl -o tests/limiter_tests                                       \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     -L $LIBGFORTRAN -lgfortran                                   \
     -I $CBLAS_DIR                                                \
     -L $BLAS_LIBS -lcblas                                        \
     -I $LAPACKE_INCLUDE_DIR                                      \
     -L $LAPACK_BINARIES -llapacke                                \
     --main-module Limiter         src/limiter.chpl               \
                                   src/projection.chpl            \
                                   src/quadrature.chpl            \
                                   src/polynomials.chpl           \
                                   src/functions/sorttuple.chpl   \
                                   src/parameters.chpl            \
                                   src/testing.chpl               \
    2>&1 | tee tests/limiter_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo
echo -e "Building FR Tests:"
chpl -o tests/fr_tests                                            \
     --warnings                                                   \
     --warn-unstable                                              \
     --detailed-errors                                            \
     --main-module FR              src/fr.chpl                    \
                                   src/testing.chpl               \
    2>&1 | tee tests/fr_build.log
if [ ${PIPESTATUS[0]} -eq 0 ]; then
  echo -e $MSG_DONE
else
  echo -e $MSG_FAIL
fi
echo
echo "------------------------------------------------------------"
echo

##################################################
###   Run tests and output to file             ###
##################################################
echo -e "Running Tests..."
echo

./tests/polynomials_tests   &> tests/polynomials_tests.log
./tests/quadrature_tests    &> tests/quadrature_tests.log
./tests/interpolation_tests &> tests/interpolation_tests.log
./tests/projection_tests    &> tests/projection_tests.log

./tests/correction_tests    &> tests/correction_tests.log
./tests/dimensional_tests   &> tests/dimensional_tests.log

./tests/gmesh_tests         &> tests/gmesh_tests.log
./tests/mesh_tests          &> tests/mesh_tests.log
./tests/frmesh_tests        &> tests/frmesh_tests.log
./tests/mapping_tests       &> tests/mapping_tests.log

./tests/flux_tests          &> tests/flux_tests.log
./tests/riemann_tests       &> tests/riemann_tests.log

./tests/ringleb_tests       &> tests/ringleb_tests.log
./tests/init_tests          &> tests/init_tests.log
./tests/boundary_tests      &> tests/boundary_tests.log
./tests/limiter_tests       &> tests/limiter_tests.log

./tests/fr_tests            &> tests/fr_tests.log
echo -e "Done"
echo
echo "------------------------------------------------------------"
echo
