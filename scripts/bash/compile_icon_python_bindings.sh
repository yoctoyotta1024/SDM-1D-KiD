#!/bin/bash

### script to compile ICON's python bindings
### either for Levante HPC or a generic "vanilla" computer
### _NOTE_: requires pybind11 from the "build" dependency group, i.e. first do:
### uv sync --group build

### ------------------ input parameters ---------------- ###
### ------- You may want to edit these lines to -------- ###
### --------- specify your build configuration --------- ###
### ---------------------------------------------------- ###

### ------------- generic input parameters ------------- ###
### _NOTE_: best to use absolute paths here
machine=${1:-"levante"}                                    # machine, either "levante" or "vanilla"
path2sdm1dkid=${2:-"/home/m/m300950/SDM-1D-KiD"}           # path to SDM-1D-KiD repository
path2build=${3:-"/home/m/m300950/SDM-1D-KiD/build_icon"}   # path to build directory (will be created)
python=${4:-"/home/m/m300950/SDM-1D-KiD/.venv/bin/python"} # path to sdm1dkid python interpreter
### ---------------------------------------------------- ###

### --------- extra build parameters for ICON ---------- ###
### _NOTE_: most build flags for ICON are already set in src/extern/icon/CMakeLists.txt
icon_build_flags="-DPython_EXECUTABLE=${python} -Dpybind11_DIR=$(${python} -m pybind11 --cmakedir)"
make_clean=false                                           # == "true" or otherwise false
executable="aes_muphys_py"
path2source=${path2sdm1dkid}/src/extern/icon
cmake_nproc=16
### ---------------------------------------------------- ###

### ---------------------------------------------------- ###
### ---------------------------------------------------- ###
### ---------------------------------------------------- ###

### ------------------ check arguments ----------------- ###
if [[ "${machine}" != "levante" && "${machine}" != "vanilla" ]]; then
    echo "Error: ${machine} machine not recognised. Please choose either 'levante' or 'vanilla'"
    exit 1
fi

if [ "${path2source}" == "${path2build}" ]
then
    echo "Error: build directory cannot match source directory"
    exit 1
fi
if ! "${python}" -m pybind11 --cmakedir > /dev/null 2>&1
then
    echo "Error: pybind11 not found for ${python}. Please first do 'uv sync --group build'"
    exit 1
fi

mkdir -p "${path2build}"
path2build="$(cd "${path2build}" && pwd)"
### ---------------------------------------------------- ###

### ----------------- set ICON flags ------------------- ###
ICON_BUILD_FLAGS="${icon_build_flags}"
ICON_KOKKOS_BASIC_FLAGS="-DKokkos_ARCH_NATIVE=ON -DKokkos_ENABLE_SERIAL=ON"
ICON_KOKKOS_HOST_FLAGS="-DKokkos_ENABLE_OPENMP=ON"
ICON_KOKKOS_DEVICE_FLAGS=""
### ---------------------------------------------------- ###

### ---- set relevant packages and compiler settings --- ###
source "${path2sdm1dkid}/scripts/bash/helpers/${machine}.sh"
load_build_packages
### ---------------------------------------------------- ###

### ----------------- print build bindings ------------- ###
echo "### --------------- Build Inputs -------------- ###"
echo "machine=${machine}"
echo "python=${python}"
echo "source directory=${path2source}"
echo "build directory=${path2build}"
echo "CMAKE_CXX_COMPILER=${cxx_compiler}"
echo "CMAKE_C_COMPILER=${c_compiler}"
echo "CMAKE_Fortran_COMPILER=${f90_compiler}"
echo "CMAKE_CXX_FLAGS="${cxx_flags_icon}""

echo "ICON_BUILD_FLAGS=${ICON_BUILD_FLAGS}"
echo "ICON_KOKKOS_FLAGS=${ICON_KOKKOS_BASIC_FLAGS}\
  ${ICON_KOKKOS_HOST_FLAGS} ${ICON_KOKKOS_DEVICE_FLAGS}"
echo "### ------------------------------------------- ###"
### ---------------------------------------------------- ###

### ------------------- build bindings ----------------- ###
cmake -DCMAKE_CXX_COMPILER=${cxx_compiler} \
  -DCMAKE_C_COMPILER=${c_compiler} \
  -DCMAKE_Fortran_COMPILER=${f90_compiler} \
  -DCMAKE_CXX_FLAGS="${cxx_flags_icon}" \
  -DCMAKE_BUILD_TYPE=Release \
  -S ${path2source} -B ${path2build} \
  ${ICON_KOKKOS_BASIC_FLAGS} ${ICON_KOKKOS_HOST_FLAGS} ${ICON_KOKKOS_DEVICE_FLAGS} \
  ${ICON_BUILD_FLAGS}
### ---------------------------------------------------- ###

### ------------------ compile bindings ---------------- ###
cmd="cd ${path2build}"
echo ${cmd}
eval ${cmd}

if [ "${make_clean}" == "true" ]
then
  cmd="make clean"
  echo ${cmd}
  eval ${cmd}
fi

cmd="make -j ${cmake_nproc} ${executable}"
echo ${cmd}
eval ${cmd}
### ---------------------------------------------------- ###
