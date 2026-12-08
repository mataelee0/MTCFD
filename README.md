# MTCFD
AM 공정 중 laser scan에 따른 melt pool 형상, 거동을 예측함으로써 이에 따른 macroscopic defect 형성 및 기화로 인한 조성 변화를 예측하기 위한 Computational Fluid Dynamics simulation

# MTCFD
Repository containing code and data accompanying the paper "Thermo-Fluid Simulation-Based Sensitivity Analysis of Thermophysical Properties Affecting Keyhole Depth in Metal Additive Manufacturing".

This code is based on the OpenFOAM solver laserbeamFoam.
The original laserbeamFoam implementation is available at:
(https://github.com/laserbeamfoam/LaserbeamFoam.git)

This repository contains modified and extended versions of laserbeamFoam
developed for thermo-fluid simulations and sensitivity analysis of
keyhole depth in metal additive manufacturing.



## Requirements

The following software is required to compile and run MTCFD:

- Linux (Ubuntu 22.04 LTS is recommended)
- OpenFOAM Foundation version 10
- OpenMPI
- laserbeamFoam developed by Flint et al.

## Installation

### 1. Install OpenFOAM-10

On Ubuntu, OpenFOAM-10 can be installed using the following commands:

```bash
sudo sh -c "wget -O - https://dl.openfoam.org/gpg.key > /etc/apt/trusted.gpg.d/openfoam.asc"
sudo add-apt-repository http://dl.openfoam.org/ubuntu
sudo apt update
sudo apt install -y openfoam10
```

Set up the OpenFOAM environment:

```bash
source /opt/openfoam10/etc/bashrc
```

To automatically load the OpenFOAM environment in new terminals:

```bash
echo 'source /opt/openfoam10/etc/bashrc' >> ~/.bashrc
```

Verify the installation:

```bash
echo $WM_PROJECT_VERSION
mpirun --version
```

OpenMPI is generally installed as a dependency of OpenFOAM.
If it is not available, install it using:

```bash
sudo apt install -y openmpi-bin libopenmpi-dev
```

For other Linux distributions, installation from source may be required.

Official installation guides:

- Ubuntu: https://openfoam.org/download/10-ubuntu/
- Source code: https://openfoam.org/download/10-source/

### 2. Install laserbeamFoam

MTCFD is based on laserbeamFoam developed by Flint et al.
The `laserHeatSource` library provided by laserbeamFoam
is required to compile the MTCFD solver.

Clone the OpenFOAM-10-compatible branch:

```bash
cd ~
git clone -b Openfoam_org_main https://github.com/laserbeamfoam/LaserbeamFoam.git
cd LaserbeamFoam
```

Compile laserbeamFoam:

```bash
./Allwmake -j
```

Original repository:
https://github.com/laserbeamfoam/LaserbeamFoam

## Solver compilation

### 1. Download MTCFD

```bash
cd ~
git clone https://github.com/mataelee0/MTCFD.git
cd MTCFD/solver
```

### 2. Configure the library path

Before compilation, specify the include path to the
`laserHeatSource` library in `Make/options`.

Replace the existing absolute path to
`laserHeatSource/lnInclude` in the `EXE_INC` entry
with the path to your local laserbeamFoam installation.

For example:

```makefile
-I$(HOME)/LaserbeamFoam/src/laserHeatSource/lnInclude \
```

The path should be adjusted according to your installation
directory.

### 3. Compile the solver

```bash
./Allwmake
```

### 4. Verify the installation

After successful compilation, check the solver executable:

```bash
which laserbeamFoam
laserbeamFoam -help
```

The compiled solver can be executed from a simulation
case directory using:

```bash
laserbeamFoam
```

Note that MTCFD currently uses the same executable name
as the original laserbeamFoam solver.



## Case setup and execution
Simulation cases are provided in the following directories:
- run_stationary
- run_scanning

Before running the simulations, appropriate thermophysical properties
must be specified for each case.


### Running a simulation
From within either the run_stationary or run_scanning directory,
execute the following commands:
1. Generate the computational mesh:
```bash
blockMesh
```
2. Initialize fields:
```bash
cp -r initial/ 0/
setFields
```
3. Decompose the domain for parallel execution:
```bash
decomposePar
```

### Solver execution
Serial execution:
   laserbeamFoam
Parallel execution (example using 32 processors):
```bash
mpirun -np 32 laserbeamFoam -parallel >& log
```
