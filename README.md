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

### 1. Install build tools and dependencies

Before installing and compiling the required software,
install the necessary build tools and development libraries.

For Ubuntu, run:

```bash
sudo apt update

sudo apt install -y build-essential git wget \
    flex bison cmake \
    zlib1g-dev \
    libboost-system-dev libboost-thread-dev \
    libreadline-dev libncurses-dev \
    libscotch-dev libptscotch-dev
```

These packages include compilers, build tools, and libraries
used for compiling OpenFOAM and its related solvers.

Additional dependencies may be required depending on
the Linux distribution and installation method.

### 2. Install OpenMPI

OpenMPI is required for parallel simulations.

Check whether OpenMPI is already installed:

```bash
ompi_info --version
```

If OpenMPI or its development libraries are not installed,
run the following commands on Ubuntu:

```bash
sudo apt install -y openmpi-bin libopenmpi-dev
```

Verify that multiple processes can be launched:

```bash
mpirun -np 4 hostname
```

The hostname should be printed four times.

MTCFD has been successfully used with OpenMPI 5.0.2.
Other versions may also be compatible.

For other Linux distributions, follow the installation
procedure appropriate for your system.

### 3. Install OpenFOAM-10

Choose one of the following installation methods depending
on your Linux distribution.

#### A. Package installation (Recommended)

For supported Ubuntu versions, follow the official
installation guide:

https://openfoam.org/download/10-ubuntu/

After installation, load the OpenFOAM environment:

```bash
source /opt/openfoam10/etc/bashrc
```

#### B. Source code installation

Make sure that the build tools and development libraries
listed in Step 1 have been installed.

Create an installation directory:

```bash
mkdir -p ~/OpenFOAM
cd ~/OpenFOAM
```

Follow the official source installation guide:

https://openfoam.org/download/10-source/

Additional compatibility adjustments may be required
on newer Linux distributions.

When compiling OpenFOAM, select the number of parallel
compilation jobs according to the available CPU and RAM.

For example:

```bash
./Allwmake -j 4
```

After installation, load the OpenFOAM environment:

```bash
source ~/OpenFOAM/OpenFOAM-10/etc/bashrc
```

#### Verify the installation

```bash
echo $WM_PROJECT_VERSION
ompi_info --version
mpirun -np 4 hostname
blockMesh -help
```

Make sure that OpenFOAM version 10 is loaded before
proceeding to the next step.

The OpenFOAM environment must be loaded in each new
terminal session. To load it automatically, add the
appropriate source command to your `~/.bashrc` file.

### 4. Install laserbeamFoam

MTCFD is based on laserbeamFoam developed by Flint et al.
The `laserHeatSource` library provided by laserbeamFoam
is required to compile the MTCFD solver.

Clone the OpenFOAM-10-compatible branch:

```bash
cd ~
git clone -b OpenFoam_Org_main https://github.com/laserbeamfoam/LaserbeamFoam.git
cd LaserbeamFoam
```

Compile laserbeamFoam:

```bash
./Allwmake -j 4
```

Adjust the number of parallel compilation jobs according
to the available CPU and RAM.

Original repository:
https://github.com/laserbeamfoam/LaserbeamFoam

## Solver compilation

### 1. Download MTCFD

```bash
cd ~
git clone https://github.com/mataelee0/MTCFD.git
cd MTCFD/solver
```

### 2. Configure the library path (Optional)

By default, MTCFD assumes that laserbeamFoam is installed
in `~/LaserbeamFoam`.

If you followed the installation instructions above,
no modification is required.

If laserbeamFoam is installed in a different directory,
update the following include path in `Make/options`:

```makefile
-I$(HOME)/LaserbeamFoam/src/laserHeatSource/lnInclude \
```

Adjust the path according to your local installation directory.

### 3. Compile the solver

Make sure that the OpenFOAM-10 environment is loaded
and laserbeamFoam has been successfully compiled.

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
Compiling MTCFD may overwrite the original solver executable
if both use the same output directory.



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
mpirun -np 4 laserbeamFoam -parallel > log &
```
