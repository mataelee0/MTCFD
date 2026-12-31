# MTCFD

## 1. Install

Use Ubuntu 22.04 (x86-64) or WSL2 with a Linux filesystem. MTCFD builds the OpenFOAM 10 components it needs.

```bash
sudo apt update
sudo apt install -y git build-essential flex libfl-dev bison zlib1g-dev \
    libopenmpi-dev openmpi-bin libscotch-dev libptscotch-dev python3

mkdir -p ~/CFD
cd ~/CFD
git clone https://github.com/mataelee0/MTCFD.git
cd MTCFD
make check
make JOBS=10
sudo make install
```

Reduce `JOBS` if memory is limited. The installer requires a new directory at `/opt/MTCFD`.

## 2. Run

Start a new Bash session and copy the example into a fresh case directory. Skip `setFields` to preserve the supplied powder distribution.

```bash
source /opt/MTCFD/etc/bashrc
(
    set -e
    mkdir -p "$MTCFD_RUN"
    mkdir "$MTCFD_RUN/case01"
    cd "$MTCFD_RUN/case01"
    cp -R "$MTCFD_ROOT"/tutorials/case/{0,constant,system} .
    blockMesh
    decomposePar
    mpirun -np 10 MTCFD -parallel > log.solve 2>&1
    reconstructPar -latestTime
    touch solution.foam
)
```

Keep `-np` equal to `numberOfSubdomains` in `system/decomposeParDict`. Use `tail -f log.solve` in the case directory to monitor the run.

## 3. Analyze

Open `solution.foam` in ParaView to inspect the latest reconstructed fields. Plot `Tmax_K` and `absorbedPower_W` against `time_s` in `postProcessing/MTCFD.csv`. Each row represents one time step.

Compare `total_netLoss_kg` (mass loss after subtracting net boundary outflow) with `total_modelEvap_kg` (predicted evaporation). To check the CSV mass balance, run this command in the case directory.

```bash
python3 /opt/MTCFD/scripts/tests/check_csv.py postProcessing/MTCFD.csv
```

---

Includes modified components from [OpenFOAM 10](src/OpenFOAM-10/COPYING) and [LaserbeamFoam](https://github.com/laserbeamfoam/LaserbeamFoam/tree/38dd5fb967f1fd661dd914b45f6915d95c8a32e5). See [LICENSE](LICENSE).
