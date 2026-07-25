# proto-Nucleic Acid Builder (pNAB)
## Try the Package: [![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/GT-NucleicAcids/pnab/HEAD?labpath=binder%2Fdriver.ipynb)
## Read the documentation: [![docs v1.1.5](https://img.shields.io/badge/docs-v1.1.5-blue)](https://proto-nucleic-acid-builder-v1-1-5.netlify.app/html/index.html)

[![Build status](https://ci.appveyor.com/api/projects/status/2p4va7lxm8q8q1ro/branch/master?svg=true)](https://ci.appveyor.com/project/alenaizan/pnab-8kj78/branch/master)

## Overview
The proto-Nucleic Acid Builder is a program for modeling the 3D strucutres of DNA, RNA, and nucleic acid analogs. Nucleic acids with alternative backbones or nucleobases can be constructed by the program by supplying the 3D structure of isolated backbones or nucleobases. The program can perform a helical parameter search and backbone conformation search and find reasonable nucleic acid structures. Geometric and energetic criteria are used to evaluate candidate structures. The program is written in C++ and Python, and has a graphical user interface. The program is available for the Linux, MacOS, and Windows platforms. 
![image](Doxygen/images/output.png)

## Installing the Pre-compiled Package Using the conda package manager
To install the conda package, first install miniconda/anaconda. Then create a new environment for pNAB,
```
conda create -n pnab -c conda-forge pnab
conda activate pnab
```
## Compiling the Package
The files `install.sh` and `install.bat` provide example scripts for compiling the package for the Linux and Windows platforms.

### Linux and WSL development build

For source development on Linux or Ubuntu under WSL, clone the repository into the Linux filesystem rather than a Windows-mounted path such as `/mnt/c`.

Create the development environment with Miniforge or Mamba:

```bash
mamba env create -f environment-dev.yml
mamba activate pnab
```

Configure and compile the source:

```bash
cmake -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_DOCS=ON \
  -DPYTHON_EXECUTABLE="$CONDA_PREFIX/bin/python" \
  -DOPENBABEL_DIR="$CONDA_PREFIX"

cmake --build build -j"$(nproc)"
cp build/bind.*.so pnab/
```

Doxygen is optional. If it is not installed, CMake may report that it was not found, but the pNAB binding can still be compiled.

Run the test suite from the repository root:

```bash
python -m pytest -s
```

Use `python -m pytest` rather than the standalone `pytest` command so the repository root is consistently included on the Python import path.

The development environment pins Eigen 3.4.0. An unpinned environment may install Eigen 5, which is not currently compatible with this pNAB source and can fail during compilation.

The compiled binding is placed temporarily in the source package for testing. The `build/` directory, compiled shared objects, Python cache directories, and test-generated aligned structures are excluded by `.gitignore`.

## Documentations:
Development version: [![docs latest](https://img.shields.io/badge/docs-latest-blue)](https://gt-nucleicacids.github.io/pnab/html/index.html)

Latest release: [![docs v1.1.5](https://img.shields.io/badge/docs-v1.1.5-blue)](https://proto-nucleic-acid-builder-v1-1-5.netlify.app/html/index.html)

## Citation:
Alenaizan, A.; Barnett, J. L.; Hud, N. V.; Sherrill, C. D.; Petrov, A. S. The Proto-Nucleic Acid Builder: A Software Tool for Constructing Nucleic Acid Analogs. *Nucleic Acids Res*. **2021**, *49* (1), 79–89.
