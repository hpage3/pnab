# Native Windows build

This procedure describes the verified native Windows build of pNAB. The tested
toolchain consists of Visual Studio 2022 Build Tools, an x64 Native Tools command
prompt, Conda Python 3.12, Open Babel 3.1.1 and Eigen 3.4 from conda-forge,
pybind11, CMake, and NMake.

## Activate the build environment

Open an **x64 Native Tools Command Prompt for VS 2022**, then activate the Conda
environment that contains Python, Open Babel, Eigen, pybind11, and CMake:

```bat
conda activate pnab
```

For the conda-forge Windows package, Open Babel uses these locations:

- Plugins: `%CONDA_PREFIX%\Library\bin`
- Data: `%CONDA_PREFIX%\share\openbabel`

The pNAB Python module sets `BABEL_LIBDIR` and `BABEL_DATADIR` to those paths on
Windows and calls `OpenBabel::OBPlugin::LoadAllPlugins()` during module
initialization.

## Open Babel header compatibility patch

With this MSVC environment, the installed Open Babel `plugin.h` requires a small
compatibility patch: remove the inheritance from `std::binary_function` in
`CharPtrLess`. In the installed Conda header, change the declaration from the
equivalent of:

```cpp
struct CharPtrLess : public std::binary_function<const char*, const char*, bool>
```

to:

```cpp
struct CharPtrLess
```

This changes an installed Conda Open Babel header, not a pNAB source file. It may
need to be reapplied after Open Babel is reinstalled or the Conda environment is
recreated.

## Configure and build

From the pNAB repository root, configure the NMake build:

```bat
cmake -S . -B build-win64 -G "NMake Makefiles" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="%CONDA_PREFIX%" -DPython_EXECUTABLE="%CONDA_PREFIX%\python.exe" -DOPENBABEL3_INCLUDE_DIR="%CONDA_PREFIX%\Library\include\openbabel3" -DCMAKE_CXX_FLAGS="/std:c++14 /Dstrcasecmp=_stricmp /EHsc"
```

Build and copy the extension module into the Python package:

```bat
cmake --build build-win64
copy /Y build-win64\bind.cp312-win_amd64.pyd pnab\
```

The extension suffix shown here is for Python 3.12. Use the filename produced by
CMake when building with another Python version.

## Open Babel force-field lookup on MSVC

Open Babel's `MAKE_PLUGIN` macro defines a function-local static typed plugin map.
On native MSVC, separate copies of the `OBForceField` typed map can exist across
`openbabel-3.dll`, `plugin_forcefields.obf`, and `bind.cp312-win_amd64.pyd`.

Diagnosis established that:

- `OBPlugin::ListAsString("forcefields")` listed `MMFF94`.
- `OBPlugin::GetPlugin("forcefields", "MMFF94")` returned a plugin.
- `OBForceField::FindForceField("MMFF94")` returned `nullptr`.
- `dynamic_cast<OBForceField*>(generic_plugin)` succeeded.

Plugin discovery, data paths, and cross-DLL RTTI were therefore working; the
failure was isolated to the duplicated typed map. `PNAB::findForceField` works
around it on Windows by querying the generic plugin registry and using
`dynamic_cast<OBForceField*>`. Non-Windows builds continue to call
`OBForceField::FindForceField`.

## Verification

Run the focused smoke test first:

```bat
python -m pytest -q tests/test_two_class_evaluator.py::test_rotor_schema_correspondence_and_closures
```

Then run the full suite:

```bat
python -m pytest -q
```

The verified result is `89 passed, 2 warnings`. Both warnings are expected for
the PNA example: its generated result is empty, and the `PNA_windows.csv`
reference is also empty.

The fixed-seed Monte Carlo golden trace has separate Linux and Windows values
because `std::uniform_*_distribution` behavior can differ between C++ standard
library implementations even when the random engine uses the same seed.

The Windows FRNA baseline was updated because the current Windows result was
deterministic across repeated runs and matched `FRNA.csv` exactly. The previous
`FRNA_windows.csv` baseline dated to 2020.
