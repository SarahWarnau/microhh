MicroHH
-------

[![CI Status](https://github.com/microhh/microhh/actions/workflows/develop.yml/badge.svg)](https://github.com/microhh/microhh/actions/)
[![Documentation Status](https://readthedocs.org/projects/microhh/badge/?version=latest)](https://microhh.readthedocs.io/en/latest/?badge=latest)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.13923894.svg)](https://doi.org/10.5281/zenodo.13923894)

MicroHH is a computational fluid dynamics code designed to simulate turbulent flows in the atmosphere using the Direct Numerical Simulation (DNS) and Large-Eddy Simulation (LES) techniques. Its can do idealized flows, but also realistic atmospheric boundary layers with all relevant processes, including moist thermodynamics, radiation, land surface processes, and microphysics. MicroHH is written in C++/CUDA and runs on both CPUs and GPUs using single or double precision floating point numbers.

A tutorial and documentation is available at: https://microhh.readthedocs.io/en/latest/.

Visualizations are found in our Vimeo channel: https://vimeo.com/channels/microhh.

MicroHH is described in detail in [Van Heerwaarden et al. (2017)](https://doi.org/10.5194/gmd-10-3145-2017). In case you decide to use MicroHH for your own research, the developers would appreciate to be notified and kindly request to cite their reference paper. The version described in the reference paper has been assigned a DOI via [Zenodo](https://zenodo.org).


Requirements
------------
In order to compile MicroHH you need:
* C++ compiler
* FFTW3 libraries
* Boost libraries
* NetCDF4
* CMake
* MPI2/3 implementation (optional for MPI support)
* CUDA (optional for GPU support)
* Python + numpy + python-netcdf4 (optional for running example cases)
* Ipython + python-netcdf4 + matplotlib (optional for plotting results example cases)


Downloading the code
--------------------
MicroHH includes Git submodules, so it is essential to ensure these are downloaded properly when cloning the code. Check out the code with all submodules included using:

    git clone --recurse-submodules https://github.com/microhh/microhh.git

If you get compilation errors related to missing RTE+RRTMGP source files, you probably forgot the `--recurse-submodules` flag. You can correct that with:

    git submodule update --init --recursive

Compilation of the code
-----------------------
First, enter the config directory: 

    cd config

Here, you find a potential series of settings with the extension `.cmake` for different systems. Check whether your system is there. If not, you can try the generic configuration (`generic.cmake`), or create a file with the correct compiler settings and the proper location for all libraries on your system. Then, copy your system file to default.cmake, for example:

    cp generic.cmake default.cmake

Then, go back to the main directory and create a subdirectory with an arbitrary name in which you will compile the code. Let us assume this directory is called "build":

    cd ..  
    mkdir build  
    cd build   

From this directory, run cmake with the suffix .. to point to the parent directory where the CMakeLists.txt is found. This builds the model without Message Passing Interface (MPI) and CUDA support, using double precision floating point numbers.

    cmake ..

In case you prefer to enable either MPI, CUDA, or single precision (4 byte) floating point numbers, run `cmake` with the following flags:
    
    cmake .. -DUSEMPI=TRUE

or

    cmake .. -DUSECUDA=TRUE

or 

    cmake .. -DUSESP=TRUE

Some combinations are possible, such as:

    cmake .. -DUSEMPI=TRUE -DUSESP=TRUE

However, the combination of `-DUSEMPI` with `-DUSECUDA` is not (yet) supported.

NOTE: once the build has been configured and you wish to change the `USECUDA`, `USEMPI`, or `USESP` setting, you must delete the content of the build directory, or create an additional empty directory from which `cmake` is run.)

With the previous command you have triggered the build system and created the make files, if the `default.cmake` file contains the correct settings. Now, you can start the compilation of the code and create the `microhh` executable with:

    make -j 2

Your directory should contain a file named `microhh` now. This is the main executable.


Running an example case
-----------------------
To start one of the included test cases, go back to the main directory and  open the directory `cases`. Here, a collection of test cases has been included. In this example, we start the `drycblles` case, a simple large-eddy simulation of a dry convective boundary layer.

    cd cases/drycblles

First, we have to create the vertical profiles for our prognostic variables:

    python drycblles_input.py

Then, we have to copy or link the `microhh` executable to the current directory. Here we assume the executable is in the build directory that we have created before.

    cp ../../build/microhh .

Now, we can start `microhh` in initialization mode to create the initial fields:

    ./microhh init drycblles

If everything works out properly, a series of files has been created. The model can be started now following:

    ./microhh run drycblles

This will take some time. Now, a statistics file called `drycblles.default.0000000.nc` has been created. You can open this file with your favorite plotting tool, or run some example plots using the provided plotting script that uses Python and matplotlib. This is most easily done in interactive python:

    ipython  
    run drycbllesstats

This should show you a set of basic plots. Congratulations, you have just completed your first run of MicroHH.

Happy MicroHHing!

Contributing
------------

If you are planning to contribute code to MicroHH, first of all: thanks! But please consider a few things:
- For eventual merging of contributions into the main code, we use the [pull request](https://github.com/microhh/microhh/pulls) feature of Github. For this, [you need to make of fork](https://github.com/microhh/microhh/fork) of the MicroHH repository in your own Github account, and commit the changes there, before creating a pull request.
- If you plan to make major changes to the code or code structure, it might be wise to discuss them with the main MicroHH devs, for example by [opening an issue on Github](https://github.com/microhh/microhh/issues).
- We like to keep our code structured and clean, so please stick to the [MicroHH coding conventions](https://github.com/microhh/microhh/blob/main/doc/coding_conventions.cxx).
- Be careful with what you add and commit to Git. Accidentally adding/committing some large binaries or MicroHH executables is an easy mistake, but even if you later remove the files in a new commit, the files will stay in the history of the repository, making the repository unnecessary bloaty.
 
Current and previous contributors to MicroHH can be found [here](CONTRIBUTORS.md)


The `surface_solar` boundary condition
--------------------------------------
In addition to the standard `surface` boundary, this version provides the boundary condition `swboundary=surface_solar`. It is based on `surface` where a selection of grid cells is treated as an interactive "solar evaporator" surface. Instead of using prescribed surface values, the temperature and humidity of the evaporator are solved each time step from a surface energy balance, so that the evaporation of water and the associated cooling respond interactively to the state of the atmosphere.

### Placement of the evaporator

The horizontal extent of the evaporator is read from a 2D input field `solar_evaporator_placement.0000000` that must be present in the case directory. Cells with a value of 1 are treated as evaporator surface, cells with a value of 0 use the regular prescribed boundary conditions.

### Settings

All regular `surface` settings are available, plus the following entries under `[boundary]`:

- `rnetin`: net (radiative) energy input available to the evaporator, in W m-2 (default 1000.). It is prescribed and uniform, i.e. the model does not yet call an online radiation scheme for the surface energy balance.
- `rs`: constant bulk surface resistance of the evaporator, in s m-1 (default 0.).

### The surface energy balance solver

Each time step, for every cell flagged as evaporator, the surface temperature `T_s` is solved from a linearized energy balance around the temperature `T_0` of the previous time step:

    rnet = H + LE + LWout

with

- sensible heat flux `H = rho * cp / ra * (T_s - T_atm)`,
- latent heat flux `LE = rho * Lv / (ra + rs) * (q_sat(T_s) - q_atm)`,
- emitted longwave radiation `LWout = 4 * eps * sigma * T_0^3 * (T_s - T_0) + 3 * eps * sigma * T_0^4` (Stefan-Boltzmann, with surface emissivity `eps = 1`),
- `rnet = rnetin`, and the saturated specific humidity `q_sat` linearized with the Magnus/Bolton formula, evaluated at `T_0`.

Because all terms are linearized in `T_s`, the balance can be solved directly (no iteration), yielding `T_s` and hence the surface values `thl_bot = T_s / exner_bot` and `qt_bot = q_atm + ra / (ra + rs) * (q_sat(T_s) - q_atm)` which reduces to `qt_bot = q_sat(T_s)` for the default `rs=0.`. These act as Dirichlet boundary conditions for the scalars; the corresponding fluxes and gradients are subsequently computed with the same Monin-Obukhov relations as in the `surface` scheme.

### Changes to the saturation vapour pressure

To support the high surface temperatures that an evaporator can reach, `esat` in `include/thermo_moist_functions.h` has been switched back to the Magnus/Bolton expression `611.21 * exp(17.502 * (T-T0) / (240.97 + (T-T0)))` (instead of the degree-10 polynomial fit), and the allowed temperature range has been widened from `T0 + 50` K to `T0 + 100` K.
