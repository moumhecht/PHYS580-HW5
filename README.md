# Orbital Mechanics

 This program uses the fourth Order Runge-Kutta numerical method to solve the coupled system of ordinary differential
 equations that describe the orbit of two masses orbiting a primary.

The program uses initial conditions and masses preset in the code, but the parameters can be changed through namelist.
The x and y positions of both masses, total energy and the magnitude of the total angular momentum are written to an output
file that is specified by the namelist or default `results.dat`.

## File Descriptions
- `main.f90`: calls subroutines to read namelist files for initial conditions, solve planetary motion for various initial conditions, compute the total energy and magnitude of total angular momentum, and subroutines to write results to file
- `read_write.f90`: contains subroutines to initialize position, velocity and masses for solving the differential equations or to read the namelist file to initialize those conditions, and subroutines to write results to an output file
- `mechanics.f90`: contains subroutines and functions to describe system of differential equations describing planetary motion, computing total energy and magnitude of total angular momentum
- `ode_solver.f90`: contains subroutines to solve a system of differential equations using the fourth order runge-kutta numerical method
- `plots.ipynb` : that takes namelist file and results from output file and plots orbit, total energy as a function of time, and total angular momentum as a function of time
- `types.f90` : file declares and defines variable types
- `makefile` : code to compile all fortran files

## Namelist Format

The namelist file must have the following format in order to be properly read:

```

&masses
    primary_mass = 1.,
    planet_mass_1 = 1.,
    planet_mass_2 = 0.
/
&initial_conditions
    initial_pos_1 = 1.0 0.0,
    initial_pos_2 = 2.0 0.,
    initial_vel_1 = 0. 1.,
    initial_vel_2 = 0. 1.
/
&solution_parameters
    final_time = 100.,
    n_steps = 10000
/
&output
    output_file = 'circular.dat'
/
```

## Running the Code and Generating Plots

To compile, type in terminal:

`$ make`

The code will then compile and create the program 'planetary'.

To run the program, type in terminal: `$ ./planetary`

If a namelist file exists, type in terminal: `$ ./planetary filename.namelist`
Where the `'filename'` should be changed according to the namelist file the user wants to use.

The program will then write the x and y coordinates of each mass, the total energy and total angular momentum to an output .dat file specified by namelist file.

To view the plots, open 'plots.ipynb'.

The first section is a generalized plotting module.
The user needs to simply replace `'orbit.namelist'` with the appropriate namelist file.
If the namelist file is not used, do not run the module that reads the namelist file and uncomment `filename - 'results.dat`
**Note: titles may need to be commented out if namelist file is not used.**

To clear output files, type in terminal:

`$ make clean`