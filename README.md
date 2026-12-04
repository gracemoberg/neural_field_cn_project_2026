# APPM 5370 Final Project with Lucy Wilson

# Flashes of inspiration: The origins of geometric flicker-induced phosphenes

We study the impact of varying spatiotemporal forcing upon emergent flicker phosphenes in a model of cortical activity based on Rule 2011.

### Main code

* The `\main` directory contains all the necessary code to simulate the model and experiment with different forcing functions.
* The `\scratch` directory contains draft-level code that should not be necessary
* The files `run_flicker_1d.m` and `run_flicker_2d.m` contain the main modeling loop, including the pseudospectral decomposition in space and forward Euler time evolution.
* The files `evolve_flicker_1d.m` and `evolve_flicker_2d.m` are wrappers for the associated `run_flicker_x.m` files that define initial conditions, forcing functions, and produce figures.

## Authors

Grace Moberg

Lucy Wilson
