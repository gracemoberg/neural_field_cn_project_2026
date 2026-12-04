# APPM 5370 Final Project with Lucy Wilson

# Flashes of inspiration: The origins of geometric flicker-induced phosphenes

We study the impact of varying spatiotemporal forcing upon emergent flicker phosphenes in a model of cortical activity based on Rule 2011.

### Main code

* The `\main` directory contains all the necessary code to simulate the model and experiment with different forcing functions.
* The `\scratch` directory contains draft-level code that should not be necessary
* The files `run_flicker_1d.m` and `run_flicker_2d.m` contain the main modeling loop, including the pseudospectral decomposition in space and forward Euler time evolution.
* The files `evolve_flicker_1d.m` and `evolve_flicker_2d.m` are wrappers for the associated `run_flicker_x.m` files that define initial conditions, forcing functions, and produce figures.
* Running the live simulations requires the `imresize` toolbox in MATLAB. Set `par.live_video` and `par.save_video` to false to avoid disable the live simulation or avoid saving if not wanted.
* Numerical computation of the equilibrium point is done with `find_the_eq.m`
* Variations in forcing functions are examined in `stim_changes_1d.m` and `stim_changes_2d.m`


## Authors

Grace Moberg
Lucy Wilson
