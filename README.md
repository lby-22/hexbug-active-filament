# Hexbug active filament

This repository contains MATLAB scripts for simulating active elastic filaments and data for Figs. 2–8 of the accompanying manuscript.

## Files

- The nine MATLAB scripts cover circular motion, creeping, jellyfish and spinor modes, tail shaking, twofold, threefold and fourfold breathing, and transport in the presence of obstacles.
- Each MAT file corresponds to the figure with the same number. For example, fig7.mat contains data for Fig. 7.

## Inspecting the data

Open the repository folder in MATLAB. Use the Import Data tool to inspect the variables in each MAT file. The simulation scripts and the figure data are provided separately.

## Version history

Version 1.1.0 updates `twofold_breathing.m` and `fig7.mat` from the [original v1.0.0 release](https://github.com/1548604957-boop/hexbug-active-filament/releases/tag/v1.0.0). The other eight scripts and six MAT files are unchanged.

## Figure 7

Run `twofold_breathing.m` in MATLAB to simulate the 16-segment ring with propulsion angles phi_n = (pi/4)[1 - cos(pi(n - 1)/4)] for n = 1,...,16. The script saves the trajectory and spectrum in `twofold_breathing/trajectory.mat`. The cycle used for the snapshots and amplitude spans t/tau = 102.398 to 127.998.

In `fig7.mat`, fields a–f and the full trajectory describe the twofold mode. Field b reports the mean rotation period estimated from the mean angular displacement over one breathing cycle. Fields g and h retain the threefold and fourfold data from version 1.0.0.
