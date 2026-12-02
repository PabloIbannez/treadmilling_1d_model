# treadmilling_1d_model

The minimal one-dimensional model of FtsZ treadmilling of the paper

> P. Ibáñez-Freire, N. F. Bonet, J. P. Ramírez, M. Vélez and P. Tarazona,
> *Curvature, torsion and surface attachment: geometrical clues for FtsZ treadmilling* (in preparation).

The repository holds the simulation (C++), the scripts that run the simulations of the paper,
the scripts that reduce them, the reduced data, and the scripts that draw Figures 4, S3, S4 and S5
and Movies S1-S3 from those data.

## The model

A single filament lives on a 1D lattice, one monomer per site, and only its two ends change.
Each end exchanges monomers with a reservoir at fixed density: the (+) end, lifted into the
solution, with the bulk at `rho_plus`, and the (−) end, attached to the membrane, with the
membrane monomers at `rho_minus = rho_plus·exp(Ua)`. The paper calls them the up (u) and the down (d)
end, so that `rho_plus` is its ρᵘ and `rho_minus` its ρᵈ. `Ua` is the parameter `U_asym` of the
paper, the effective free energy difference between a monomer in the solution and one on the
membrane. Every new bond holds GTP, which is hydrolysed with probability `nu_h` per Monte
Carlo (MC) step and replaced with probability `nu_r`. A GDP bond is weaker by `dUh`.

One MC step (`src/main.cpp`): each end gets one attempt, in random order, and then every bond
gets one hydrolysis or replacement trial.

| event | probability |
|---|---|
| a reservoir monomer binds at an end, carrying GTP | ½ · ρ (`rho_minus` at (−), `rho_plus` at (+)) |
| the terminal monomer of an end leaves | ½ · exp(−U_b) |
| a bond goes GTP → GDP / GDP → GTP | `nu_h = nuh_star·rho_plus` / `nu_r = nur_ratio·nu_h` |

with `U_b = Ub0 − Ua·[(−) end] − dUh·[terminal bond GDP] − dU·tanh((nbonds − No)/dN)`, all
energies in kT. Without hydrolysis the two reservoirs are at the same chemical potential and
detailed balance holds exactly, so that there is no treadmilling. The densities are used as
probabilities, so `rho_minus ≤ 1`, i.e. `Ua ≲ 5.3` at `rho_plus = 0.005`.

`./treadmilling_1d --help` lists the parameters and their defaults, which are the values of
the paper (`Ub0 = 6`, `dUh = 3`, `dU = 1`, `No = 40`, `dN = 10`, `rho_plus = 0.005`,
`nur_ratio = 3`). `--dr` (default 0) makes the nucleotide replacement faster on the (+) half
of the filament. It is not used in the paper. Each run writes `info.txt`, which describes the
other output files (`traj.csv`, `summary.txt`, `gtp_profile.csv` and, with `--snap_every`,
`snapshots.bin`).

## Requirements

- A C++17 compiler (`g++` by default).
- Python 3 with numpy and matplotlib, and Pillow for the movies.
- ffmpeg with an H.264 encoder (`libopenh264`) for the MP4 movies. The GIFs do not need it.

## Drawing the figures from the data

The reduced data are in `data/`, so the figures can be drawn without running any simulation:

```
make figures     # output/fig4.pdf, figS3.pdf, figS4.pdf, figS5.pdf
make movies      # output/movies/MovieS{1,2,3}.{mp4,gif}
```

| output | paper | script | data |
|---|---|---|---|
| `fig4.pdf` | Figure 4: kinograms, treadmilling rate, length, velocity and GTP profiles | `figures/fig4.py` | `data/fig4/` |
| `figS3.pdf` | Figure S3: mean position against time for three runs | `figures/figS3.py` | `data/fig4/`, `data/figS3_S4/` |
| `figS4.pdf` | Figure S4: kinograms of the same three runs | `figures/figS4.py` | `data/figS3_S4/` |
| `figS5.pdf` | Figure S5: treadmilling against the hydrolysis and the nucleotide replacement rates | `figures/figS5.py` | `data/grid.csv`, `data/nur.csv` |
| `movies/MovieS1-3` | Movies S1-S3: the runs of Figure S4 on their circular path | `figures/movies.py` | `data/movie_runs/` |

The movies need the nucleotide of every bond, which the original runs did not store. `make
movies` repeats those three short runs with the same random streams, checks that each
trajectory is identical to the one in `data/movie_runs/`, and draws the movies from them.

## Reproducing the data

```
make && make test
NPROC=16 scripts/run_fig4.sh         # Figure 4: 18 points x 6 replicas x 5e8 MC steps, and 9 kinograms
NPROC=16 scripts/run_si.sh           # Figures S3 and S4: one more point and the 3 kinograms
NPROC=16 scripts/run_grid.sh         # Figure S5 (a, b): 21 x 26 points x 2 replicas x 2e8 MC steps
NPROC=16 scripts/run_nur.sh          # Figure S5 (c, d): 4 values of nu_r/nu_h, 200 runs
python3 analysis/reduce.py                              # raw/out_fig4 -> data/fig4
python3 analysis/reduce.py raw/out_si/S4S5 data/figS3_S4
python3 analysis/reduce_grid.py                         # raw/out_grid -> data/grid.csv
python3 analysis/reduce_nur.py                          # raw/out_nur  -> data/nur.csv
make figures movies
```

The runs go to `raw/` (several GB, not in git). Every run has its own random stream (`--rep`),
so the same commands give the same data. `run_grid.sh` and `run_nur.sh` skip the runs that
have already finished.

## Layout

```
src/        the simulation (C++)
scripts/    the simulations of the paper, into raw/
analysis/   their reduction into data/
data/       the reduced data, in git
figures/    the figures and movies of the paper, into output/
paths.py    every location, for the Python scripts
```

## License

MIT, see `LICENSE`.
