# PlantGrowth.jl

`PlantGrowth.jl` implements a spatially explicit individual-based model of plant growth, resource acquisition and density-dependent competition. The model was developed for simulations of *Suaeda salsa* populations exposed to gradual stress, represented through reduced maximum attainable plant size, and abrupt stress, represented through early-season removal of individuals.

The repository contains two main files:

- `PlantGrowth.jl`: core Julia implementation of the individual-based model.
- `PlantGrowth_example_usage.ipynb`: minimal example notebook showing how to run unperturbed and perturbed simulations locally.

## Model description

The model represents each plant as an individual with a fixed stem position and a time-dependent radius. The radius defines both plant size and the circular resource-acquisition zone around the stem. Plants acquire resources from grid cells within this zone, with uptake decreasing exponentially with distance from the stem. When acquisition zones overlap, individuals compete for the locally available resource pool.

At each daily time step, the model performs four operations:

1. distribute a fixed total resource pool uniformly across the spatial grid
2. allow individuals to acquire and remove local resources
3. update plant radius using a resource-limited logistic growth equation
4. restore the resource field before the next day

This daily renewal represents a fast resource-replenishment environment and focuses the model on local competition during each time step.

## Growth equation

For individual $i$, radius is updated as

$$r_i(t+1) = r_i(t) + \sigma \min\left(1,\frac{R_i(t)}{R_{i,\max}(t)}\right)r_i(t)\left(1-\frac{r_i(t)}{r_{\max}}\right),$$

where $R_i(t)$ is the resource acquired by individual $i$, $R_{i,\max}(t)$ is the resource it would acquire at the same size in the absence of competitors, $\sigma$ is the resource-unlimited growth coefficient and \(r_{\max}\) is the maximum attainable radius.

In the example notebook, $\sigma$ is calibrated for each value of $r_{\max}$ so that an isolated plant reaches a specified fraction of its maximum radius after a fixed calibration time.

## Spatial resource uptake

Resources acquired by individual \(i\) are calculated as

$$R_i(t)=\sum_{j\in\mathcal{U}} R_j(t)\exp[-\alpha_i(t)d_{ij}],$$

where $\mathcal{U}$ denotes the neighbourhood of the individual, defined as $d_{ij}<r_i(t)$, $R_j(t)$ is the resource available in grid cell $j$, $d_{ij}$ is the periodic Euclidean distance between plant $i$ and cell $j$, and the sum is taken over all cells within the plant radius.

The distance-decay coefficient is

$$\alpha_i(t)=-\frac{\log(\varepsilon)}{r_i(t)},$$

where $\varepsilon$ is the uptake fraction at the edge of the plant's resource-acquisition zone.

## Abrupt disturbance

Abrupt stress is implemented through removal of a specified number of individuals at a specified time step. Removed individuals have their radius set to zero and are excluded from subsequent growth and resource acquisition. The disturbance functions also return the squared-radius biomass proxy removed at the disturbance time.

## Main objects and functions

### Data structures

- `Plant`: individual-level state variables, including position, radius, maximum radius, resource uptake coefficient, growth coefficient and acquired resources.
- `Field`: spatial resource grid and grid-cell coordinates.
- `AuxVars`: precomputed plant-to-grid distances.
- `Parameters`: model parameters controlling domain size, resolution, number of plants, initial radius, maximum radius, growth coefficient, resource availability, uptake edge fraction and simulation length.

### Core functions

- `init_model(params)`: initializes the field, plants and auxiliary distance matrix.
- `simulate(params)`: runs an unperturbed simulation and returns final plant states.
- `simulate_save_all(params)`: runs an unperturbed simulation and returns plant radii through time.
- `simulate_disturbance(params, t_disturbance, N_disturbance)`: runs a simulation with individual removal and returns final plant states plus removed biomass.
- `simulate_disturbance_save_all(params, t_disturbance, N_disturbance)`: disturbance simulation returning final plants, removed biomass and full radius trajectories.
- `get_plant_features(plants)`: extracts plant coordinates and radii for plotting.

## Example notebook

`PlantGrowth_example_usage.ipynb` provides a compact workflow showing how to:

- define model parameters;
- calibrate the growth coefficient for a given maximum radius;
- run one unperturbed simulation;
- run one perturbed simulation with individual removal;
- compute total biomass from simulated radii;
- compare final biomass under disturbed and undisturbed scenarios;
- run a small local comparison across densities and stress levels.

The notebook is intended as a concise entry point for users who want to understand the model implementation without using the full analysis workflow.

## Requirements

The core library requires Julia and the following package:

```julia
using Distances
```

The example notebook additionally uses:

```julia
using Random
using Statistics
using Plots
```

Install the required Julia packages with:

```julia
import Pkg
Pkg.add(["Distances", "Plots", "Random", "Statistics"])
```

## Minimal example

```julia
using Random
using Statistics
using Plots

include("PlantGrowth.jl")

params = Parameters(
    100,     # L: domain length in cm
    1.0,     # resolution: grid resolution in cm
    150,     # num_plants
    1.0,     # radius: initial radius in cm
    27.4,    # max_radius: maximum attainable radius in cm
    0.069,   # growth_rate
    5e5,     # max_resources
    0.9,     # ε: uptake fraction at zone edge
    120      # steps
)

plants = simulate(params)
x, y, r = get_plant_features(plants)
```

For a disturbance simulation:

```julia
t_disturbance = 30
N_disturbance = round(Int, 0.10 * params.num_plants)

plants_disturbed, biomass_removed = simulate_disturbance(
    params,
    t_disturbance,
    N_disturbance
)
```

## Suggested citation

If using this code, cite the associated manuscript:

> Qi, M., Giménez-Romero, À., Chen, J., Sun, Q., Sun, T. & Salguero-Gómez, R. *Density dependence buffers natural populations against multiple stressors*. Manuscript in preparation.
