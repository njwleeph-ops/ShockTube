# Shock Tube Simulation with Monte Carlo Uncertainty Propagation

A 1D compressible Euler equations solver for shock tube problems with sparse sensor initialization and Monte Carlo uncertainty quantification.

## Overview

This project solves the classical Riemann problem for gas dynamics, allowing initialization from sparse "sensor" data rather than exact initial conditions. Monte Carlo sampling propagates measurement uncertainty through the simulation to quantify solution confidence bounds.

The solver is validated against Toro's five standard test cases with exact Riemann solutions.

## Features

**Numerical Methods**
- HLLC approximate Riemann solver
- Entropy-stable flux with Roe-type dissipation
- MUSCL reconstruction with MC (monotonized central) limiter
- RK2 (Heun) and MUSCL-Hancock time integration

**Uncertainty Quantification**
- Monte Carlo propagation of sensor measurement noise
- Gaussian perturbations on density, velocity, pressure
- Statistical output: mean, standard deviation, 95% confidence intervals
- OpenMP parallelization for MC trials

**Validation**
- Exact Riemann solver for analytical solutions
- L1, L2, L-infinity error norms
- All five Toro test cases supported

## Building

### Backend

Requires C++17 and OpenMP.

```bash
# With cpp-httplib and nlohmann/json (recommended)
g++ -std=c++17 -O3 -fopenmp -o shock_server main.cpp solver.cpp \
    -I/path/to/cpp-httplib -I/path/to/nlohmann

# macOS with Homebrew
g++ -std=c++17 -O3 -Xpreprocessor -fopenmp \
    -I/opt/homebrew/opt/libomp/include \
    -L/opt/homebrew/opt/libomp/lib -lomp \
    -o shock_server main.cpp solver.cpp
```

### Frontend

```bash
cd frontend
npm install
npm start
```

## Usage

Start the backend server:

```bash
./shock_server
# Server runs on http://localhost:8080
```

Open the React frontend and:

1. Select a Toro test case
2. Click "Load Test Sensors" to populate sensor table
3. Adjust solver settings (grid cells, flux scheme, time integration)
4. Set Monte Carlo parameters (trials, noise level)
5. Click "Run Monte Carlo"

## API Endpoints

| Method | Endpoint | Description |
|--------|----------|-------------|
| POST | `/api/simulation/create` | Create solver with config |
| POST | `/api/simulation/configure` | Set flux and time integration |
| POST | `/api/simulation/sparse-init` | Initialize from sensor data |
| POST | `/api/simulation/run` | Run simulation to end time |
| GET | `/api/simulation/data` | Get numerical solution |
| GET | `/api/simulation/analytical` | Get exact Riemann solution |
| GET | `/api/simulation/validate` | Get error norms vs analytical |
| POST | `/api/simulation/montecarlo` | Run MC uncertainty analysis |
| POST | `/api/toro/sensor-data` | Get sensor values for Toro test |

## Toro Test Cases

| Test | Description | End Time |
|------|-------------|----------|
| 1 | Sod shock tube | 0.25 |
| 2 | 123 problem (symmetric rarefactions) | 0.15 |
| 3 | Left blast wave | 0.012 |
| 4 | Right blast wave | 0.035 |
| 5 | Two-shock collision | 0.035 |

## Sparse Sensor Initialization

The solver reconstructs initial conditions from discrete sensor measurements:

1. Sensors are sorted by position
2. Discontinuity location is auto-detected using normalized jumps in density, velocity, and pressure
3. States are averaged on each side of the discontinuity
4. Piecewise constant or linear interpolation fills the grid

This approach handles Test 2 (uniform pressure, velocity jump) correctly by weighting all primitive variables in discontinuity detection.

## Monte Carlo Method

For each trial:

1. Add Gaussian noise to sensor readings (σ = noise_level × value)
2. Initialize solver from perturbed sensors
3. Run simulation to end time
4. Accumulate statistics

Output includes per-cell mean, standard deviation, and 95% confidence intervals for all primitive variables and entropy.

## Error Interpretation

Errors are computed as percentages relative to solution range:

| L1 | L2 | L-inf | Assessment |
|----|----|-------|------------|
| <1% | <1% | <5% | Excellent |
| 1-3% | 1-3% | 5-15% | Good |
| 3-10% | 3-10% | 15-30% | Fair |
| >10% | >10% | >30% | Poor |

High L-infinity with low L1/L2 indicates localized error at discontinuities, which is expected for shock-capturing schemes.

## Project Structure

```
├── solver.hpp          # Solver class declaration
├── solver.cpp          # Numerical methods implementation
├── main.cpp            # HTTP server and API handlers
├── frontend/
│   └── src/
│       └── App.jsx     # React UI with canvas plotting
└── README.md
```

## References

- Toro, E.F. "Riemann Solvers and Numerical Methods for Fluid Dynamics" (3rd ed., 2009)
- Batten et al. "On the Choice of Wavespeeds for the HLLC Riemann Solver" (1997)
- Ismail & Roe. "Affordable, Entropy-Consistent Euler Flux Functions II" (2009)

## License

MIT