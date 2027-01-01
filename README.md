<p><img src=".github/assets/social-preview.png" alt="GIDEON, Guidance and Inertial Determination Estimator for Orbital Navigation: a spacecraft attitude and navigation simulator in MATLAB" width="100%"></p>

# GIDEON

GIDEON is a MATLAB simulator of spacecraft attitude determination, orbital navigation and attitude control. The name means **G**uidance & **I**nertial **D**etermination **E**stimator for **O**rbital **N**avigation. It is also the name of the biblical judge whose men hid torches inside clay jars, which is where the logo comes from. It models the orbit, the environment, seven families of sensors and the actuators, closes the loop through the estimators, and checks with Monte Carlo statistics that the filters are as accurate as they claim.

It is an engineering and research tool. It is not flight software or qualification evidence.

## Quick start

You need MATLAB with the Aerospace Toolbox. From the repository root:

```matlab
setupGideon(42);
mainEKFAttitude          % one hour of attitude estimation, with figures in figures/
mainRunAll("quick")      % every demonstration, in short runs
```

The star catalogs are included as ready-to-use caches. Run `git lfs pull` only if you want to rebuild them from `data/hipMain.dat`.

## What it does

| Area | Contents |
|:---|:---|
| Attitude estimation | 12-state multiplicative EKF (MEKF) with gyro and magnetometer biases |
| Navigation | 18-state position and velocity EKF (PV-EKF), with the attitude uncertainty carried as a consider covariance |
| Static attitude | QUEST, TRIAD and the Cramér-Rao bound of the observed geometry |
| Sensors | IMU, GNSS, magnetometer, star trackers, coarse and fine Sun sensors and horizon sensor |
| Fault handling | Consistency monitoring, isolation, recovery, robust voting and fault injection (FDIR) |
| Control | Six AOCS modes, reaction wheels, magnetorquers, and a power model that sheds loads |
| Star tracker in VHDL | From the pixels of the image to identified stars, tested in simulation against the MATLAB model |
| Validation | Unit and physics tests, NEES and NIS consistency, Monte Carlo resilience campaigns |

## Results

**Consistency of the filters.** A consistent filter has an average normalized error equal to its number of states. Below it, the filter is conservative. Above it, the filter is overconfident. These values come from 20 realizations of 120 s, `runMonteCarloConsistency(20,120)`:

| Statistic | Measured | Expected | Samples inside the 95 % bounds |
|:---|---:|---:|---:|
| MEKF ANEES, attitude and gyro biases | 8.34 | 9 | 92.6 % |
| MEKF ANEES, full state | 11.50 | 12 | 94.3 % |
| PV-EKF ANEES, full state | 16.93 | 18 | 92.8 % |
| GNSS ANIS | 5.95 | 6 | 95.0 % |

**Resilience.** Attitude estimation error of the closed loop under faults, from 10 realizations of 180 s for each scenario, `mainSensorResilienceMonteCarlo`:

| Scenario | Mean RMS error [deg] | Mean 95th percentile [deg] |
|:---|---:|---:|
| Nominal | 0.0011 | 0.0018 |
| Sensor dropout | 0.0011 | 0.0018 |
| Sensor aging | 0.0019 | 0.0036 |
| Degraded accuracy | 0.0019 | 0.0036 |
| Bias drift | 0.0028 | 0.0060 |
| Mode reconfiguration | 0.0060 | 0.0120 |

## Entry points

| Script | What it runs |
|:---|:---|
| `mainEKFAttitude` | MEKF with IMU, magnetometer and two star trackers |
| `mainEKFNavigation` | PV-EKF with GNSS and accelerometer, fed by the MEKF |
| `mainQUEST`, `mainTRIAD` | Static attitude determination |
| `mainSTRHDL` | Attitude from the stars that the VHDL star tracker measures and identifies |
| `mainIMU`, `mainGNSS`, `mainMAG`, `mainCSS`, `mainFSS`, `mainHSNS` | One sensor family each. The IMU one identifies its noise with the Allan deviation |
| `mainSensorArchitectureDemo` | The whole closed loop: sensors, FDIR, modes, actuators and power |
| `mainMonteCarloConsistency` | ANEES and ANIS campaign |
| `mainSensorResilienceMonteCarlo` | The same spacecraft under six fault scenarios |
| `mainRunAll` | All of the above, with a PASS, FAIL or SKIP summary. The quick profile skips the two Monte Carlo campaigns |

Each script runs on its own. `mainRunAll("quick")` keeps the models and the filter rates and only shortens the runs.

## How it works

```mermaid
flowchart LR
    T[Truth<br>orbit, attitude, environment] --> S[Sensors<br>each at its own rate]
    S --> F[FDIR]
    F --> E[MEKF and PV-EKF]
    E --> C[Modes and control]
    C --> A[Wheels and magnetorquers]
    A -->|realized torque| T
```

In the closed loop, the estimators work only from sensor packets and never read the truth. Commands use the estimated state, and the torque that the actuators really produce, with saturation and friction, moves the simulated spacecraft. Faults and estimation errors therefore change the real attitude.

### Attitude filter

$$
x = \begin{bmatrix} \delta\theta^T & b_{g,RW}^T & b_{g,GM}^T & b_{m,GM}^T \end{bmatrix}^T
$$

The state holds the attitude error, the turn-on and random-walk gyro bias, the gyro bias instability, and the magnetometer bias. The two bounded biases are first-order Gauss-Markov processes.

- The nominal ECI-to-Body quaternion is kept apart from the state and corrected by right multiplication, followed by a covariance reset.
- Every star has its own covariance, propagated from the centroid in pixels. The jitter of the tracker frame is common to all its stars, so it enters as correlated noise.
- Measurement updates use the Joseph form.

### Navigation filter

$$
x = \begin{bmatrix} r^T & v^T & b_{a,RW}^T & b_{a,GM}^T & r_{GM}^T & v_{GM}^T \end{bmatrix}^T
$$

The state holds position, velocity, the accelerometer biases, and the correlated errors of the GNSS position and velocity.

- Propagation uses central gravity, J2 and the measured specific force. The transition matrix uses the Jacobian of that same gravity model.
- GNSS updates include the lever arm of the antenna.
- The MEKF attitude error is a Schmidt (consider) state with a persistent cross-covariance, so the result does not depend on the integration rate.

### QUEST and TRIAD

QUEST follows Shuster: Newton-Raphson on the characteristic polynomial, a closed-form quaternion, and sequential rotations that avoid the singularity at 180°. TRIAD picks its primary vector by quality, and the secondary one by quality and geometry.

### Sensors

| Sensor | Rate | Main effects |
|:---|---:|:---|
| IMU | 120 Hz | White noise, random walk, bias instability, scale factor, misalignment. The gyro integrates rate over each sample |
| Magnetometer | 10 Hz | Hard and soft iron, quantization, bias drift |
| Star trackers (2) | 4 Hz | Hipparcos catalog with proper motion, centroiding by magnitude, motion blur, Earth, Sun and Moon exclusion |
| Coarse Sun sensor | 10 Hz | Several heads with cosine response, dark current, saturation and eclipse |
| Fine Sun sensor | 5 Hz | Bias, noise, field of view, quantization and eclipse |
| Horizon sensor | 2 Hz | Accuracy by altitude, Sun and Moon intrusion, rate limits |
| GNSS | 1 Hz | White and time-correlated errors, antenna lever arm |

Every sensor shares one interface for mounting, power, health, aging and fault injection, and delivers packets with the same fields: `time`, `sensor`, `type`, `value`, `frame`, `R`, `valid`, `quality`, `status` and `metadata`.

### Physical model

| Effect | Model |
|:---|:---|
| Gravity | Central term and J2 |
| Atmosphere | NRLMSISE-00 density and drag |
| Solar radiation | Pressure derived from the solar constant, with penumbra and umbra |
| Magnetic field | IGRF-14, degree 13, from the official IAGA coefficients, for 1900 to 2030 |
| Sun and Moon | Analytic ephemerides precessed to J2000 with IAU 1976 |
| Torques | Gravity gradient, aerodynamic, solar and residual magnetic dipole |

ECI means GCRF/J2000 everywhere. The physical constants live in one file, `functions/math/gideonConstants.m`.

### AOCS modes

`NORMAL`, `DEGRADED`, `SAFE`, `SUN_ACQUISITION`, `NADIR_ACQUISITION` and `ENGINEERING`. Normal mode points to the local vertical with a PD controller, and safe mode can detumble with B-dot magnetic control. Four reaction wheels in a pyramid and three magnetorquers apply the torque.

## Star tracker in VHDL

The MATLAB model of the star tracker starts at the centroid: it projects the catalog on the detector and adds noise. The VHDL in `hdl/` does the work of the real instrument before that point.

```mermaid
flowchart LR
    P[Pixels] --> W[5x5 window] --> D[Detection] --> Q[Queue] --> C[Centroid] --> U[Unit vector] --> I[Identification]
    G[(Guide stars<br>and pairs)] --> I
    I --> A[QUEST<br>in MATLAB]
```

| Stage | Method |
|:---|:---|
| Detection | Local maximum above a threshold, with a minimum number of lit pixels that rejects hot pixels |
| Centroid | Center of gravity in 5×5 pixels without the background, in steps of 1/1024 px |
| Unit vector | Pinhole model, 24 bits per component |
| Identification | The 16 brightest stars vote for catalog pairs with the same angle, and then check each other. It needs no previous attitude |

The code is portable VHDL-2008 that takes one pixel per clock. `starTrackerIdTop.vhd` is the complete design. To test it you need [GHDL](https://github.com/ghdl/ghdl), but not MATLAB:

```bash
cd hdl
make -j4 test     # every test, with three images of 2048x2048
make synth        # check that it can be synthesized
```

The tests draw a real Hipparcos field and compare each star with the centroid error that the MATLAB model assumes:

| Star magnitude | Measured error per axis [px] | Error assumed by GIDEON [px] |
|:---|---:|---:|
| 3 to 4 | 0.010 to 0.021 | 0.038 |
| 4 to 5 | 0.034 to 0.035 | 0.064 |
| 5 to 6 | 0.071 to 0.079 | 0.099 |
| 6 to 6.5 | 0.121 to 0.138 | 0.137 |

The ranges cover three noise seeds. In the three images, the design finds the 81 isolated stars within the magnitude limit, with no false detections. In another 40 random attitudes, half of them with a false star, it identifies every field and no star is wrong.

`mainSTRHDL` closes the loop with QUEST. This is the attitude error in the same scene, without frame jitter:

| Source | Stars | Across the boresight [arcsec] | Roll [arcsec] |
|:---|---:|---:|---:|
| VHDL, stars that it identifies (one image) | 13 | 0.33 | 0.81 |
| VHDL, all its stars (one image) | 84 | 0.19 | 3.77 |
| MATLAB model (RMS of 200 runs) | 84 | 0.46 | 2.47 |

`exportSTRTestVectors`, `exportSTRIdentificationScenes` and `exportGuideCatalog` write the data that the VHDL uses. The guide catalog is for the epoch 2026.0.

The brightness of the stars, their shape and the detector noise are representative values, not those of a real sensor. They are listed in `hdl/tb/tbStarField.vhd`, and the accuracy depends on them.

## Configuration

Change sensors, orbit, spacecraft or faults without touching the models:

```matlab
config = createDefaultGideonConfig(42);
config.sensors.FSS.common.enabled = false;
config.sensors.Horizon.common.enabled = true;
config.sensors.CSS.common.enabled = true;
results = runModularSensorScenario(config,true);
```

`nominalLEO`, `safeMode`, `sensorDegradation` and `sensorFailure` return ready-made configurations. Figures are saved as PNG in `figures/`, at the resolution set in `config/defaultSimulationConfig.m`.

**Reproducibility.** One seed produces independent streams for the hardware, the truth, the measurements, the faults, the actuators and the initial navigation error. Each sensor also has its own stream, so adding or removing one does not change the noise of the others. `saveConfigurationSnapshot` stores a configuration with its seeds and results.

## Tests

```matlab
setupGideon(1234);
runAllTests
```

The suite checks the algorithms against independent references: QUEST against Davenport's eigenvalue solution, IGRF-14 against the toolbox, precession against IAU 2006, and process noise against Van Loan's method. It also covers sign conventions, sensor geometry, fault isolation, actuators and the two filters.

The VHDL has its own tests, described in [its section](#star-tracker-in-vhdl).

The GitHub Actions workflows run the VHDL tests with GHDL, the MATLAB tests on MATLAB R2024b and R2025a, and the quick profile of `mainRunAll` on R2025a. `benchmarkPerformanceKernels` measures the speed of the numerical kernels on your machine.

## Limitations

- The two filters are loosely coupled. The navigation filter carries the attitude uncertainty, but not the cross-correlation with the gyro biases.
- Calibration matrices and hard-iron offsets are taken as known from the ground.
- Drag and solar pressure use constant reference areas, not a faceted spacecraft.
- Space weather uses representative moderate values, not historical indices.
- UTC stands in for UT1, and the density lookup neglects nutation, which is less than 20 arcseconds.
- The VHDL star tracker is verified by simulation only. Clock frequency, resources and power are not measured, and saturated or very close stars have worse centroids.
- One run is a diagnostic. Use the Monte Carlo campaigns for statistical claims.

## Repository structure

```text
GIDEON/
├── brand/             Logo and design proposals
├── config/            Simulation, orbit, spacecraft, sensor and AOCS settings
├── data/              Hipparcos catalog and Blue Marble texture
├── functions/
│   ├── actuators/     Reaction wheels and magnetorquers
│   ├── control/       MEKF, PV-EKF and AOCS control
│   ├── environment/   IGRF-14, eclipse and environment geometry
│   ├── FDIR/          Consistency monitoring, isolation and voting
│   ├── inputs/        Initialization of sensors, orbit and spacecraft
│   ├── math/          Constants, quaternions, Jacobians and transition matrices
│   ├── orbital/       Orbit, rigid body and ephemerides
│   ├── plotting/      Figures
│   ├── power/         Power model and load shedding
│   ├── sensors/       Common interface and sensor models
│   └── validation/    NEES, NIS, Monte Carlo and preflight checks
├── hdl/
│   ├── data/          Guide stars and pairs for the identification
│   ├── rtl/           Star tracker design in VHDL
│   └── tb/            VHDL tests and their star fields
├── references/        Papers and standards behind the algorithms
├── scenarios/         Nominal, safe, degradation and failure configurations
├── tests/             Unit, physics and integration tests
└── main*.m            Entry points
```

## License

Copyright 2026-2027 BFG508. GIDEON uses the [Apache License 2.0](LICENSE). You may use, change and share it, also in commercial projects, if you keep the license and the [notices](NOTICE).

The license does not cover third-party material:

| Material | Owner |
|:---|:---|
| Documents in `references/` | Their authors and publishers |
| Hipparcos Catalogue, in `data/` | ESA, SP-1200 |
| Blue Marble texture, in `data/` | NASA Earth Observatory |
| IGRF-14 coefficients | IAGA |
