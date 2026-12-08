# TestZygoCore

Tests and benchmarks for [ZygoCore](https://github.com/ValkaVales/ZygoCore), my C++20 core library. A console application: `src/main.cpp` chooses which groups run.

## What is tested

| Path | Tests |
|---|---|
| `src/test/containers/` | the circular buffer |
| `src/test/control/` | the PID controller: basics, integrator windup, independence of the update rate, reset |
| `src/test/matrix/` | the small fixed-size `Mat3` against the general matrix — correctness and speed |
| `src/test/physics/` | inertia of the shapes, conservation of momentum, bodies resting on the ground, speculative contacts, spin friction, sleeping |
| `src/test/physics/solver/` | a self-test of the reduced-coordinate (joint-space) solver against a reference implementation of Featherstone's Articulated Body Algorithm in spatial (6D) algebra |
| `src/test/physics/solver/robot_dog/` | a headless benchmark of the simulated robot dog walking on flat ground: time per frame and how the solver settings affect the gait |

The robot-dog benchmark compiles the robot's code straight from [RoboDog_Sim](https://github.com/ValkaVales/RoboDog_Sim).

## Building

Visual Studio 2022 (toolset v143), C++20, x64. Clone the four repositories side by side:

```
git clone https://github.com/ValkaVales/ZygoCore.git
git clone https://github.com/ValkaVales/ZygoGL.git
git clone https://github.com/ValkaVales/RoboDog_Sim.git
git clone https://github.com/ValkaVales/TestZygoCore.git
```

Open `TestZygoCore.sln`, choose `Debug|x64` or `Release|x64` and run. ZygoCore and ZygoGL are part of the solution and are built from source.

## License

Apache License, Version 2.0 — see `LICENSE`. Copyright 2026 Oleksii Kharkov.
