# math

Small mathematical simulations and numerical experiments in modern C++, one
folder per project.

## mmc_queue

A discrete-event simulation of an M/M/c queue: Poisson arrivals, c identical
servers with exponential service times, one FIFO line. Events live in a
min-heap; each departure carries its customer's arrival time, so no per-server
bookkeeping is needed. The simulated L, Lq, W, Wq and utilisation are printed
next to the Erlang-C closed forms.

With `--animate` an SFML window shows the servers, the queue, N(t) over the
last minute and the time-weighted distribution of N against the Erlang-C
stationary distribution.

```
mmc_queue [--animate] [--speed N] [lambda [mu [c [max_time [seed]]]]]
mmc_queue 0.7 1.0 1 100000        # an M/M/1
mmc_queue --animate 2.4 1.0 3     # watch an M/M/3
```

Space pauses, Up/Down change the speed, Esc quits.

### Build

Needs CMake and vcpkg; the `vcpkg.json` manifest pulls in SFML 3.

```sh
cd mmc_queue
cmake -B build -DCMAKE_TOOLCHAIN_FILE=<vcpkg root>/scripts/buildsystems/vcpkg.cmake
cmake --build build --config Release
```
