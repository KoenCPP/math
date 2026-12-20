# math

Small mathematical simulations and numerical experiments in modern C++, one
folder per project.

## lu_decomposition

LU factorisation with partial pivoting, PA = LU, on a small row-major
`Matrix` class. The multipliers are stored in place below the diagonal, the
permutation as an index vector. Solves Ax = b by forward and backward
substitution, exposes L, U, P and the determinant, and rejects singular
matrices with a tolerance relative to the matrix scale, so a well-conditioned
but tiny matrix is not mistaken for a singular one.

## qr_decomposition

QR factorisation by Householder reflections, A = QR for any m-by-n matrix.
Each reflector is scaled before its norm is taken to avoid overflow, and its
sign is chosen to avoid cancellation. Q is accumulated explicitly. Solves the
least-squares problem min ||Ax - b|| for full-column-rank A; the demo fits a
line through four points and checks that Q is orthogonal.

## raytracer

A ray tracer in one file: spheres and a plane behind a `std::variant`, one
point light with Lambert shading and shadow rays, mirror reflections up to a
fixed depth, and anti-aliasing by averaging random samples per pixel. Rows are
rendered in parallel with `std::jthread`, each with its own seeded generator so
the image is identical whatever the thread count. Writes a 24-bit BMP by hand.
A small test suite runs before rendering.

These three build with plain CMake, no dependencies:

```sh
cd lu_decomposition
cmake -B build && cmake --build build --config Release
```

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
