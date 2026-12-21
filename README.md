# math

Numerical experiments in C++, one folder per project.

- `lu_decomposition`: LU with partial pivoting
- `qr_decomposition`: Householder QR and least squares
- `raytracer`: multithreaded ray tracer, writes a BMP
- `mmc_queue`: M/M/c queue simulation vs Erlang-C, SFML animation
- `rk4`: fourth-order Runge-Kutta on Lotka-Volterra, plotted with SFML

Each folder builds with CMake. `mmc_queue` and `rk4` need vcpkg for SFML.
