# math

Numerical experiments in C++, one folder per project.

- `lu_decomposition`: LU with partial pivoting
- `qr_decomposition`: Householder QR and least squares
- `raytracer`: multithreaded ray tracer, writes a BMP
- `mmc_queue`: M/M/c queue simulation vs Erlang-C, SFML animation

Each folder builds with CMake. `mmc_queue` needs vcpkg for SFML.
