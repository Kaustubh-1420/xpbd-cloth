# xpbd-cloth

A small C++ cloth solver using XPBD (Macklin, Müller & Chentanez, 2016), written
from public papers, with measurement built in.

Work in progress.

## Build and test

```sh
cmake -S . -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

## Third-party

- [doctest](https://github.com/doctest/doctest) 2.4.11 (MIT), vendored in `third_party/doctest/`.
